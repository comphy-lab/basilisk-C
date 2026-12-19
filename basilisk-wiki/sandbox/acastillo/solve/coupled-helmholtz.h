/**
# Coupled $M \times M$ Helmholtz--Biharmonic Multigrid Solver (`coupled-helmholtz.h`)

Standalone multigrid solver for the coupled $M \times M$ fourth-order elliptic
system with cumulative face mobilities $A_{\min(m,j)}$:
$$
q_m - C\,\nabla_h \!\cdot\!
\left( \sum_{j=0}^{M-1} A_{\min(m,j)}\,\nabla_h P_j(q_j) \right)
= \mathrm{rhs}_m, \qquad m = 0, \dots, M - 1,
$$
where $C > 0$, $A_k$ (`mob[k]`) are cumulative face mobilities, and
$P_j(q_j) = \alpha_j\, q_j - \mathcal{L}_j(q_j)$ combines a linear reaction
weight $\alpha_j$ with a spatially varying second-order elliptic operator
$\mathcal{L}_j$ (yielding a mixed 2nd/4th-order coupled system, e.g.
[`multi-phase-implicit.h`](../layered/multi-phase-implicit.h)).

Evaluating $P_j(q_j)$ into an intermediate cell-centered $M$-layer block field
`P` factors the fourth-order composition into two strictly distance-1
($[-1, +1]$) stencil stages, avoiding distance-2 ghost-ring reads on GPUs
(`BGHOSTS = 1`) and eliminating red-black read-write races. */

#include "poisson.h"
#include "acastillo/solve/dense_small.h"

#ifndef COUPLED_MAX
# define COUPLED_MAX DENSE_SMALL_MAX
#endif

#ifndef gmetric
# define gmetric(i) (2.*fm.x[i]/(cm[i] + cm[i-1]))
#endif

// Operator data passed to mg_solve().
typedef struct {
  int M;                      // number of coupled unknowns
  bool rigid;                 // rigid-lid top row (beta_{M-1} = 0)
  double C;                   // scalar coupling factor
  double alpha[COUPLED_MAX];  // 2nd-order linear weights alpha_j
  scalar beta;                // M-layer block: 4th-order coeff (1D) or cross-term (2D)
#if dimension > 1
  vector beta_d;              // M-layer block: 2D diagonal 4th-order weights (beta_x, beta_y)
#endif
  scalar P;                   // internal M-layer block scratch for P_j(q_j)
  face vector mob;            // M-layer block: cumulative face mobilities A_k
  face vector flux;           // M-layer block: scratch face fluxes for residual evaluation
} CoupledHelmholtzData;

/**
## Linearized inner operator $P_j(q_j)$

`_ch_op (q, beta, [beta_d,] alpha_j)` evaluates
$P_j(q_j) = \alpha_j\,q_j - \mathcal{L}_j(q_j)$ at the current cell center and
active layer `point.l = j` using only nearest and diagonal ($[-1, +1]$)
neighbors:

* In 1D (`dimension == 1`), $\mathcal{L}_j(q) = \beta_j\,q_{xx}$.
* In 2D (`dimension == 2`), $\mathcal{L}_j(q) = \beta_{d,j}^x \tilde{q}_{xx}
  + \beta_{d,j}^y \tilde{q}_{yy} + \beta_j (q_{++} + q_{--} - q_{+-} -
  q_{-+})/\Delta^2$ uses a $w = 0.2$ transversely smoothed 9-point stencil to
  suppress checkerboard modes (normalized by $1 + 2w = 1.4$). */

#if dimension == 1
macro double _ch_op (scalar _q, scalar _bn, double _aj, Point point = point)
{
  double _k = _bn[]*(_q[1] + _q[-1] - 2.*_q[])/sq(Delta);
  return _aj*_q[] - _k;
}
#else // dimension == 2
macro double _ch_op (scalar _q, scalar _bn, vector _bd, double _aj,
		     Point point = point)
{
  double _k = (_bd.x[]*(0.2*(_q[1,1] + _q[-1,1] - 2.*_q[0,1] +
			     _q[1,-1] + _q[-1,-1] - 2.*_q[0,-1]) +
			_q[1] + _q[-1] - 2.*_q[])/(1. + 2.*0.2) +
	       _bd.y[]*(0.2*(_q[1,1] + _q[1,-1] - 2.*_q[1] +
			     _q[-1,1] + _q[-1,-1] - 2.*_q[-1]) +
			_q[0,1] + _q[0,-1] - 2.*_q[])/(1. + 2.*0.2) +
	       _bn[]*(_q[1,1] + _q[-1,-1] -
		      _q[1,-1] - _q[-1,1]))/sq(Delta);
  return _aj*_q[] - _k;
}
#endif

static void compute_coupled_P (scalar P, scalar q, CoupledHelmholtzData * d)
{
  int M = d->M;
  double alpha[COUPLED_MAX];
  for (int m = 0; m < COUPLED_MAX; m++)
    alpha[m] = d->alpha[m];
  scalar bn = d->beta;
#if dimension > 1
  vector bd = d->beta_d;
#endif

  boundary ({q});
  foreach() {
    for (int j = 0; j < M; j++) {
      point.l = j;
#if dimension == 1
      P[] = _ch_op (q, bn, alpha[j]);
#else
      P[] = _ch_op (q, bn, bd, alpha[j]);
#endif
    }
  }
  boundary ({P});
}

static void compute_coupled_P_level (scalar P, scalar q,
				     CoupledHelmholtzData * d, int lev)
{
  int M = d->M;
  double alpha[COUPLED_MAX];
  for (int m = 0; m < COUPLED_MAX; m++)
    alpha[m] = d->alpha[m];
  scalar bn = d->beta;
#if dimension > 1
  vector bd = d->beta_d;
#endif

  foreach_level_or_leaf (lev) {
    for (int j = 0; j < M; j++) {
      point.l = j;
#if dimension == 1
      P[] = _ch_op (q, bn, alpha[j]);
#else
      P[] = _ch_op (q, bn, bd, alpha[j]);
#endif
    }
  }
  boundary_level ({P}, lev);
}

/**
## Multigrid residual

For each component $m$, we evaluate $P_j(q_j)$ on cells, compute the face flux
$$
F_m = C \sum_{j=0}^{M-1} A_{\min(m,j)}\,\nabla_h P_j(q_j),
$$
and assemble the cell residual $\mathrm{res}_m = \mathrm{rhs}_m - q_m +
\nabla_h \!\cdot\! F_m$. Both `residual_coupled_helmholtz()` and
`relax_coupled_helmholtz()` read the same restricted `mob`, `beta`, and
`beta_d` fields, ensuring exact coarse-grid operator consistency on every
multigrid level. */

trace
static double residual_coupled_helmholtz (scalar * ql, scalar * rhsl,
					  scalar * resl, void * data)
{
  CoupledHelmholtzData * d = (CoupledHelmholtzData *) data;
  int M = d->M;
  bool is_rigid = d->rigid;
  double C = d->C;
  scalar q = ql[0], rhs = rhsl[0], res = resl[0], P = d->P;
  face vector mob = d->mob, flux = d->flux;

  compute_coupled_P (P, q, d);

  foreach_face() {
    double gradP[COUPLED_MAX];
    for (int j = 0; j < M; j++) {
      point.l = j;
      gradP[j] = gmetric(0)*(P[0] - P[-1])/Delta;
    }
    for (int m = 0; m < M; m++) {
      double fval = 0.;
      for (int j = 0; j < M; j++) {
	point.l = min (m, j);
	fval += mob.x[]*gradP[j];
      }
      point.l = m;
      flux.x[] = C*fval;
    }
  }

  double maxres = 0.;
  foreach (reduction(max:maxres)) {
    for (int m = 0; m < M; m++) {
      point.l = m;
      res[] = rhs[] - ((is_rigid && m == M - 1) ? 0. : q[]);
      foreach_dimension()
	res[] += (flux.x[1] - flux.x[])/(Delta*cm[]);
      if (fabs (res[]) > maxres)
	maxres = fabs (res[]);
    }
  }

  return maxres;
}

/**
## Coupled $M \times M$ red-black block-LU relaxation

Each relaxation sweep performs two red-black parity passes, refreshing
`P` ($P_j = \alpha_j q_j - \mathcal{L}_j(q_j)$) at level `lev` before each
parity pass and solving the local $M \times M$ analytical cell-diagonal
Jacobian system
$$
J_{mj} = \delta_{mj} + C \sum_{\text{dim}}
\left( A_{\min(m,j)}^+\, s_j^+ + A_{\min(m,j)}^-\, s_j^- \right),
\qquad
J\,\Delta\mathbf{q} = \mathbf{r},
$$
via [`solve_dense_small()`](dense_small.h). */

trace
static void relax_coupled_helmholtz (scalar * ql, scalar * rhsl,
				     int lev, void * data)
{
  CoupledHelmholtzData * d = (CoupledHelmholtzData *) data;
  int M = d->M;
  bool is_rigid = d->rigid;
  double C = d->C;
  double alpha[COUPLED_MAX];
  for (int m = 0; m < COUPLED_MAX; m++)
    alpha[m] = d->alpha[m];
  scalar q = ql[0], rhs = rhsl[0], P = d->P;
#if dimension == 1
  scalar bn = d->beta;
#else
  vector bd = d->beta_d;
#endif
  face vector mob = d->mob;

  for (int parity = 0; parity < 2; parity++) {
    if (parity == 1)
      boundary_level ({q}, lev);
    compute_coupled_P_level (P, q, d, lev);

    foreach_level_or_leaf (lev, nowarning)
#if dimension == 1
      if (point.i == 0 || ((point.i + parity) % 2))
#elif dimension == 2
      if (point.i == 0 || ((point.i + parity) % 2) != (point.j % 2))
#elif dimension == 3
      if (point.i == 0 || ((point.i + point.j + point.k + parity) % 2))
#endif
      {
	double J[COUPLED_MAX][COUPLED_MAX];
	double b[COUPLED_MAX], q0[COUPLED_MAX];

	for (int m = 0; m < M; m++) {
	  point.l = m;
	  q0[m] = q[];
	  b[m] = rhs[] - ((is_rigid && m == M - 1) ? 0. : q0[m]);
	  for (int j = 0; j < M; j++)
	    J[m][j] = (m == j && !(is_rigid && m == M - 1)) ? 1. : 0.;
	}

	foreach_dimension() {
	  double s0[COUPLED_MAX], s1[COUPLED_MAX];
	  double gradP0[COUPLED_MAX], gradP1[COUPLED_MAX];
	  double gm0 = gmetric(0)/(sq(Delta)*cm[]);
	  double gm1 = gmetric(1)/(sq(Delta)*cm[]);
	  for (int j = 0; j < M; j++) {
	    point.l = j;
	    gradP0[j] = gmetric(0)*(P[0] - P[-1])/Delta;
	    gradP1[j] = gmetric(1)*(P[1] - P[0])/Delta;
#if dimension == 1
	    s0[j] = gm0*(alpha[j] + (2.*bn[0] + bn[-1])/sq(Delta));
	    s1[j] = gm1*(alpha[j] + (2.*bn[0] + bn[1])/sq(Delta));
#else
	    double d0 = 2.*(bd.x[0] + bd.y[0]);
	    s0[j] = gm0*(alpha[j] +
			 (d0 + bd.x[-1] - 0.4*bd.y[-1])/(1.4*sq(Delta)));
	    s1[j] = gm1*(alpha[j] +
			 (d0 + bd.x[1]  - 0.4*bd.y[1]) /(1.4*sq(Delta)));
#endif
	  }
	  for (int m = 0; m < M; m++) {
	    double f0 = 0., f1 = 0.;
	    for (int j = 0; j < M; j++) {
	      point.l = min (m, j);
	      f0 += mob.x[0]*gradP0[j];
	      f1 += mob.x[1]*gradP1[j];
	      J[m][j] += C*(mob.x[1]*s1[j] + mob.x[0]*s0[j]);
	    }
	    b[m] += C*(f1 - f0)/(Delta*cm[]);
	  }
	}

	solve_dense_small (M, J, b);

	for (int m = 0; m < M; m++) {
	  point.l = m;
	  q[] = q0[m] + b[m];
	}
      }
  }
}

/**
## Entry point

Restricts all spatially varying operator coefficients (`cm`, `fm`, `beta`,
`beta_d`, `mob`) across the multigrid hierarchy and invokes `mg_solve()`. */

static mgstats solve_coupled_helmholtz (scalar q, scalar rhs,
					CoupledHelmholtzData * d,
					int nrelax, int minlevel,
					double tolerance)
{
  scalar P = new scalar[d->M];
  d->P = P;
  scalar bn = d->beta;
  face vector mob = d->mob;
#if dimension > 1
  vector bd = d->beta_d;
  restriction ((scalar *){cm, fm, bn, bd, mob});
#else
  restriction ((scalar *){cm, fm, bn, mob});
#endif
  mgstats s = mg_solve ({q}, {rhs}, residual_coupled_helmholtz,
			relax_coupled_helmholtz, d,
			nrelax = nrelax, res = NULL,
			minlevel = max (1, minlevel),
			tolerance = tolerance);
  delete ({P});
  return s;
}
