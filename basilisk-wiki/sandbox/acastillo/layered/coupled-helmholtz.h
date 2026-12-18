/**
# Coupled $M \times M$ Helmholtz--Capillary Multigrid Solver (`coupled-helmholtz.h`)

Standalone multigrid solver for the coupled $M \times M$ fourth-order elliptic
system arising in implicit multi-interface free-surface flows
([`multi-phase-implicit.h`](multi-phase-implicit.h)):
$$
z_m - C\,\nabla_h \!\cdot\!
\left( \sum_{j=0}^{M-1} A_{\min(m,j)}\,\nabla_h P_j(z_j) \right)
= \mathrm{rhs}_m, \qquad m = 0, \dots, M - 1,
$$
where $C > 0$, $A_k$ are cumulative face mobilities, and
$P_j(z_j) = g_j\, z_j - \mathcal{L}_j(z_j)$ is the linearized
buoyancy--capillary pressure operator at interface $j$. */

#include "poisson.h"

#ifndef MULTI_MAX_PHASES
# define MULTI_MAX_PHASES 8
#endif

#ifndef gmetric
# define gmetric(i) (2.*fm.x[i]/(cm[i] + cm[i-1]))
#endif

// Operator data passed to mg_solve() (residual_interfaces and relax_interfaces).
typedef struct {
  int M;                               // number of coupled interfaces
  double C;                            // implicit coupling factor (theta_H * dt)^2
  double g[MULTI_MAX_PHASES];          // buoyancy stiffness drho_j * G
  scalar * signl;                      // frozen metric sigma_n (1D) or cross-term (2D)
#if dimension > 1
  vector sigd[MULTI_MAX_PHASES];       // frozen diagonal metric (sigma_d^x, sigma_d^y)
#endif
  face vector A_cum[MULTI_MAX_PHASES]; // cumulative column mobilities A_k
  face vector Fl[MULTI_MAX_PHASES];    // scratch face fluxes for residual_interfaces
} MultiCoupledData;

/**
## Linearized interfacial pressure operator

`_mc_p (zf, d, j, i)` evaluates $P_j(z_j) = g_j\,z_j - \mathcal{L}_j(z_j)$ at
stencil offset `i` along the active `foreach_dimension` axis.

* In 2D (`dimension == 1`), $\mathcal{L}_j(z) = \sigma_{n,j}\,z_{xx}$.
* In 3D (`dimension == 2`), $\mathcal{L}_j(z) = \sigma_{d,j}^x \tilde{z}_{xx}
  + \sigma_{d,j}^y \tilde{z}_{yy} + \sigma_{n,j} (z_{++} + z_{--} - z_{+-} -
  z_{-+})/\Delta^2$ uses the same $w = 0.2$ transversely smoothed 9-point
  stencil as [`hydro-tension.h`](hydro-tension.h) to suppress checkerboard
  modes (normalized by $1 + 2w = 1.4$). */

macro double _mc_p (scalar zf, MultiCoupledData * d, int j, int i,
		    Point point = point)
{
  int _i = i;
  scalar sn = d->signl[j];
#if dimension == 1
  double k = sn[_i]*(zf[_i+1] + zf[_i-1] - 2.*zf[_i])/sq(Delta);
#else // dimension == 2
  vector sd = d->sigd[j];
  double k = (sd.x[_i]*(0.2*(zf[_i+1,1] + zf[_i-1,1] - 2.*zf[_i,1] +
			     zf[_i+1,-1] + zf[_i-1,-1] - 2.*zf[_i,-1]) +
			zf[_i+1] + zf[_i-1] - 2.*zf[_i])/(1. + 2.*0.2) +
	      sd.y[_i]*(0.2*(zf[_i+1,1] + zf[_i+1,-1] - 2.*zf[_i+1] +
			     zf[_i-1,1] + zf[_i-1,-1] - 2.*zf[_i-1]) +
			zf[_i,1] + zf[_i,-1] - 2.*zf[_i])/(1. + 2.*0.2) +
	      sn[_i]*(zf[_i+1,1] + zf[_i-1,-1] -
		      zf[_i+1,-1] - zf[_i-1,1]))/sq(Delta);
#endif
  return d->g[j]*zf[_i] - k;
}

/**
## Small dense linear solver

At every cell, `relax_interfaces()` assembles the local $M \times M$
cell-diagonal Jacobian $\mathbf{J}\,\mathbf{z} = \mathbf{b}$ coupling all $M$
interfaces simultaneously and solves it by partial-pivoted Gaussian
elimination. Because $M$ is small (typically $2\text{--}5$), this direct
column solve is cheap and handles arbitrarily strong thin-film coupling
($k H_m \ll 1$) where scalar Gauss--Seidel would stall. */

static void _mc_solve_small (int M,
                             double J[MULTI_MAX_PHASES][MULTI_MAX_PHASES],
                             double b[MULTI_MAX_PHASES])
{
  for (int k = 0; k < M; k++) {
    int piv = k;
    double maxv = fabs (J[k][k]);
    for (int r = k + 1; r < M; r++) {
      if (fabs (J[r][k]) > maxv) {
        maxv = fabs (J[r][k]);
        piv = r;
      }
    }
    if (piv != k) {
      for (int c = k; c < M; c++) {
        double tmp = J[k][c];
        J[k][c] = J[piv][c];
        J[piv][c] = tmp;
      }
      double tb = b[k];
      b[k] = b[piv];
      b[piv] = tb;
    }
    double diag = J[k][k];
    if (diag == 0.)
      continue;
    for (int r = k + 1; r < M; r++) {
      double f = J[r][k]/diag;
      J[r][k] = 0.;
      for (int c = k + 1; c < M; c++)
        J[r][c] -= f*J[k][c];
      b[r] -= f*b[k];
    }
  }
  for (int k = M - 1; k >= 0; k--) {
    double s = b[k];
    for (int c = k + 1; c < M; c++)
      s -= J[k][c]*b[c];
    b[k] = J[k][k] != 0. ? s/J[k][k] : 0.;
  }
}

/**
## Multigrid residual

For each interface $m$, we compute the face flux
$$
F_m = C \sum_{j=0}^{M-1} A_{\min(m,j)}\,\nabla_h P_j(z_j)
$$
and the cell residual $\mathrm{res}_m = \mathrm{rhs}_m - z_m +
\nabla_h \!\cdot\! F_m$. Both `residual_interfaces()` and `relax_interfaces()`
read the same restricted `A_cum`, `signl`, and `sigd` fields, ensuring exact
coarse-grid operator consistency on every multigrid level. */

trace
static double residual_interfaces (scalar * ql, scalar * rhsl,
                                   scalar * resl, void * data)
{
  MultiCoupledData * d = (MultiCoupledData *) data;
  int M = d->M;

  foreach_face() {
    double gradP[MULTI_MAX_PHASES];
    for (int j = 0; j < M; j++) {
      scalar zj = ql[j];
      gradP[j] = gmetric(0)*(_mc_p (zj, d, j, 0) - _mc_p (zj, d, j, -1))/Delta;
    }
    for (int m = 0; m < M; m++) {
      double fval = 0.;
      for (int j = 0; j < M; j++) {
        face vector Amj = d->A_cum[min (m, j)];
        fval += Amj.x[]*gradP[j];
      }
      face vector Fm = d->Fl[m];
      Fm.x[] = d->C*fval;
    }
  }

  double maxres = 0.;
  foreach (reduction(max:maxres)) {
    for (int m = 0; m < M; m++) {
      scalar zm = ql[m], rhsm = rhsl[m], resm = resl[m];
      face vector Fm = d->Fl[m];
      resm[] = rhsm[] - zm[];
      foreach_dimension()
        resm[] += (Fm.x[1] - Fm.x[])/(Delta*cm[]);
      if (fabs (resm[]) > maxres)
        maxres = fabs (resm[]);
    }
  }

  return maxres;
}

/**
## Coupled $M \times M$ block-LU relaxation

Setting $z_m[] = 0$ at the current cell splits the discrete operator linearly
into the off-diagonal neighbor contribution (accumulated into `b[m]`) and the
exact analytical cell-diagonal Jacobian
$$
J_{mj} = \delta_{mj} + C \sum_{\text{dim}}
\left( A_{\min(m,j)}^+\, s_j^+ + A_{\min(m,j)}^-\, s_j^- \right),
$$
where `s0[j]`, `s1[j]` are the analytical sensitivities
$\frac{g_\pm}{\Delta^2 c_m}\frac{\partial (P_j[0] - P_j[\pm 1])}{\partial z_j[0]}$
of the left/right face pressure gradient to $z_j[0]$ (in 3D, derived from the
$w = 0.2$ smoothed stencil with $1 + 2w = 1.4$ and $2w = 0.4$). */

trace
static void relax_interfaces (scalar * ql, scalar * rhsl, int lev, void * data)
{
  MultiCoupledData * d = (MultiCoupledData *) data;
  int M = d->M;

#if GAUSS_SEIDEL || _GPU
  for (int parity = 0; parity < 2; parity++)
    foreach_level_or_leaf (lev, nowarning)
      if (level == 0 || ((point.i + parity) % 2) != (point.j % 2))
#else
  foreach_level_or_leaf (lev, nowarning)
#endif
  {
    double J[MULTI_MAX_PHASES][MULTI_MAX_PHASES];
    double b[MULTI_MAX_PHASES];

    for (int m = 0; m < M; m++) {
      scalar zm = ql[m];
      scalar rhsm = rhsl[m];
      zm[] = 0.;
      b[m] = rhsm[];
      for (int j = 0; j < M; j++)
        J[m][j] = (m == j ? 1. : 0.);
    }

    foreach_dimension() {
      double s0[MULTI_MAX_PHASES], s1[MULTI_MAX_PHASES];
      double gradP0[MULTI_MAX_PHASES], gradP1[MULTI_MAX_PHASES];
      double gm0 = gmetric(0)/(sq(Delta)*cm[]);
      double gm1 = gmetric(1)/(sq(Delta)*cm[]);
      for (int j = 0; j < M; j++) {
        scalar zj = ql[j];
        double Pm = _mc_p (zj, d, j, -1);
        double P0 = _mc_p (zj, d, j, 0);
        double Pp = _mc_p (zj, d, j, 1);
        gradP0[j] = gmetric(0)*(P0 - Pm)/Delta;
        gradP1[j] = gmetric(1)*(Pp - P0)/Delta;
#if dimension == 1
        scalar snj = d->signl[j];
        s0[j] = gm0*(d->g[j] + (2.*snj[0] + snj[-1])/sq(Delta));
        s1[j] = gm1*(d->g[j] + (2.*snj[0] + snj[1])/sq(Delta));
#else
        vector sdj = d->sigd[j];
        double d0 = 2.*(sdj.x[0] + sdj.y[0]);
        s0[j] = gm0*(d->g[j] +
                     (d0 + sdj.x[-1] - 0.4*sdj.y[-1])/(1.4*sq(Delta)));
        s1[j] = gm1*(d->g[j] +
                     (d0 + sdj.x[1]  - 0.4*sdj.y[1]) /(1.4*sq(Delta)));
#endif
      }
      for (int m = 0; m < M; m++) {
        double f0 = 0., f1 = 0.;
        for (int j = 0; j < M; j++) {
          face vector Amj = d->A_cum[min (m, j)];
          f0 += Amj.x[0]*gradP0[j];
          f1 += Amj.x[1]*gradP1[j];
          J[m][j] += d->C*(Amj.x[1]*s1[j] + Amj.x[0]*s0[j]);
        }
        b[m] += d->C*(f1 - f0)/(Delta*cm[]);
      }
    }

    _mc_solve_small (M, J, b);

    for (int m = 0; m < M; m++) {
      scalar zm = ql[m];
      zm[] = b[m];
    }
  }
}

/**
## Entry point

Restricts all spatially varying operator coefficients (`cm`, `fm`, `signl`,
`sigd`, `A_cum`) across the multigrid hierarchy and invokes `mg_solve()`. */

static mgstats solve_coupled_interfaces (scalar * zl, scalar * rhsl,
                                         MultiCoupledData * d,
                                         int nrelax, int minlevel,
                                         double tolerance)
{
  scalar * rlist = list_concat ({cm, fm}, d->signl);
  for (int m = 0; m < d->M; m++) {
#if dimension > 1
    vector sd = d->sigd[m];
    foreach_dimension()
      rlist = list_append (rlist, sd.x);
#endif
    face vector Am = d->A_cum[m];
    foreach_dimension()
      rlist = list_append (rlist, Am.x);
  }
  restriction (rlist);
  free (rlist);

  return mg_solve (zl, rhsl, residual_interfaces, relax_interfaces, d,
                   nrelax = nrelax, minlevel = minlevel,
                   tolerance = tolerance);
}

/**
## See also

* [`multi-phase-implicit.h`](multi-phase-implicit.h) — multilayer physics and
  time-stepping integration calling `solve_coupled_interfaces()`.
* [`tests/coupled_helmholtz.c`](tests/coupled_helmholtz.c) — standalone
  manufactured-solution convergence test for `coupled-helmholtz.h`.
* [`hydro-tension.h`](hydro-tension.h) — free-surface tension and curvature
  stencil. */
