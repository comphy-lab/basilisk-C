/**
# Time-Implicit Multi-Phase Extension (`multi-phase-implicit.h`)

Drop-in replacement for [`multi-phase.h`](multi-phase.h) that treats buoyancy
and interfacial surface tension **implicitly** across all $M$ stacked
immiscible interfaces (including the free surface $m = M - 1$ when
[`hydro-tension.h`](hydro-tension.h) is active).

## Mathematical formulation

Consider $M$ immiscible fluid phases indexed $k = 0, \dots, M - 1$ from bottom
to top, occupying layer ranges $[l_0(k), l_1(k))$ with cumulative interface
elevations
$$
z_m = z_b + \sum_{l = 0}^{l_1(m) - 1} h_l, \qquad m = 0, \dots, M - 1,
$$
so $z_{M-1} = \eta$ is the free surface. Each interface $j$ carries a
density jump $\Delta\rho_j = \rho_j - \rho_{j+1}$ (with $\rho_M = 0$ at the
free surface) and surface tension $\sigma_j$.

Linearizing the mean curvature $\kappa_j(z_j^{n+1})$ around $t^n$ with metric
coefficients $(\sigma_{d,j}, \sigma_{n,j})$ gives the linear interfacial
pressure-jump operator
$$
P_j(z_j) = \Delta\rho_j\, g\, z_j - \mathcal{L}_j(z_j),
$$
where $\mathcal{L}_j(z_j) \approx \sigma_j \kappa_j(z_j)$ is a linear
second-order differential operator. Because interface $j$ exerts pressure on
every layer $l < l_1(j)$ beneath it, the $\theta_H$-weighted momentum update
for layer $l$ in phase $k$ receives
$$
-\frac{h_{f,l}}{\rho_{f,l}} \sum_{j=k}^{M-1} \nabla_h P_j.
$$
Integrating continuity from the bottom up to interface $m$ ($l < l_1(m)$)
overlaps with interface $j$'s pressure forcing precisely over layers
$l < l_1(\min(m, j))$, yielding the coupled $M \times M$ elliptic Helmholtz
system
$$
z_m^{n+1} - (\theta_H \Delta t)^2 \nabla_h \!\cdot\!
\left( \sum_{j=0}^{M-1} A_{\min(m,j)}\,\nabla_h P_j(z_j^{n+1}) \right)
= \mathrm{rhs}_m, \qquad m = 0, \dots, M - 1,
$$
where
$$
A_k = \sum_{l=0}^{l_1(k)-1} \frac{h_{f,l}}{\rho_{f,l}}
$$
is the cumulative column mobility from the bottom up to interface $k$. Because
the mobility coupling $A_{mj} = A_{\min(m,j)}$ depends only on $\min(m, j)$,
only $M$ face vectors `A_cum` need to be stored and restricted across
multigrid levels. The coupled multigrid solver itself is implemented in
[`coupled-helmholtz.h`](coupled-helmholtz.h). */

#ifndef IMPLICIT_H
# error "multi-phase-implicit.h requires implicit.h (or nh.h) first"
#endif

/**
Defining `MULTI_PHASE_IMPLICIT` before including [`multi-phase.h`](multi-phase.h)
disables its explicit internal-interface acceleration and removes its explicit
capillary timestep clamp $\Delta t_{\text{cap}}$; users should therefore set
`DT` explicitly. */

#define MULTI_PHASE_IMPLICIT 1
#include "multi-phase.h"
#include "coupled-helmholtz.h"

mgstats mg_coupled = { .nrelax = 4, .minlevel = 1 };
int mc_nrelax = 4;
static scalar * _mc_zn = NULL;

/**
## Interface snapshot at $t^n$

In `event face_fields` (while layer thicknesses `h` are still at $t^n$), we
record the elevations `_mc_zn[m]` of all $M$ interfaces, allocated once on the
first step and freed in `event cleanup`. */

event defaults (i = 0)
{
  mg_coupled = (mgstats){ .nrelax = mc_nrelax, .minlevel = 1 };
}

event face_fields (i++)
{
  if (!_mc_zn) {
    for (int m = 0; m < n_phases; m++) {
      scalar z = new scalar;
      _mc_zn = list_append (_mc_zn, z);
    }
  }

  foreach() {
    double zacc = zb[];
    for (int m = 0; m < n_phases - 1; m++) {
      foreach_layer_range (multi_l0[m], multi_l1[m])
        zacc += h[];
      scalar zm = _mc_zn[m];
      zm[] = zacc;
    }
    scalar ztop = _mc_zn[n_phases - 1];
    ztop[] = eta[];
  }
  boundary (_mc_zn);
}

/**
## Coupled implicit acceleration step

`event acceleration` executes after [`implicit.h`](implicit.h)'s
`event acceleration` and solves for all $M$ interface elevations
simultaneously (including the free surface $m = M - 1$ so thin-film coupling
between internal interfaces and the free surface is captured implicitly). */

event acceleration (i++)
{
  assert (_mc_zn != NULL);
  int M = n_phases;

  /**
  We allocate the temporary work fields for the coupled solve and seed the
  initial guess with the $t^n$ interface elevations $z_m^{(0)} = z_m^n$. */

  MultiCoupledData mcdata;
  mcdata.M = M;
  mcdata.C = sq(theta_H*dt);
  mcdata.signl = NULL;

  scalar * zl = NULL, * rhsl = NULL, * _mc_tmp = NULL;
#if dimension > 1
  scalar * sigd_scalars = NULL;
#endif
  face vector su_cum[MULTI_MAX_PHASES];

  for (int m = 0; m < M; m++) {
    double drho = (m < M - 1) ?
      (multi_rho[m] - multi_rho[m + 1]) : multi_rho[M - 1];
    mcdata.g[m] = drho*G;

    scalar z = new scalar, rhs = new scalar, sn = new scalar;
    zl = list_append (zl, z);
    rhsl = list_append (rhsl, rhs);
    mcdata.signl = list_append (mcdata.signl, sn);
    for (scalar s in (scalar *){z, rhs, sn})
      _mc_tmp = list_append (_mc_tmp, s);

#if dimension > 1
    vector sd = new vector;
    mcdata.sigd[m] = sd;
    foreach_dimension() {
      sigd_scalars = list_append (sigd_scalars, sd.x);
      _mc_tmp = list_append (_mc_tmp, sd.x);
    }
#endif

    face vector sm = new face vector, Am = new face vector, Fm = new face vector;
    su_cum[m] = sm;
    mcdata.A_cum[m] = Am;
    mcdata.Fl[m] = Fm;
    foreach_dimension()
      for (scalar s in (scalar *){sm.x, Am.x, Fm.x})
        _mc_tmp = list_append (_mc_tmp, s);
  }

  foreach() {
    scalar zn, z;
    for (zn, z in _mc_zn, zl)
      z[] = zn[];
  }
  boundary (zl);

  /**
  Evaluating the nonlinear denominator $D = (1 + |\nabla_h z_m^n|^2)^{3/2}$ at
  $t^n$ linearizes $\sigma_m \kappa_m(z_m^{n+1})$ into a second-order linear
  operator with spatially varying coefficients $\sigma_{n,m}$ (and
  $\sigma_{d,m}^x, \sigma_{d,m}^y$ in 3D). */

  foreach() {
    for (int m = 0; m < M; m++) {
      scalar zn = _mc_zn[m];
      scalar sn = mcdata.signl[m];
      double sigm = 0.;
      if (m < M - 1)
        sigm = multi_sig[m];
#ifdef sigma_kappa
      else
        sigm = sigma[];
#endif
#if dimension == 1
      double hx = (zn[1] - zn[-1])/(2.*Delta);
      sn[] = sigm/pow (1. + sq(hx), 1.5);
#else
      double hx = (zn[1] - zn[-1])/(2.*Delta);
      double hy = (zn[0,1] - zn[0,-1])/(2.*Delta);
      double dn = pow (1. + sq(hx) + sq(hy), 1.5);
      vector sd = mcdata.sigd[m];
      sd.x[] = sigm*(1. + sq(hy))/dn;
      sd.y[] = sigm*(1. + sq(hx))/dn;
      sn[] = - 2.*sigm*hx*hy/(4.*dn);
#endif
    }
  }
  boundary (mcdata.signl);
#if dimension > 1
  boundary (sigd_scalars);
#endif

  /**
  For each face, we accumulate the column mobilities $A_k = \sum_{l < l_1(k)}
  h_{f,l}/\rho_{f,l}$, evaluate the $t^n$ internal-interface pressure-gradient
  jumps $-\nabla_h P_j(z_j^n)$ ($j = 0, \dots, M - 2$), build the cumulative
  explicit predictor fluxes `su_cum[k]`, and add the explicit $(1 - \theta_H)$
  internal-interface acceleration to `ha`. */

  foreach_face() {
    double cum_mob = 0.;
    for (int k = 0; k < M; k++) {
      foreach_layer_range (multi_l0[k], multi_l1[k]) {
        double rl = rho.i >= 0 ? face_rho (h, rho, 0) : multi_rho[k];
        cum_mob += hf.x[]/rl;
      }
      face vector Ak = mcdata.A_cum[k];
      Ak.x[] = cum_mob;
    }

    double dp_int_n[MULTI_MAX_PHASES];
    for (int j = 0; j < M - 1; j++) {
      scalar znj = _mc_zn[j];
      dp_int_n[j] = gmetric(0)*(_mc_p (znj, &mcdata, j, -1) -
                                _mc_p (znj, &mcdata, j, 0))/Delta;
    }

    double cum = 0.;
    for (int k = 0; k < M; k++) {
      double dp_k = 0.;
      for (int j = k; j < M - 1; j++)
        dp_k += dp_int_n[j];

      foreach_layer_range (multi_l0[k], multi_l1[k]) {
        double rl = rho.i >= 0 ? face_rho (h, rho, 0) : multi_rho[k];
        double a_int_l = (k < M - 1) ? dp_k/rl : 0. [1,-2];
        double hl = h[-1] > dry ? h[-1] : 0.;
        double hr = h[] > dry ? h[] : 0.;
        double uf = hl > 0. || hr > 0. ? (hl*u.x[-1] + hr*u.x[])/(hl + hr) : 0.;
        double a_exp_l = ha.x[] + hf.x[]*a_int_l;
        cum += (1. - theta_H)*hu.x[] + theta_H*hf.x[]*uf
             + theta_H*(1. - theta_H)*dt*a_exp_l;
        if (k < M - 1)
          ha.x[] += (1. - theta_H)*hf.x[]*a_int_l;
      }
      face vector sk = su_cum[k];
      sk.x[] = cum;
    }
  }

  foreach() {
    for (int m = 0; m < M; m++) {
      scalar zn = _mc_zn[m];
      scalar rhs = rhsl[m];
      face vector sm = su_cum[m];
      rhs[] = zn[];
      foreach_dimension()
        rhs[] -= dt*(sm.x[1] - sm.x[])/(Delta*cm[]);
    }
  }

  /**
  We solve the coupled $M \times M$ Helmholtz system for all $M$ interface
  elevations simultaneously via
  [`solve_coupled_interfaces()`](coupled-helmholtz.h#entry-point). */

  mg_coupled = solve_coupled_interfaces (zl, rhsl, &mcdata,
                                         mc_nrelax, mg_coupled.minlevel,
                                         TOLERANCE);

  /**
  Using the newly solved interface elevations $z_0^{n+1}, \dots, z_{M-2}^{n+1}$,
  we inject the implicit $\theta_H$ internal-interface accelerations into `ha`
  for all layers beneath each internal interface ($k < M - 1$), leaving the
  free surface ($m = M - 1$) to [`implicit.h`](implicit.h) / [`nh.h`](nh.h). */

  foreach_face() {
    double dp_int_imp[MULTI_MAX_PHASES];
    for (int j = 0; j < M - 1; j++) {
      scalar zj = zl[j];
      dp_int_imp[j] = gmetric(0)*(_mc_p (zj, &mcdata, j, -1) -
                                  _mc_p (zj, &mcdata, j, 0))/Delta;
    }
    for (int k = 0; k < M - 1; k++) {
      double dp_k = 0.;
      for (int j = k; j < M - 1; j++)
        dp_k += dp_int_imp[j];
      foreach_layer_range (multi_l0[k], multi_l1[k]) {
        double rl = rho.i >= 0 ? face_rho (h, rho, 0) : multi_rho[k];
        ha.x[] += theta_H*hf.x[]*dp_k/rl;
      }
    }
  }

  delete (_mc_tmp), free (_mc_tmp);
  free (zl), free (rhsl), free (mcdata.signl);
#if dimension > 1
  free (sigd_scalars);
#endif
}

/**
## Cleanup */

event cleanup (t = end)
{
  if (_mc_zn) {
    delete (_mc_zn), free (_mc_zn);
    _mc_zn = NULL;
  }
}

/**
## See also

* [`coupled-helmholtz.h`](coupled-helmholtz.h) — standalone coupled $M \times M$
  multigrid solver kernel.
* [`multi-phase.h`](multi-phase.h) — explicit multi-phase counterpart.
* [`two-phase-implicit.h`](two-phase-implicit.h) — backward-compatible
  two-fluid wrapper.
* [`hydro-tension.h`](hydro-tension.h) — free-surface tension and curvature
  stencil.
* [`tests/three_fluid_implicit.c`](tests/three_fluid_implicit.c) — three-fluid
  thin-film standing wave at $10\times\Delta t_{\text{cap}}$.
* [`tests/kt94_faraday.c`](tests/kt94_faraday.c) — viscous two-fluid Faraday
  instability test using `two-phase-implicit.h`. */
