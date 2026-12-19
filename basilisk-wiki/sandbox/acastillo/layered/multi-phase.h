/**
# Multi-Phase Immiscible Extension (`multi-phase.h`)

Models $M$ (`n_phases <= MULTI_MAX_PHASES`) immiscible fluid phases stacked in
a single non-Boussinesq multilayer column:

* Phase $k \in \{0, \dots, M-1\}$ (bottom to top) occupies `multi_nl[k]` layers
  with reference density `multi_rho[k]` and dynamic viscosity `multi_mu[k]`.
* Internal interface $m \in \{0, \dots, M-2\}$ separates phase $m$ (below) from
  phase $m+1$ (above), with interfacial tension `multi_sig[m]`.
* Compatible with local density/viscosity ([`baroclinic.h`](baroclinic.h),
  `scalar rho`, `scalar mu`): allocates `nl`-layer `scalar rho` (and `scalar mu`
  when any `multi_mu[k] > 0`) with `rho0 = multi_rho[n_phases - 1]`.
*/

#ifndef MULTI_PHASE_H
#define MULTI_PHASE_H 1

#ifndef MULTI_MAX_PHASES
# define MULTI_MAX_PHASES 8
#endif

int n_phases = 2;
double multi_rho[MULTI_MAX_PHASES] = {1. [0]};
double multi_mu[MULTI_MAX_PHASES]  = {0.};
double multi_sig[MULTI_MAX_PHASES] = {0.};
int multi_nl[MULTI_MAX_PHASES]     = {0};
int multi_l0[MULTI_MAX_PHASES]     = {0};
int multi_l1[MULTI_MAX_PHASES]     = {0};
static bool _multi_arrays_init = false;
static bool _own_phase_id = false;

/**
## Layer property setup

Allocates and initializes the host phase-index array `phase` (plus `beta` when
[`remap.h`](remap.h) is active) and populates the `nl`-layer `scalar rho`,
`scalar mu` (when any phase is viscous), and `scalar phase_id` (when
`n_phases > 1`), setting `rho0 = multi_rho[n_phases - 1]`. If `multi_nl` is
left at zero, the `nl` layers are divided evenly across all `n_phases` phases. */

static void _multi_setup_layers (void)
{
  if (_multi_arrays_init)
    return;
  assert (n_phases >= 1 && n_phases <= MULTI_MAX_PHASES);
  int sum_nl = 0;
  for (int k = 0; k < n_phases; k++)
    sum_nl += multi_nl[k];
  if (sum_nl == 0) {
    assert (nl % n_phases == 0);
    int nlp = nl/n_phases;
    for (int k = 0; k < n_phases; k++)
      multi_nl[k] = nlp;
  }
  else
    assert (sum_nl == nl);

  free (phase); phase = malloc (nl*sizeof(int));

  bool any_mu = false;
  int l = 0;
  for (int k = 0; k < n_phases; k++) {
    if (multi_rho[k] <= 0. [0])
      multi_rho[k] = 1. [0];
    if (multi_mu[k] > 0.)
      any_mu = true;
    multi_l0[k] = l;
    for (int j = 0; j < multi_nl[k]; j++, l++) {
      phase[l] = k;
#ifdef REMAP_H
      if (beta)
        beta[l] = 1./multi_nl[k];
#endif
    }
    multi_l1[k] = l;
  }
  rho0 = multi_rho[n_phases - 1];

  init_local_rho (advect_rho = false);
  if (any_mu)
    init_local_mu (advect_mu = false);
  if (n_phases > 1 && phase_id.i < 0) {
    phase_id = new scalar[nl];
    _own_phase_id = true;
  }
  for (int k = 0; k < n_phases; k++) {
    double rk = multi_rho[k], mk = multi_mu[k];
    int l0 = multi_l0[k], l1 = multi_l1[k];
    foreach()
      foreach_layer_range (l0, l1) {
        rho[] = rk;
        if (any_mu)
          mu[] = mk;
        if (phase_id.i >= 0)
          phase_id[] = k;
      }
  }
  _multi_arrays_init = true;
}

static void _multi_cleanup_layers (void)
{
  if (!_multi_arrays_init)
    return;
  free (phase), phase = NULL;
  if (_own_phase_id && phase_id.i >= 0) {
    delete ({phase_id});
    phase_id = (scalar){-1};
    _own_phase_id = false;
  }
  _multi_arrays_init = false;
}

/**
Grid-scale capillary timestep $\min_m \frac{1}{2}\sqrt{\frac{(\rho_m + \rho_{m+1})\Delta^3}{2\pi\sigma_m}}$
across all $M$ interfaces (including the top surface with tension `sig_top`). */

static inline double multi_dt_cap_grid (double sig_top)
{
  double dx = L0/N;
  double dtc = HUGE;
  for (int m = 0; m < n_phases; m++) {
    double sigm = (m < n_phases - 1) ? multi_sig[m] : sig_top;
    if (sigm > 0.) {
      double rsum = multi_rho[m] + (m < n_phases - 1 ? multi_rho[m + 1] : 0. [0]);
      double dt_m = 0.5*sqrt (rsum*cube(dx)/(2.*pi*sigm));
      if (dt_m < dtc)
        dtc = dt_m;
    }
  }
  return dtc;
}

event defaults (i = 0)
{
  _multi_setup_layers();
}

#ifdef REMAP_H
/**
## Interface-clustered layer distribution

Clusters thin layers toward the upper interface of each lower phase
($k < M - 1$) and toward the bottom of the top phase ($k = M - 1$). */

void geometric_beta_multi (double rmin)
{
  for (int k = 0; k < n_phases; k++)
    geometric_beta (rmin, k < n_phases - 1, multi_l0[k], multi_nl[k]);
}
#endif

#ifndef MULTI_PHASE_IMPLICIT
/**
## Capillary timestep constraint

When internal surface tension is treated explicitly, each interface $m$
with $\sigma_m > 0$ enforces the capillary stability limit
$\Delta t \le \frac{1}{2}\sqrt{\frac{(\rho_m + \rho_{m+1})\Delta^3}{2\pi\sigma_m}}$. */

event face_fields (i++)
{
  for (int m = 0; m < n_phases - 1; m++) {
    double sigm = multi_sig[m];
    if (sigm > 0.) {
      double rsum = multi_rho[m] + multi_rho[m + 1];
      if (is_constant(cm) && is_constant(fm.x)) {
	double Delta = L0/(1 << depth());
	double omega = sqrt (2.*pi*sigm/(rsum*cube(Delta)));
	if (omega > 0.) {
	  double dt_cap = 0.5*constant(cm)/(omega*constant(fm.x));
	  if (dt_cap < dtmax)
	    dtmax = dt_cap;
	}
      }
      else
	foreach_face (reduction (min:dtmax)) {
	  double omega = sqrt (2.*pi*sigm/(rsum*cube(Delta)));
	  if (omega > 0.) {
	    double dt_cap = 0.5*min(cm[], cm[-1])/(omega*fm.x[]);
	    if (dt_cap < dtmax)
	      dtmax = dt_cap;
	  }
	}
    }
  }
}

/**
## Internal buoyancy and interfacial tension

For each internal interface $z_m = z_b + \sum_{l < l_1(m)} h_l$ ($m = 0,\dots,M-2$),
we add the hydrostatic buoyancy jump $(\rho_m - \rho_{m+1}) g \nabla_h z_m$ and
Laplace pressure jump $-\sigma_m \nabla_h \kappa_m$ (using the `0.2`-smoothed
9-point curvature stencil of [`hydro-tension.h`](hydro-tension.h) in 3D) to
all layers $l < l_1(m)$ below the interface. */

event acceleration (i++)
{
  for (int m = 0; m < n_phases - 1; m++) {
    double drho = multi_rho[m] - multi_rho[m + 1];
    double sigm = multi_sig[m];
    if (drho == 0. && sigm <= 0.)
      continue;

    scalar zm[];
    foreach() {
      double z = zb[];
      foreach_layer_range (0, multi_l1[m])
        z += h[];
      zm[] = z;
    }

    scalar kappa = {-1};
    if (sigm > 0.) {
      kappa = new scalar;
      foreach() {
        coord dz, d2z;
        double n2 = 1., num = 0.;
        foreach_dimension() {
          dz.x = (zm[1] - zm[-1])/(2.*Delta);
#if dimension == 1
          d2z.x = (zm[1] + zm[-1] - 2.*zm[])/sq(Delta);
#else
          d2z.x = (0.2*(zm[1,1] + zm[-1,1] - 2.*zm[0,1] +
                        zm[1,-1] + zm[-1,-1] - 2.*zm[0,-1]) +
                   zm[1] + zm[-1] - 2.*zm[])/((1. + 2.*0.2)*sq(Delta));
#endif
          n2 += sq(dz.x);
        }
        foreach_dimension()
          num += (n2 - sq(dz.x))*d2z.x;
#if dimension > 1
        double dxy = (zm[1,1] - zm[1,-1] - zm[-1,1] + zm[-1,-1])/
          (4.*sq(Delta));
        num -= 2.*dz.x*dz.y*dxy;
#endif
        kappa[] = num/pow (n2, 1.5);
      }
    }

    foreach_face() {
      double dp = 0.;
      if (drho != 0.)
        dp -= drho*G*gmetric(0)*(zm[] - zm[-1])/Delta;
      if (sigm > 0.)
        dp += sigm*gmetric(0)*(kappa[] - kappa[-1])/Delta;
      if (dp != 0.)
        foreach_layer_range (0, multi_l1[m])
          ha.x[] += hf.x[]*dp/face_rho (h, rho, 0);
    }

    if (kappa.i >= 0)
      delete ({kappa});
  }
}
#endif // !MULTI_PHASE_IMPLICIT

#ifdef NH
# include "viscous_interface.h"
#endif

event cleanup (t = end)
{
  _multi_cleanup_layers();
}

/**
## See also

* [`multi-phase-implicit.h`](multi-phase-implicit.h) — coupled $M\times M$
  time-implicit replacement removing the capillary timestep constraint.
* [`two-phase.h`](two-phase.h) — backward-compatible two-fluid wrapper.
* [`viscous_interface.h`](viscous_interface.h) — linearized viscous stress
  jump conditions at internal interfaces (included automatically with `nh.h`).
* [`baroclinic.h`](baroclinic.h) — spatially varying density anomaly within
  each phase. */

#endif // !MULTI_PHASE_H
