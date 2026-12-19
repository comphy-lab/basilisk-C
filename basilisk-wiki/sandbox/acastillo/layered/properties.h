/**
# Fluid Properties for the Non-Boussinesq Multilayer Solver (`properties.h`)

Defines the shared density, viscosity, and phase-grouping primitives used
across [`hydro.h`](hydro.h), [`diffusion.h`](diffusion.h), [`nh.h`](nh.h),
[`implicit.h`](implicit.h), and [`remap.h`](remap.h):

- **Local `nl`-layer fields** (`scalar rho = {-1}`, `scalar mu = {-1}`,
  `scalar phase_id = {-1}`): allocated on demand via `init_local_rho()` /
  `init_local_mu()` (or by [`multi-phase.h`](multi-phase.h) and
  [`baroclinic.h`](baroclinic.h)), with zero field overhead when unused and
  full CPU/GPU/CUDA portability (no host-pointer arrays inside `foreach()`).
- **Host-only phase grouping** (`int * phase = NULL`): used on the host by
  `same_phase()` and `next_phase()` to iterate over contiguous phase blocks.
- **Accessors**: `cell_rho*()`, `face_rho*()`, `baro_ratio_f()`, `rho_at()`,
  `mu_at()`, `nu_at()`, `has_viscosity()`, and `foreach_layer_range()`. */

#ifndef LAYERED_PROPERTIES_H
#define LAYERED_PROPERTIES_H 1

/**
## Host-only phase grouping and layer-range traversal */

int * phase = NULL;
scalar phase_id = {-1};
#define same_phase(l1, l2) (!phase || phase[l1] == phase[l2])
#define same_phase_above() (phase_id.i < 0 || phase_id[] == phase_id[0,0,1])
#define next_phase(l0, l1) do {				\
    (l1) = phase ? (l0) + 1 : nl;			\
    while ((l1) < nl && phase[l1] == phase[l0]) (l1)++;	\
  } while (0)

/**
Inner loop over layer indices `[l0, l1)`, resetting `point.l = 0` on exit. */

macro foreach_layer_range (int l0, int l1, Point p = point) {
  for (p.l = l0; p.l < l1; p.l++)
    {...}
  p.l = 0;
}

/**
## Local density field */

/**
Marks velocity components for mass--momentum consistent advection and
remapping. */

attribute {
  bool is_momentum;
}

scalar rho = {-1};
double rho0 = 1. [0];
bool rho_harmonic = false;
bool momentum_conserving = false;
static bool _own_rho = false;

/**
Allocates and configures the local density field `rho` (called by
[`baroclinic.h`](baroclinic.h), [`multi-phase.h`](multi-phase.h), or user
code). Passing `advect_rho = true` appends `rho` to `tracers` and enables
mass--momentum conserving advection and remapping. */

static inline void init_local_rho (bool advect_rho = true)
{
  if (rho.i < 0) {
    rho = new scalar[nl];
    _own_rho = true;
    reset ({rho}, rho0);
    rho.gradient = gradient;
#if TREE
    rho.refine = refine_linear;
    set_prolongation (rho, refine_linear);
#endif
    set_restriction (rho, restriction_volume_average);
  }
  if (advect_rho) {
    momentum_conserving = true;
    if (!list_lookup (tracers, rho))
      tracers = list_append (tracers, rho);
  }
}

/**
Height-weighted (or harmonic when `rho_harmonic = true`) face density between
two neighbouring cells. */

static inline double _face_rho_vals (double hl, double hr, double rl, double rr)
{
  double r_l = rl > 0. [0] ? rl : rho0;
  double r_r = rr > 0. [0] ? rr : rho0;
  if (rho_harmonic) {
    if (hl > dry && hr > dry)
      return 2.*r_l*r_r/(r_l + r_r);
    if (hl > dry)
      return r_l;
    if (hr > dry)
      return r_r;
    return rho0;
  }
  double w_l = hl > dry ? hl : 0.;
  double w_r = hr > dry ? hr : 0.;
  double den = w_l + w_r;
  return den > 0. ? (w_l*r_l + w_r*r_r)/den : rho0;
}

/**
Cell density at relative layer offset `_k`, current layer, or absolute layer
`_m` (assuming `point.l == 0`), and face density / barotropic scaling
$\rho_0/\rho_f$ at face `_i`. */

#define cell_rho_rel(_rho, _k) \
  ((_rho).i >= 0 ? ((_rho)[0,0,(_k)] > 0. [0] ? (_rho)[0,0,(_k)] : rho0) : 1. [0])
#define cell_rho(_rho) cell_rho_rel (_rho, 0)
#define cell_rho_m(_rho, _m) \
  ((_rho).i >= 0 ? ((_rho)[0,0,(_m)] > 0. [0] ? (_rho)[0,0,(_m)] : rho0) : 1. [0])

#define face_rho(_h, _rho, _i) \
  ((_rho).i >= 0 ? _face_rho_vals ((_h)[(_i)-1], (_h)[_i], (_rho)[(_i)-1], (_rho)[_i]) : 1. [0])
#define face_rho_m(_h, _rho, _i, _m) \
  ((_rho).i >= 0 ? _face_rho_vals ((_h)[(_i)-1,0,(_m)], (_h)[_i,0,(_m)], (_rho)[(_i)-1,0,(_m)], (_rho)[_i,0,(_m)]) : 1. [0])
#define baro_ratio_f(_h, _rho, _i) \
  ((_rho).i >= 0 ? rho0/face_rho (_h, _rho, _i) : 1. [0])

/**
Cell density at absolute layer `l` (valid for any current `point.l`). */

static inline double rho_at (Point point, int l)
{
  int dl = l - point.l;
  return (rho.i >= 0 && rho[0,0,dl] > 0. [0]) ? rho[0,0,dl] : 1. [0];
}

/**
## Viscosity primitives and local viscosity field */

double nu = 0.;
scalar mu = {-1};
vector dtau = {{-1}};
static bool _own_mu = false;

/**
Allocates and configures the local dynamic viscosity field $\mu(x,y,l,t)$. */

static inline void init_local_mu (bool advect_mu = false)
{
  if (mu.i < 0) {
    mu = new scalar[nl];
    _own_mu = true;
    reset ({mu}, 0.);
  }
  mu.gradient = gradient;
#if TREE
  mu.refine = refine_linear;
  set_prolongation (mu, refine_linear);
#endif
  set_restriction (mu, restriction_volume_average);
  if (advect_mu && !list_lookup (tracers, mu))
    tracers = list_append (tracers, mu);
}

/**
Returns `true` if any viscosity source (local `mu` or uniform `nu`) is
active. */

static inline bool has_viscosity (void)
{
  return (mu.i >= 0 || nu > 0.);
}

#define D_l(D, Dl, l) ((Dl) ? (Dl)[l] : (D))

/**
Local dynamic and kinematic viscosity at absolute layer `l` (valid for any
`point.l`). */

static inline double mu_at (Point point, int l)
{
  int dl = l - point.l;
  return mu.i >= 0 ? mu[0,0,dl] : nu*rho_at (point, l);
}

static inline double nu_at (Point point, int l)
{
  double r = rho_at (point, l);
  return r > 0. ? mu_at (point, l)/r : 0.;
}

/**
## Cleanup of owned local property fields */

event cleanup (t = end, last)
{
  if (_own_rho && rho.i >= 0) {
    delete ({rho});
    rho = (scalar){-1};
    _own_rho = false;
  }
  if (_own_mu && mu.i >= 0) {
    delete ({mu});
    mu = (scalar){-1};
    _own_mu = false;
  }
}

#endif // LAYERED_PROPERTIES_H
