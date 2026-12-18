/**
# Fluid Properties for the Non-Boussinesq Multilayer Solver (`properties.h`)

Defines the shared density, viscosity, and phase-grouping primitives used
across [`hydro.h`](hydro.h), [`diffusion.h`](diffusion.h), [`nh.h`](nh.h),
[`implicit.h`](implicit.h), and [`remap.h`](remap.h):

- **Per-layer arrays** (`rhol`, `mul`, `phase`): lightweight constant-in-phase
  properties with zero field overhead when unused (`NULL`).
- **Local fields** (`scalar rho = {-1}`, `scalar mu = {-1}`): optional
  spatiotemporally varying $\rho(x,y,l,t)$ and $\mu(x,y,l,t)$, allocated on
  demand via `init_local_rho()` / `init_local_mu()`.
- **Accessors**: `rho_l()`, `baro_ratio()`, `cell_rho*()`, `face_rho*()`,
  `rho_at()`, `mu_at()`, `nu_at()`, `has_viscosity()`, `kinematic_viscosity()`,
  and phase-block traversal (`same_phase()`, `next_phase()`,
  `foreach_layer_range()`). */

#ifndef LAYERED_PROPERTIES_H
#define LAYERED_PROPERTIES_H 1

/**
## Per-layer density and phase grouping */

double * rhol = NULL;
int * phase = NULL;
#define rho_l(l) (rhol ? rhol[l] : 1. [0])
#define baro_ratio(l) (rhol ? rhol[nl - 1]/rhol[l] : 1. [0])
#define same_phase(l1, l2) (!phase || phase[l1] == phase[l2])
#define next_phase(l0, l1) do {				\
    (l1) = phase ? (l0) + 1 : nl;			\
    while ((l1) < nl && phase[l1] == phase[l0]) (l1)++;	\
  } while (0)

// Inner loop over layer indices [l0, l1), resetting point.l = 0 on exit
macro foreach_layer_range (int l0, int l1, Point p = point) {
  for (p.l = l0; p.l < l1; p.l++)
    {...}
  p.l = 0;
}

/**
## Local density field */

// Marks velocity components for mass-momentum consistent advection/remapping
attribute {
  bool is_momentum;
}

scalar rho = {-1};
double rho0 = 1. [0];
bool rho_harmonic = false;
bool momentum_conserving = false;
static bool _rho_owned = false;

// Allocate and configure local density field rho (called by baroclinic.h or user)
static inline void init_local_rho (bool advect_rho = true)
{
  if (rho.i < 0) {
    rho = new scalar[nl];
    _rho_owned = true;
    reset ({rho}, rho0);
    rho.gradient = gradient;
#if TREE
    rho.refine = refine_linear;
    set_prolongation (rho, refine_linear);
#endif
    set_restriction (rho, restriction_volume_average);
    momentum_conserving = true;
    if (advect_rho && !list_lookup (tracers, rho))
      tracers = list_append (tracers, rho);
  }
}

// Height-weighted (or harmonic if rho_harmonic) face density between two cells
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
  double w_l = hl > dry ? hl : 0. [1];
  double w_r = hr > dry ? hr : 0. [1];
  double den = w_l + w_r;
  return den > 0. [1] ? (w_l*r_l + w_r*r_r)/den : rho0;
}

// Cell density at relative layer offset _k, current layer, or absolute layer _m (point.l == 0)
#define cell_rho_rel(_rho, _k) \
  ((_rho).i >= 0 ? ((_rho)[0,0,(_k)] > 0. [0] ? (_rho)[0,0,(_k)] : rho0) : rho_l(point.l + (_k)))
#define cell_rho(_rho) cell_rho_rel (_rho, 0)
#define cell_rho_m(_rho, _m) \
  ((_rho).i >= 0 ? ((_rho)[0,0,(_m)] > 0. [0] ? (_rho)[0,0,(_m)] : rho0) : rho_l(_m))

// Face density at face _i (current layer or absolute layer _m) and barotropic scaling rho0/rho_f
#define face_rho(_h, _rho, _i) \
  ((_rho).i >= 0 ? _face_rho_vals ((_h)[(_i)-1], (_h)[_i], (_rho)[(_i)-1], (_rho)[_i]) : rho_l(point.l))
#define face_rho_m(_h, _rho, _i, _m) \
  ((_rho).i >= 0 ? _face_rho_vals ((_h)[(_i)-1,0,(_m)], (_h)[_i,0,(_m)], (_rho)[(_i)-1,0,(_m)], (_rho)[_i,0,(_m)]) : rho_l(_m))
#define baro_ratio_f(_h, _rho, _i) \
  ((_rho).i >= 0 ? rho0/face_rho (_h, _rho, _i) : baro_ratio(point.l))

// Cell density at absolute layer l (valid for any current point.l)
static inline double rho_at (Point point, int l)
{
  int dl = l - point.l;
  return (rho.i >= 0 && rho[0,0,dl] > 0. [0]) ? rho[0,0,dl] : rho_l(l);
}

/**
## Viscosity primitives and local viscosity field */

double nu = 0.;
double * mul = NULL;
scalar mu = {-1};
vector dtau = {{-1}};
static bool _own_mu = false;

// Allocate and configure local dynamic viscosity field mu(x,y,l,t)
static inline void init_local_mu (bool advect_mu = false)
{
  if (mu.i < 0) {
    mu = new scalar[nl];
    _own_mu = true;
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

// True if any viscosity source (local mu, uniform nu, or per-layer mul) is active
static inline bool has_viscosity (void)
{
  if (mu.i >= 0 || nu > 0.)
    return true;
  if (mul)
    for (int l = 0; l < nl; l++)
      if (mul[l] > 0.)
	return true;
  return false;
}

#define mu_l(l) (mul ? mul[l] : nu*rho_l(l))
#define D_l(D, Dl, l) ((Dl) ? (Dl)[l] : (D))

// Local dynamic and kinematic viscosity at absolute layer l (valid for any point.l)
static inline double mu_at (Point point, int l)
{
  int dl = l - point.l;
  return mu.i >= 0 ? mu[0,0,dl] : (mul ? mul[l] : nu*rho_at (point, l));
}

static inline double nu_at (Point point, int l)
{
  double r = rho_at (point, l);
  return r > 0. ? mu_at (point, l)/r : 0.;
}

// Per-layer kinematic viscosity array mul[l]/rhol[l] (NULL when uniform nu or local mu)
static inline double * kinematic_viscosity (double * buf)
{
  if (!mul || mu.i >= 0)
    return NULL;
  for (int l = 0; l < nl; l++)
    buf[l] = mul[l]/rho_l(l);
  return buf;
}

/**
## Cleanup of owned local property fields */

event cleanup (t = end, last)
{
  if (_rho_owned && rho.i >= 0) {
    delete ({rho});
    rho = (scalar){-1};
    _rho_owned = false;
  }
  if (_own_mu && mu.i >= 0) {
    delete ({mu});
    mu = (scalar){-1};
    _own_mu = false;
  }
}

#endif // LAYERED_PROPERTIES_H
