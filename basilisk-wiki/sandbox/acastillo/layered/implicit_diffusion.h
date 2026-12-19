/**
# Unsplit Anisotropic Implicit Diffusion (`implicit_diffusion.h`)

Unifies horizontal and vertical implicit diffusion in the multilayer solver
into a single unsplit multigrid solve via [`solve_column()`](../solve/solve_column.h),
supporting independent horizontal and vertical diffusivities `(Dh, Dv)` (or
dynamic viscosities when `use_mu = true`), 3rd-order bottom and top
Navier-slip / Neumann boundary conditions, harmonic dynamic-viscosity
weighting, and interfacial shear jumps `dtau_c`:

* `Dh == 0` $\to$ 1-pass direct per-column `solve_tridiagonal()` (zero MG cost),
* `Dv == 0` $\to$ layer-by-layer `solve()` (`implicit_horizontal_diffusion`),
* `Dh > 0 && Dv > 0` $\to$ unsplit `solve_column()` (CPU + `_GPU`).
*/

#include "acastillo/solve/solve.h"
#include "acastillo/solve/solve_column.h"

#if dimension == 1
# define _idiff_hflux(alpha, s) \
  ((alpha.x[1]*(s[1] - s[]) - alpha.x[]*(s[] - s[-1]))/sq(Delta))
#else
# define _idiff_hflux(alpha, s) \
  ((alpha.x[1]*(s[1] - s[]) - alpha.x[]*(s[] - s[-1]) + \
    alpha.y[0,1]*(s[0,1] - s[]) - alpha.y[]*(s[] - s[0,-1]))/sq(Delta))
#endif

#define _idiff_op(s) (                                                        \
  lambda[]*s[] - _idiff_hflux (alpha, s)                                      \
  - (point.l < nl - 1 ? gv[0,0,1]*(s[0,0,1] - s[])                            \
                      : (-gt0[]*s[] - gt1[]*s[0,0,-1]))                       \
  + (point.l > 0      ? gv[]*(s[] - s[0,0,-1])                                \
                      : (gb0[]*s[] + gb1[]*s[0,0,1]))                         \
)

/**
Third-order Navier-slip boundary weights for boundary-layer thickness `h0`,
adjacent layer `h1`, slip length `lam`, wall viscosity `mu_w`, and `scale*dt`. */

macro _navier_weights (double h0, double h1, double lam, double mu_w,
		       double sdt, double s_wall,
		       double g0, double g1, double rhs_w)
{
  double _den = h0*sq(h0 + h1) + 2.*lam*(3.*h0*h1 + 2.*sq(h0) + sq(h1));
  if (_den > 0.) {
    double _fac = 2.*sdt*mu_w/_den;
    g0    =   _fac*(sq(h1) + 3.*h0*h1 + 3.*sq(h0));
    g1    = - _fac*sq(h0);
    rhs_w =   _fac*(sq(h1) + 3.*h0*h1 + 2.*sq(h0))*s_wall;
  }
}

trace
mgstats implicit_diffusion (scalar * list,
			    double Dh, double Dv, double dt,
			    double * Dhl = NULL,
			    double * Dvl = NULL,
			    bool use_mu = false,
			    bool harmonic = true,
			    scalar dtau_c = (scalar){-1},
			    scalar dst = (scalar){-1},
			    double s_b = 0.,
			    double lambda_b = 0.,
			    double s_t = 0.,
			    double lambda_t = HUGE)
{
  mgstats mg = {0};
  bool has_h = (Dhl != NULL || Dh > 0.);
  bool has_v = (Dvl != NULL || Dv > 0.);
  if (use_mu && mu.i >= 0)
    has_h = has_v = true;
  if (!has_h && !has_v)
    ;
  // Fast paths: pure vertical (1-pass Thomas) or pure horizontal (solve()).
  else if (!has_h) {
    for (scalar s in list)
      foreach()
	_vertical_diffusion (point, h, s, dt, Dv,
			     dst.i >= 0 ? dst[] : 0.,
			     s_b, lambda_b,
			     use_mu, harmonic, dtau_c, s_t, lambda_t);
  }
  else if (!has_v)
    mg = implicit_horizontal_diffusion (list, Dh, dt, Dhl, use_mu);
  else {

  // Normalize properties once into nl-layer scalars so all solver loops are
  // identical on CPU and GPU (no host-pointer checks inside foreach).
  scalar rho_f = new scalar[nl], mu_h = new scalar[nl], mu_v = new scalar[nl];
  bool own_rho = !(use_mu && rho.i >= 0);
  bool own_mu  = !(use_mu && mu.i >= 0);
  if (!own_rho) { delete ({rho_f}); rho_f = rho; }
  if (!own_mu)  { delete ({mu_h, mu_v}); mu_h = mu; mu_v = mu; }

  if (own_rho) {
    foreach()
      foreach_layer()
	rho_f[] = 1. [0];
  }
  if (own_mu) {
    foreach()
      foreach_layer() {
	double rv = rho_f[] > 0. ? rho_f[] : rho0;
#if _GPU
	mu_h[] = Dh*rv;
	mu_v[] = Dv*rv;
#else
	mu_h[] = D_l (Dh, Dhl, point.l)*rv;
	mu_v[] = D_l (Dv, Dvl, point.l)*rv;
#endif
      }
  }
  boundary ({mu_h, mu_v});

  // Precompute horizontal & vertical conductances and boundary forcing.
  scalar b = new scalar[nl], lambda = new scalar[nl], gv = new scalar[nl];
  scalar gb0 = new scalar[nl], gb1 = new scalar[nl];
  scalar gt0 = new scalar[nl], gt1 = new scalar[nl];
  scalar bc_rhs = new scalar[nl];
  face vector alpha = new face vector[nl];

  foreach_face()
    foreach_layer()
      alpha.x[] = 2.*dt*_hdiff_avg (mu_h[-1], mu_h[])
	*hf.x[]*fm.x[]/((cm[-1] + cm[])*L0);

  bool dst_is_const = (dst.i < 0 || is_constant (dst));
  double dst_const = (dst.i >= 0 && is_constant (dst)) ? constant (dst) : 0.;
  bool has_dst = (dst.i >= 0 && (!dst_is_const || dst_const != 0.));

  foreach() {
    double scale = cm[]/L0, sdt = scale*dt;
    double dst_val = dst_is_const ? dst_const : dst[];
    foreach_layer() {
      int l = point.l;
      double rv = rho_f[] > 0. ? rho_f[] : rho0;
      lambda[] = scale*max (h[], dry)*rv;
      gv[] = 0.;
      gb0[] = 0.; gb1[] = 0.;
      gt0[] = 0.; gt1[] = 0.;
      bc_rhs[] = 0.;

      if (l > 0) {
	double hm = h[0,0,-1], hp = h[];
	double mum = mu_v[0,0,-1], mup = mu_v[];
	if (use_mu && harmonic) {
	  if (mum > 0. && mup > 0.)
	    gv[] = 2.*sdt/(hm/mum + hp/mup);
	}
	else if (hm + hp > 0.)
	  gv[] = 2.*sdt*mup/(hm + hp);
      }
      if (l == 0 && nl >= 2) {
	double g0 = 0., g1 = 0., rw = 0.;
	_navier_weights (h[], h[0,0,1], lambda_b, mu_v[], sdt, s_b, g0, g1, rw);
	gb0[] = g0; gb1[] = g1; bc_rhs[] += rw;
      }
      if (l == nl - 1) {
	if (lambda_t < HUGE && nl >= 2) {
	  double g0 = 0., g1 = 0., rw = 0.;
	  _navier_weights (h[], h[0,0,-1], lambda_t, mu_v[], sdt, s_t, g0, g1, rw);
	  gt0[] = g0; gt1[] = g1; bc_rhs[] += rw;
	}
	else if (has_dst)
	  bc_rhs[] += sdt*mu_v[]*dst_val;
      }
    }
  }

  restriction ((scalar *){alpha, lambda, gv, gb0, gb1, gt0, gt1});

  for (scalar s in list) {
    foreach() {
      double sdt = cm[]*dt/L0;
      foreach_layer() {
	int l = point.l;
	b[] = lambda[]*s[] + bc_rhs[];
	if (dtau_c.i >= 0) {
	  if (l < nl - 1 && dtau_c[] != 0.) {
	    double den = h[]*mu_v[0,0,1] + h[0,0,1]*mu_v[];
	    if (den > 0.)
	      b[] -= sdt*(h[0,0,1]*mu_v[]/den)*dtau_c[];
	  }
	  if (l > 0 && dtau_c[0,0,-1] != 0.) {
	    double den = h[0,0,-1]*mu_v[] + h[]*mu_v[0,0,-1];
	    if (den > 0.)
	      b[] -= sdt*(h[0,0,-1]*mu_v[]/den)*dtau_c[0,0,-1];
	  }
	}
      }
    }
    mgstats mgs = solve_column (s, _idiff_op(s), b[]);
    if (mgs.i >= mg.i) mg.i = mgs.i;
    if (mgs.resa >= mg.resa) mg.resa = mgs.resa;
    if (mgs.nrelax >= mg.nrelax) mg.nrelax = mgs.nrelax;
    mg.resb = max (mg.resb, mgs.resb);
    mg.minlevel = mgs.minlevel;
  }

  if (own_rho) delete ({rho_f});
  if (own_mu)  delete ({mu_h, mu_v});
  delete ((scalar *){b, lambda, gv, gb0, gb1, gt0, gt1, bc_rhs, alpha});
  }
  return mg;
}

/**
## Automatic `viscous_term` hook

Including `implicit_diffusion.h` sets `unsplit_diffusion = true` and replaces
the split viscous passes in `diffusion.h`, `nh.h`, and `viscous_surface.h`
with a single unsplit solve for `u` (with `±dt*ha` predictor-corrector) and
`w` (when `nh.h` is included). Set `nu_h` to override the horizontal kinematic
viscosity independently of `nu`. */

double nu_h = 0.;

static void _unsplit_viscous_term (void)
{
  if (has_viscosity()) {
    double nuh = nu_h > 0. ? nu_h : nu;
    bool has_dtau = (dtau.x.i >= 0);
    foreach()
      foreach_layer()
	foreach_dimension()
	  u.x[] += dt*(ha.x[] + ha.x[1])/(hf.x[] + hf.x[1] + dry);
    foreach_dimension() {
      double sb = is_constant (u_b.x)      ? constant (u_b.x)      : 0.;
      double lb = is_constant (lambda_b.x) ? constant (lambda_b.x) : 0.;
      double st = is_constant (u_t.x)      ? constant (u_t.x)      : 0.;
      double lt = is_constant (lambda_t.x) ? constant (lambda_t.x) : HUGE;
      implicit_diffusion ({u.x}, nuh, nu, dt, NULL, NULL, true, true,
			  has_dtau ? dtau.x : (scalar){-1},
			  dut.x, sb, lb, st, lt);
    }
    foreach()
      foreach_layer()
	foreach_dimension()
	  u.x[] -= dt*(ha.x[] + ha.x[1])/(hf.x[] + hf.x[1] + dry);
#if NH
    implicit_diffusion ({w}, nuh, nu, dt, NULL, NULL, true, false,
			(scalar){-1}, dwt, 0., 0.,
			0., rigid ? 0. : HUGE);
#endif
  }
}

event defaults (i = 0)
{
  unsplit_diffusion = true;
  unsplit_viscous_hook = _unsplit_viscous_term;
}

/**
## See also

* [`diffusion.h`](diffusion.h) — vertical diffusion and explicit horizontal diffusion.
* [`horizontal_diffusion.h`](horizontal_diffusion.h) — multi-layer implicit horizontal diffusion.
* [`solve_column.h`](../solve/solve_column.h) — vertical-column multigrid solver.
* [`tests/implicit_diffusion.c`](tests/implicit_diffusion.c) — anisotropic & variable-$(\rho, \mu)$ verification test.
*/
