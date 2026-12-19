/**
# Multi-Layer Implicit Horizontal Diffusion (`horizontal_diffusion.h`)

Provides a multi-layer implementation of `implicit_horizontal_diffusion()` built
on [`acastillo/solve/solve.h`](../solve/solve.h). Upstream
[`src/layered/diffusion.h`](/src/layered/diffusion.h) implements
`implicit_horizontal_diffusion()` by calling `poisson()` in a layer-by-layer
loop with a 1-layer temporary field, which may not impose BCs correctly (see
[`sandbox/bugs/layered_implicit_hdiff.c`](/sandbox/bugs/layered_implicit_hdiff.c)).
Here we propose solving the backward-Euler Helmholtz system

$$
\displaystyle
\frac{\rho_l h_l^{n+1}}{L_0} s_l^{n+1}
- \Delta t\,\nabla_h\!\cdot\!\left(\frac{\mu_f h_l}{L_0}\nabla_h s_l^{n+1}\right)
= \frac{\rho_l h_l^{n+1}}{L_0} s_l^n, \qquad l = 0,\dots,N_l - 1,
$$

for all $N_l$ layers simultaneously, preserving vector normal/tangential
boundary conditions across every layer. When local viscosity `mu` (or `rho`)
is active, face values $\mu_f$ default to harmonic averaging
(`mu_harmonic = true`) to prevent stress overshoots across sharp viscosity
contrasts; pass `use_mu = false` when diffusing passive tracers with
diffusivity $D$ (or per-layer `Dl`).
*/

#include "acastillo/solve/solve.h"

#ifndef D_l
# define D_l(D, Dl, l) ((Dl) ? (Dl)[l] : (D))
#endif

#if dimension == 1
# define _hdiff_op(s) ((alpha.x[1]*(s[1] - s[]) - alpha.x[]*(s[] - s[-1]))/sq(Delta) + lambda[]*s[])
#else
# define _hdiff_op(s) ((alpha.x[1]*(s[1] - s[]) - alpha.x[]*(s[] - s[-1]) + \
                        alpha.y[0,1]*(s[0,1] - s[]) - alpha.y[]*(s[] - s[0,-1]))/sq(Delta) + lambda[]*s[])
#endif

bool mu_harmonic = true;

static inline double _hdiff_avg (double a, double b)
{
  if (mu_harmonic)
    return (a > 0. && b > 0.) ? 2.*a*b/(a + b) : 0.;
  return 0.5*(a + b);
}

trace
mgstats implicit_horizontal_diffusion_ml (scalar * list, double D,
					  double dt,
					  double * Dl = NULL,
					  bool use_mu = true)
{
  mgstats mg = {0};
#ifdef LAYERED_PROPERTIES_H
  bool active = (use_mu && mu.i >= 0) || Dl || D > 0.;
#else
  (void) use_mu;
  bool active = Dl || D > 0.;
#endif
  if (active) {
#ifdef LAYERED_PROPERTIES_H
    if (use_mu && mu.i >= 0)
      boundary ({mu});
    if (use_mu && rho.i >= 0)
      boundary ({rho});
#endif
    scalar b = new scalar[nl], lambda = new scalar[nl];
    face vector alpha = new face vector[nl];
    if (Dl) {
      foreach_face()
	foreach_layer() {
	  double muf = Dl[point.l];
#ifdef LAYERED_PROPERTIES_H
	  if (use_mu) {
	    if (mu.i >= 0)
	      muf = _hdiff_avg (mu[-1], mu[]);
	    else if (rho.i >= 0)
	      muf = D*_hdiff_avg (rho[-1] > 0. ? rho[-1] : rho0,
				  rho[]   > 0. ? rho[]   : rho0);
	  }
#endif
	  alpha.x[] = 2.*dt*muf*hf.x[]*fm.x[]/((cm[-1] + cm[])*L0);
	}
    }
    else {
      foreach_face()
	foreach_layer() {
	  double muf = D;
#ifdef LAYERED_PROPERTIES_H
	  if (use_mu) {
	    if (mu.i >= 0)
	      muf = _hdiff_avg (mu[-1], mu[]);
	    else if (rho.i >= 0)
	      muf = D*_hdiff_avg (rho[-1] > 0. ? rho[-1] : rho0,
				  rho[]   > 0. ? rho[]   : rho0);
	  }
#endif
	  alpha.x[] = 2.*dt*muf*hf.x[]*fm.x[]/((cm[-1] + cm[])*L0);
	}
    }
    foreach()
      foreach_layer() {
#ifdef LAYERED_PROPERTIES_H
	double rval = use_mu ? cell_rho (rho) : 1. [0];
#else
	double rval = 1. [0];
#endif
	lambda[] = - cm[]*max(h[], dry)*rval/L0;
      }
    restriction ((scalar *){alpha, lambda});
    for (scalar s in list) {
      foreach()
        foreach_layer()
          b[] = lambda[]*s[];
      mgstats mgs = solve (s, _hdiff_op(s), b[]);
      if (mgs.i >= mg.i)
        mg.i = mgs.i;
      if (mgs.resa >= mg.resa)
        mg.resa = mgs.resa;
      if (mgs.nrelax >= mg.nrelax)
        mg.nrelax = mgs.nrelax;
      mg.resb = max(mg.resb, mgs.resb);
      mg.minlevel = mgs.minlevel;
    }
    delete ((scalar *){b, lambda, alpha});
  }
  return mg;
}

#define implicit_horizontal_diffusion implicit_horizontal_diffusion_ml

/**
## See also

* [`viscous_surface.h`](viscous_surface.h) — viscous free-surface boundary
  conditions using `implicit_horizontal_diffusion()`.
* [`tests/faraday_kumar_1d.c`](tests/faraday_kumar_1d.c) — 1D viscous Faraday
  wave verification against Kumar (1996, Fig. 1).
* [`tests/viscous_lamb_1d.c`](tests/viscous_lamb_1d.c) — 1D viscous gravity
  wave dissipation against Lamb (1932).
* [`acastillo/solve/tests/test_solve_hdiff.c`](../solve/tests/test_solve_hdiff.c)
  — 2D multi-layer horizontal diffusion verification on CPU and GPU.

*/
