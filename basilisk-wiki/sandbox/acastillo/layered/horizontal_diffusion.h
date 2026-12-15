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
\frac{h_l^{n+1}}{L_0} s_l^{n+1} - \Delta t\,\nabla_h\!\cdot\!\left(\frac{h_l}{L_0} D \nabla_h s_l^{n+1}\right)
= \frac{h_l^{n+1}}{L_0} s_l^n, \qquad l = 0,\dots,N_l - 1,
$$

for all $N_l$ layers simultaneously, preserving vector normal/tangential
boundary conditions across every layer.
*/

#include "acastillo/solve/solve.h"

#if dimension == 1
# define _hdiff_op(s) ((alpha.x[1]*(s[1] - s[]) - alpha.x[]*(s[] - s[-1]))/sq(Delta) + lambda[]*s[])
#else
# define _hdiff_op(s) ((alpha.x[1]*(s[1] - s[]) - alpha.x[]*(s[] - s[-1]) + \
                        alpha.y[0,1]*(s[0,1] - s[]) - alpha.y[]*(s[] - s[0,-1]))/sq(Delta) + lambda[]*s[])
#endif

static inline mgstats implicit_horizontal_diffusion_ml (scalar * list, double D, double dt)
{
  mgstats mg = {0};
  if (D > 0.) {
    scalar b = new scalar[nl], lambda = new scalar[nl];
    face vector alpha = new face vector[nl];
    foreach_face()
      foreach_block_inner()
        alpha.x[] = 2.*dt*D*hf.x[]*fm.x[]/((cm[-1] + cm[])*L0);
    foreach()
      foreach_block_inner()
        lambda[] = - cm[]*max(h[], dry)/L0;
    restriction ((scalar *){alpha, lambda});
    for (scalar s in list) {
      foreach()
        foreach_block_inner()
          b[] = lambda[]*s[];
      mg = solve (s, _hdiff_op(s), b[]);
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
