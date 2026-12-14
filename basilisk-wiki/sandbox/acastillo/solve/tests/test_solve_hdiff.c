/**
# Test for `acastillo/solve/solve.h`: Multi-layer 2D implicit horizontal diffusion

Verifies simultaneous `nl`-layer (`nl = 4`) implicit horizontal diffusion
$$
h_l \frac{\mathbf{u}_l^{n+1} - \mathbf{u}_l^n}{\Delta t}
  = \nabla_h \cdot (D\, h_l \nabla_h \mathbf{u}_l^{n+1})
$$
of a 2-component layered velocity vector `u = {u.x, u.y}` using `solve()` with
distinct thickness $h_l = 0.5 + 0.4\,l$ and mode number $m = l + 1$ per layer,
on both:

1. **4-wall free-slip box** (`u.n = 0`, `du.t/dn = 0`), and
2. **Doubly-periodic domain**,

checking against the exact discrete backward-Euler decay across all layers. */

#define BGHOSTS 2
#define LAYERS 1
#include "grid/multigrid.h"
#include "layered/hydro.h"
#include "acastillo/solve/solve.h"

#define hdiff_op(s) ((alpha.x[1]*(s[1] - s[]) - alpha.x[]*(s[] - s[-1]) + \
                      alpha.y[0,1]*(s[0,1] - s[]) - alpha.y[]*(s[] - s[0,-1]))/sq(Delta) + \
                     lambda[]*s[])

static mgstats implicit_hdiff_solve (scalar * list, double D, double dt)
{
  mgstats mg = (mgstats){0};
  scalar b = new scalar[nl], lambda = new scalar[nl];
  face vector alpha = new face vector[nl];
  foreach_face()
    foreach_block_inner()
      alpha.x[] = 2.*dt*D*hf.x[]*fm.x[]/(cm[-1] + cm[]);
  foreach()
    foreach_block_inner()
      lambda[] = - cm[]*max(h[], dry);
  restriction ((scalar *){alpha, lambda});

  for (scalar s in list) {
    foreach()
      foreach_block_inner()
        b[] = lambda[]*s[];
    mg = solve (s, hdiff_op(s), b[]);
  }
  delete ((scalar *){b, lambda, alpha});
  return mg;
}

static void run_case (bool is_periodic)
{
  L0 = 1. [0];
  DT = 1. [0];
  if (is_periodic) {
    periodic (right);
    periodic (top);
  }
  N = 32;
  nl = 4;
  TOLERANCE = 1e-12;
  init_grid (N);

  h = new scalar[nl];
  hf = new face vector[nl];
  vector vel = new vector[nl];

  foreach()
    foreach_block_inner() {
      h[] = 0.5 + 0.4*point.l;
      double m = point.l + 1.;
      vel.x[] = is_periodic ?  m*cos(m*2.*pi*x/L0)*cos(2.*pi*y/L0)
                            :  m*sin(m*pi*x/L0)*cos(m*pi*y/L0);
      vel.y[] = is_periodic ? -m*sin(m*2.*pi*x/L0)*sin(2.*pi*y/L0)
                            : -m*cos(m*pi*x/L0)*sin(m*pi*y/L0);
    }
  foreach_face()
    foreach_block_inner()
      hf.x[] = 0.5 + 0.4*point.l;

  double D = 0.01, dt_step = 5e-4;
  int nsteps = 10;
  mgstats mg = (mgstats){0};
  for (int step = 0; step < nsteps; step++)
    mg = implicit_hdiff_solve ((scalar *){vel}, D, dt_step);

  double dx = L0/N, max_err = 0.;
  foreach (reduction(max:max_err))
    foreach_block_inner() {
      double m = point.l + 1.;
      double kx = (is_periodic ? m*2.*pi : m*pi)/L0;
      double ky = (is_periodic ? 2.*pi   : m*pi)/L0;
      double kdx = 2.*sin(0.5*kx*dx)/dx, kdy = 2.*sin(0.5*ky*dx)/dx;
      double dec = pow(1. + D*dt_step*(sq(kdx) + sq(kdy)), -nsteps);
      double ex = is_periodic ?  m*dec*cos(kx*x)*cos(ky*y)
                              :  m*dec*sin(kx*x)*cos(ky*y);
      double ey = is_periodic ? -m*dec*sin(kx*x)*sin(ky*y)
                              : -m*dec*cos(kx*x)*sin(ky*y);
      max_err = max(max_err, max(fabs(vel.x[] - ex), fabs(vel.y[] - ey)));
    }

  fprintf (stderr, "%s (N=%d^2, nl=%d): max_err = %.3e (mg.i = %d)\n",
           is_periodic ? "periodic" : "4-wall  ", N, nl, max_err, mg.i);
  assert (max_err < 1e-11);

  delete ({h});
  delete ((scalar *){hf, vel});
}

int main()
{
  run_case (false);
  run_case (true);
  return 0;
}
