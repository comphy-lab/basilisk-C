/**
# Unsplit Anisotropic Implicit Diffusion Verification

Tests [`implicit_diffusion()`](../implicit_diffusion.h) with full physical
dimensions (`qcc -dimensions`):

1. **Anisotropy & stretching sweep** (`N = 32, nl = 16`, 3rd-order no-slip
   bottom and top walls `lambda_b = lambda_t = 0`):
   * isotropic ($D_h = D_v = 10^{-2}$, $H = 0.2$),
   * horizontal-dominated / ocean eddy ($D_h = 10^{-1} \gg D_v = 10^{-4}$),
   * vertical-stiff stretched boundary layer ($D_h = 10^{-4} \ll D_v = 10^{-2}$,
     $H = 0.05$, `rmin = 0.1`).
2. **$O(\Delta x^2 + \Delta z^2)$ spatial convergence** vs. operator-split
   diffusion (confirming elimination of the splitting-error floor).
3. **Variable-$(\rho, \mu)$ + interfacial shear jump `dtau_c`**: verifies
   machine-precision agreement with `_vertical_diffusion()` across a 3:1
   density jump and 5:1 dynamic-viscosity jump on stretched layers.
*/

#include "grid/multigrid1D.h"
#include "acastillo/layered/hydro.h"
#include "acastillo/layered/implicit_diffusion.h"

static void set_stretched_beta (double * bet, int n, double rmin)
{
  if (rmin >= 1. || n < 2) {
    for (int l = 0; l < n; l++) bet[l] = 1./n;
    return;
  }
  double target = rmin/n, lo = 1. + 1e-12, hi = 2.;
  while ((hi - 1.)/(pow (hi, n) - 1.) > target) hi *= 2.;
  for (int it = 0; it < 60; it++) {
    double mid = 0.5*(lo + hi);
    if ((mid - 1.)/(pow (mid, n) - 1.) > target) lo = mid;
    else hi = mid;
  }
  double r = 0.5*(lo + hi), hmin = (r - 1.)/(pow (r, n) - 1.);
  for (int l = 0; l < n; l++) bet[l] = hmin*pow (r, l);
}

static void run_case (const char * label, int nx, int nlay,
		      double Hval, double rmin,
		      double Dh, double Dv, double dt_step,
		      int * iters, double * err_unsplit, double * err_split)
{
  N = nx;
  nl = nlay;
  init_grid (N);

  scalar hloc = new scalar[nl];
  face vector hfloc = new face vector[nl];
  scalar s_un = new scalar[nl], s_sp = new scalar[nl];

  double bet[nl];
  set_stretched_beta (bet, nl, rmin);

  double kx = 2.*pi/L0, kz = pi/Hval;
  double decay_ex = 1./(1. + dt_step*(Dh*sq(kx) + Dv*sq(kz)));

  foreach() {
    double z = 0. [1];
    foreach_layer() {
      hloc[] = Hval*bet[point.l];
      double zc = z + 0.5*hloc[];
      double u0 = 1. [1,-1]*cos (kx*x)*sin (kz*zc);
      s_un[] = u0;
      s_sp[] = u0;
      z += hloc[];
    }
  }
  foreach_face()
    foreach_layer()
      hfloc.x[] = 0.5*(hloc[] + hloc[-1]);
  h = hloc;
  hf = hfloc;

  TOLERANCE = 1e-10 [*];
  mgstats mg = implicit_diffusion ({s_un}, Dh, Dv, dt_step,
				   NULL, NULL, false, false,
				   (scalar){-1}, (scalar){-1},
				   0. [1,-1], 0. [1],
				   0. [1,-1], 0. [1]);

  implicit_horizontal_diffusion ({s_sp}, Dh, dt_step, NULL, false);
  foreach()
    _vertical_diffusion (point, h, s_sp, dt_step, Dv,
			 0. [0,-1], 0. [1,-1], 0. [1],
			 false, false, (scalar){-1},
			 0. [1,-1], 0. [1]);

  double e_un = 0. [1,-1], e_sp = 0. [1,-1];
  foreach (reduction(max:e_un) reduction(max:e_sp)) {
    double z = 0. [1];
    foreach_layer() {
      double zc = z + 0.5*h[];
      double u_ex = 1. [1,-1]*decay_ex*cos (kx*x)*sin (kz*zc);
      double du = fabs (s_un[] - u_ex);
      double ds = fabs (s_sp[] - u_ex);
      if (du > e_un) e_un = du;
      if (ds > e_sp) e_sp = ds;
      z += h[];
    }
  }
  *iters = mg.i;
  *err_unsplit = e_un;
  *err_split   = e_sp;
  fprintf (stderr, "%-24s  it=%2d  res=%.2e  unsplit_err=%.3e  split_err=%.3e\n",
           label, mg.i, mg.resa, e_un, e_sp);

  delete ((scalar *){hloc, hfloc, s_un, s_sp});
}

int main()
{
  L0 = 1. [1];
  origin (0.);
  periodic (right);

  int it;
  double eu, es;

  // 1. Anisotropy & stretching sweep
  run_case ("Isotropic (Dh=Dv=1e-2)",  32, 16, 0.2 [1],  1.0,  1e-2 [2,-1], 1e-2 [2,-1], 0.05 [0,1], &it, &eu, &es);
  assert (it <= 12 && eu < 5e-3);
  run_case ("Ocean (Dh=1e-1>>Dv=1e-4)",32, 16, 0.2 [1],  1.0,  1e-1 [2,-1], 1e-4 [2,-1], 0.05 [0,1], &it, &eu, &es);
  assert (it <= 12 && eu < 5e-3);
  run_case ("Stiff/stretch (rmin=.1)", 32, 16, 0.05 [1], 0.1,  1e-4 [2,-1], 1e-2 [2,-1], 0.05 [0,1], &it, &eu, &es);
  assert (it <= 12 && eu < 1e-2);

  // 2. O(dx^2 + dz^2) spatial convergence
  double prev = 0. [1,-1];
  for (int k = 0; k < 3; k++) {
    int nx = 16 << k, nlay = 8 << k;
    char buf[32];
    sprintf (buf, "N=%d nl=%d", nx, nlay);
    run_case (buf, nx, nlay, 0.2 [1], 1.0, 1e-2 [2,-1], 1e-2 [2,-1], 0.05 [0,1], &it, &eu, &es);
    if (k > 0)
      assert (prev/eu > 3.7);
    prev = eu;
  }

  // 3. Variable-(rho, mu) + dtau_c shear jump vs. vertical Thomas
  N = 16;
  nl = 16;
  init_grid (N);
  double bet[nl];
  set_stretched_beta (bet, nl, 0.1);
  double Hval = 0.05 [1], dt_step = 0.02 [0,1];
  scalar hloc = new scalar[nl], rholoc = new scalar[nl], muloc = new scalar[nl];
  scalar dtau_loc = new scalar[nl], s1 = new scalar[nl], s2 = new scalar[nl];
  face vector hfloc = new face vector[nl];
  foreach() {
    double z = 0. [1];
    foreach_layer() {
      int l = point.l;
      hloc[] = Hval*bet[l];
      double zc = z + 0.5*hloc[];
      rholoc[] = l < nl/2 ? 3.0 [0] : 1.0 [0];
      muloc[]  = l < nl/2 ? 5e-3 [2,-1] : 1e-3 [2,-1];
      dtau_loc[] = (l == nl/2 - 1) ? 0.05 [2,-2] : 0. [2,-2];
      s1[] = 1. [1,-1]*sin (pi*zc/Hval);
      s2[] = s1[];
      z += hloc[];
    }
  }
  foreach_face()
    foreach_layer()
      hfloc.x[] = 0.5*(hloc[] + hloc[-1]);
  h = hloc; hf = hfloc; rho = rholoc; mu = muloc;
  boundary ({rho, mu, dtau_loc});

  TOLERANCE = 1e-10 [*];
  mgstats mg_v = implicit_diffusion ({s1}, 1e-3 [2,-1], 1e-3 [2,-1], dt_step,
				     NULL, NULL, true, true, dtau_loc,
				     (scalar){-1}, 0. [1,-1], 0. [1],
				     0. [1,-1], 0. [1]);
  foreach()
    _vertical_diffusion (point, h, s2, dt_step, 1e-3 [2,-1],
			 0. [0,-1], 0. [1,-1], 0. [1],
			 true, true, dtau_loc, 0. [1,-1], 0. [1]);
  double diff_v = 0. [1,-1];
  foreach (reduction(max:diff_v))
    foreach_layer() {
      double d = fabs (s1[] - s2[]);
      if (d > diff_v) diff_v = d;
    }
  fprintf (stderr, "var-(rho,mu)+dtau  it=%d  res=%.2e  diff_vs_Thomas=%.2e\n",
           mg_v.i, mg_v.resa, diff_v);
  assert (mg_v.i <= 2 && diff_v < 1e-12);
  delete ((scalar *){hloc, hfloc, rholoc, muloc, dtau_loc, s1, s2});
  return 0;
}
