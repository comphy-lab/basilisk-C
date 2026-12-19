/**
# Standalone convergence test for the non-hydrostatic solver (`nh.h`)

We test `residual_nh` and `relax_nh` in [`nh.h`](../nh.h) in isolation
(without the time-stepper) on a periodic 1D domain $x \in [0, 1]$ with
$N_l = 16$ layers, a non-Boussinesq two-phase density jump
($\rho_1 / \rho_2 = 3$), geometric interface clustering (`rmin = 0.15`),
and a finite-slope internal interface $z_{\text{int}}(x) = H_1 + \epsilon \cos(2\pi x)$.

Using a known discrete solution $(\phi^{\text{ex}}, \eta^{\text{ex}})$ to
construct exact right-hand sides $(\mathrm{rhs}, \mathrm{rhs}_\eta) =
\mathcal{L}(\phi^{\text{ex}}, \eta^{\text{ex}})$, we verify multigrid
convergence (`mg.i` and $L_\infty$ error) across $N = 16, 32, 64, 128$ for
both free-surface (`rigid = false`) and rigid-lid (`rigid = true`) modes.
*/

#include "grid/multigrid1D.h"
#include "acastillo/layered/hydro.h"
#include "acastillo/layered/nh.h"
#include "acastillo/layered/remap.h"
#include "acastillo/layered/two-phase.h"

int main()
{
  L0 = 1. [1];
  origin (0.);
  periodic (right);
  nl = 16;
  nl1 = 8;
  G = 1. [1,-2];
  rho1 = 3. [0];
  rho2 = 1. [0];
  theta_H = 0.51;
  dt = 0.05 [0,1];

  double k = 2.*pi [-1];
  double H1_0 = 0.5 [1], H2_0 = 0.5 [1];
  double eps = 0.08 [1];

  beta = malloc (nl*sizeof(double));
  rho0 = rho2;
  geometric_beta_interface (0.15, 0.15);

  for (int N_cur = 16; N_cur <= 128; N_cur *= 2) {
    init_grid (N_cur);

    h = new scalar[nl];
    w = new scalar[nl];
    phi = new scalar[nl];
    hf = new face vector[nl];
    eta = new scalar;
    init_local_rho (advect_rho = false);
    foreach()
      foreach_layer()
        rho[] = (point.l < nl1) ? rho1 : rho2;

    scalar phi_ex = new scalar[nl], rhs = new scalar[nl], zero = new scalar[nl];
    scalar eta_ex[], rhs_eta_s[], zero_eta[], eta_sol[];
    face vector alpha_s[];

    foreach() {
      zb[] = 0. [1];
      double H1 = H1_0 + eps*cos (k*x);
      double H2 = H2_0 - eps*cos (k*x);
      double cx = cos (k*x);
      foreach_layer() {
        h[] = (point.l < nl1 ? H1 : H2)*beta[point.l];
        phi_ex[] = (1. - (double)point.l/nl)*cx * 1. [2,-2];
        zero[] = 0. [2,-2];
      }
      eta_ex[] = 0.3 [1]*cx;
      zero_eta[] = 0. [1];
    }
    foreach_face() {
      double C = - sq(theta_H*dt);
      double ax = 0.;
      foreach_layer() {
        hf.x[] = 0.5*(h[-1] + h[]);
        ax += hf.x[]*baro_ratio_f (h, rho, 0);
      }
      alpha_s.x[] = C*ax;
    }
    restriction ({h, hf, rho, alpha_s});

    int mg_free = 0, mg_rigid = 0;
    double ep_free = 0., ee_free = 0., ep_rigid = 0., ee_rigid = 0.;

    for (int mode = 0; mode < 2; mode++) {
      rigid = (mode == 1);

      // Compute exact discrete RHS = -residual(phi_ex, eta_ex; rhs=0)
      residual_nh ({phi_ex, eta_ex}, {zero, zero_eta}, {rhs, rhs_eta_s}, &alpha_s);
      foreach() {
        foreach_layer() {
          rhs[] = -rhs[];
          phi[] = 0. [2,-2];
        }
        rhs_eta_s[] = -rhs_eta_s[];
        eta_sol[] = 0. [1];
      }

      mgstats mg = mg_solve ({phi, eta_sol}, {rhs, rhs_eta_s},
                             residual_nh, relax_nh, &alpha_s,
                             nrelax = 4, minlevel = 1, tolerance = 1e-9 [*]);

      double mean_e = 0. [1];
      if (rigid) {
        double s = 0., v = 0.;
        foreach (reduction(+:s) reduction(+:v))
          s += eta_sol[]*dv(), v += dv();
        mean_e = s/v;
      }

      double e_phi = 0., e_eta = 0.;
      foreach (reduction(max:e_phi) reduction(max:e_eta)) {
        foreach_layer() {
          double ep = fabs (phi[] - phi_ex[]);
          if (ep > e_phi) e_phi = ep;
        }
        double ee = fabs ((eta_sol[] - mean_e) - eta_ex[]);
        if (ee > e_eta) e_eta = ee;
      }

      if (!rigid) {
        mg_free = mg.i;
        ep_free = e_phi;
        ee_free = e_eta;
      }
      else {
        mg_rigid = mg.i;
        ep_rigid = e_phi;
        ee_rigid = e_eta;
      }
    }

    fprintf (stderr, "%d %d %.3e %.3e %d %.3e %.3e\n",
             N_cur, mg_free, ep_free, ee_free, mg_rigid, ep_rigid, ee_rigid);
    double tol_p = 1e-6 [2,-2], tol_e = 1e-6 [1];
    assert (ep_free < tol_p && ee_free < tol_e);
    assert (ep_rigid < tol_p && ee_rigid < tol_e);

    delete ({phi_ex, rhs, zero, h, w, phi, hf, eta, rho});
    rho = (scalar){-1};
  }

  free (beta);
}
