/**
# Standalone convergence test for `coupled-helmholtz.h`

We test [`coupled-helmholtz.h`](../coupled-helmholtz.h) in isolation (without
the multilayer time-stepper) on a periodic 1D domain $x \in [0, 1]$ with
$M = 3$ strongly coupled interfaces in the stiff thin-film, high-capillarity
regime:
$$
z_m - C\,\partial_x \!\left( \sum_{j=0}^{2} A_{\min(m,j)}\,
\partial_x \big( g_j\,z_j - \sigma_j\,\partial_{xx} z_j \big) \right)
= \mathrm{rhs}_m, \qquad m = 0, 1, 2.
$$
Using the exact manufactured solution $z_m^{\text{ex}}(x) = a_m \cos(k x)$
with $k = 2\pi$, $\mathbf{a} = (1,\, -0.7,\, 0.4)$, cumulative mobilities
$A = (0.08,\, 0.10,\, 0.35)$ (a thin middle film $A_1 - A_0 = 0.02 \ll A_0$),
buoyancy stiffnesses $g = (1,\, 1,\, 1)$, surface tensions
$\sigma = (0.02,\, 0.015,\, 0.01)$, and coupling parameter
$C = 5 \times 10^{-4}$ (corresponding to $\Delta t \approx 10\,\Delta t_{\text{cap}}$
at $N = 64$), the analytical right-hand side is
$$
\mathrm{rhs}_m(x) = \left[ a_m + C\,k^2 \sum_{j=0}^{2} A_{\min(m,j)}\,
(g_j + \sigma_j k^2)\,a_j \right] \cos(k x).
$$

We verify second-order spatial convergence $O(\Delta^2)$ across
$N = 16, 32, 64, 128$ and grid-independent multigrid convergence (`mg.i`
bounded as $N$ increases) for both the free-surface (`d.rigid = false`) and
rigid-lid (`d.rigid = true`, $\beta_2 = 0$, $\sigma_2 = 0$) configurations.

~~~pythonplot Spatial convergence ($L_\infty$ error) and multigrid V-cycle count for free-surface (solid) and rigid-lid (dashed) solves.
import numpy as np
import matplotlib.pyplot as plt

data = np.loadtxt('log')
N = data[:, 0]
e0, e1, e2, iters = data[:, 1], data[:, 2], data[:, 3], data[:, 4]
r0, r1, r2, iters_r = data[:, 5], data[:, 6], data[:, 7], data[:, 8]

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.0, 3.0))
ax1.loglog(N, e0, 'o-', color='#08519c', label=r'$q_0$ (free)')
ax1.loglog(N, e1, 's-', color='#238b45', label=r'$q_1$ (free)')
ax1.loglog(N, e2, '^-', color='#cb181d', label=r'$q_2$ (free)')
ax1.loglog(N, r0, 'o--', color='#08519c', alpha=0.6, label=r'$q_0$ (rigid)')
ax1.loglog(N, r2, '^--', color='#cb181d', alpha=0.6, label=r'$q_2$ (rigid)')
ax1.loglog(N, e0[0]*(N[0]/N)**2, ':', color='k', lw=0.9, label=r'$O(\Delta^2)$')
ax1.set_xlabel('$N$')
ax1.set_ylabel(r'$\|q_m - q_m^{\mathrm{ex}}\|_\infty$')
ax1.legend(loc='lower left', fontsize=7.5, ncol=2)

ax2.plot(N, iters, 'o-', color='#08519c', lw=1.6, label='free surface')
ax2.plot(N, iters_r, 's--', color='#cb181d', lw=1.6, label='rigid lid')
ax2.set_xscale('log', base=2)
ax2.set_xlabel('$N$')
ax2.set_ylabel('Multigrid V-cycles')
ax2.set_ylim([0, max(max(iters), max(iters_r)) + 5])
ax2.legend(fontsize=8)
plt.tight_layout()
plt.savefig('coupled_helmholtz_convergence.svg')
~~~
*/

#define LAYERS 1
#include "grid/multigrid1D.h"
#include "acastillo/solve/coupled-helmholtz.h"

int main()
{
  L0 = 1. [1];
  periodic (right);

  int M = 3;
  double k = 2.*pi [-1];
  double Cval = 5e-4 [0,2];
  double Aval[3] = {0.08 [1], 0.10 [1], 0.35 [1]};
  double gval[3] = {1. [1,-2], 1. [1,-2], 1. [1,-2]};
  double sval[3] = {0.02 [3,-2], 0.015 [3,-2], 0.01 [3,-2]};
  double amp[3]  = {1.0 [1], -0.7 [1], 0.4 [1]};

  double prev_err = 0. [1], prev_err_r = 0. [1];
  for (int N_cur = 16; N_cur <= 128; N_cur *= 2) {
    init_grid (N_cur);

    double err[3] = {0., 0., 0.}, err_r[3] = {0., 0., 0.};
    int mg_i = 0, mg_r = 0;

    for (int mode = 0; mode < 2; mode++) {
      bool is_rigid = (mode == 1);
      double sm[3] = {sval[0], sval[1], is_rigid ? 0. [3,-2] : sval[2]};

      scalar q = new scalar[M], rhs = new scalar[M], beta = new scalar[M];
      face vector mob = new face vector[M], flux = new face vector[M];

      CoupledHelmholtzData d;
      d.M = M;
      d.rigid = is_rigid;
      d.C = Cval;
      d.beta = beta;
      d.mob = mob;
      d.flux = flux;
      for (int m = 0; m < COUPLED_MAX; m++)
        d.alpha[m] = 0.;
      for (int m = 0; m < M; m++)
        d.alpha[m] = gval[m];

      double rhs_amp[3];
      for (int m = 0; m < M; m++) {
        double s = (is_rigid && m == M - 1) ? 0. [1] : amp[m];
        for (int j = 0; j < M; j++)
          s += Cval*sq(k)*Aval[min (m, j)]*(gval[j] + sm[j]*sq(k))*amp[j];
        rhs_amp[m] = s;
      }

      foreach() {
        double cx = cos (k*x);
        for (int m = 0; m < M; m++) {
          point.l = m;
          q[]    = 0. [1];
          rhs[]  = rhs_amp[m]*cx;
          beta[] = sm[m];
        }
      }
      foreach_face() {
        for (int m = 0; m < M; m++) {
          point.l = m;
          mob.x[] = Aval[m];
        }
      }
      boundary ({q, beta});

      mgstats mg = solve_coupled_helmholtz (q, rhs, &d, 4, 1, 1e-12 [1]);

      double mean_top = 0. [1];
      if (is_rigid) {
        double sum = 0., vol = 0.;
        foreach (reduction(+:sum) reduction(+:vol)) {
          point.l = M - 1;
          sum += q[]*dv(), vol += dv();
        }
        mean_top = sum/vol;
      }

      double ecur[3] = {0., 0., 0.};
      foreach (reduction(max:ecur[:3])) {
        double cx = cos (k*x);
        for (int m = 0; m < M; m++) {
          point.l = m;
          double shift = (is_rigid && m == M - 1) ? mean_top : 0. [1];
          double e = fabs ((q[] - shift) - amp[m]*cx);
          if (e > ecur[m]) ecur[m] = e;
        }
      }

      assert (mg.i <= 30);
      if (!is_rigid) {
        for (int m = 0; m < 3; m++) err[m] = ecur[m];
        mg_i = mg.i;
      }
      else {
        for (int m = 0; m < 3; m++) err_r[m] = ecur[m];
        mg_r = mg.i;
      }

      delete ((scalar *){q, rhs, beta, mob, flux});
    }

    fprintf (stderr, "%d %.6e %.6e %.6e %d %.6e %.6e %.6e %d\n",
             N_cur, err[0], err[1], err[2], mg_i,
             err_r[0], err_r[1], err_r[2], mg_r);

    if (prev_err > 0.) {
      assert (log (prev_err/err[0])/log (2.) > 1.9);
      assert (log (prev_err_r/err_r[0])/log (2.) > 1.9);
    }
    prev_err = err[0];
    prev_err_r = err_r[0];
  }
}

/**
## See also

* [`coupled-helmholtz.h`](../coupled-helmholtz.h) — coupled $M \times M$
  Helmholtz--capillary multigrid solver.
* [`multi-phase-implicit.h`](../../layered/multi-phase-implicit.h) — multilayer
  time-implicit multi-phase extension.
* [`tests/three_fluid_implicit.c`](../../layered/tests/three_fluid_implicit.c) — full three-fluid
  thin-film standing-wave test. */
