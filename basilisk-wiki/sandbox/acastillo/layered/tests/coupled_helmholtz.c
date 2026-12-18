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
bounded as $N$ increases).

~~~pythonplot Spatial convergence ($L_\infty$ error) and multigrid V-cycle count.
import numpy as np
import matplotlib.pyplot as plt

data = np.loadtxt('log')
N = data[:, 0]
e0, e1, e2 = data[:, 1], data[:, 2], data[:, 3]
iters = data[:, 4]

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.0, 3.0))
ax1.loglog(N, e0, 'o-', color='#08519c', label=r'$z_0$ (lower)')
ax1.loglog(N, e1, 's-', color='#238b45', label=r'$z_1$ (thin film)')
ax1.loglog(N, e2, '^-', color='#cb181d', label=r'$z_2$ (top)')
ax1.loglog(N, e0[0]*(N[0]/N)**2, '--', color='k', lw=0.9, label=r'$O(\Delta^2)$')
ax1.set_xlabel('$N$')
ax1.set_ylabel(r'$\|z_m - z_m^{\mathrm{ex}}\|_\infty$')
ax1.legend(loc='lower left', fontsize=8.5)

ax2.plot(N, iters, 'o-', color='#08519c', lw=1.6)
ax2.set_xscale('log', base=2)
ax2.set_xlabel('$N$')
ax2.set_ylabel('Multigrid V-cycles')
ax2.set_ylim([0, max(iters) + 5])
plt.tight_layout()
plt.savefig('coupled_helmholtz_convergence.svg')
~~~
*/

#include "grid/multigrid1D.h"
#include "acastillo/layered/coupled-helmholtz.h"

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

  double prev_err = 0. [1];
  for (int N_cur = 16; N_cur <= 128; N_cur *= 2) {
    init_grid (N_cur);

    MultiCoupledData d;
    d.M = M;
    d.C = Cval;
    d.signl = NULL;

    scalar * zl = NULL, * rhsl = NULL, * tmp = NULL;
    for (int m = 0; m < M; m++) {
      d.g[m] = gval[m];
      scalar z = new scalar, rhs = new scalar, sn = new scalar;
      zl = list_append (zl, z);
      rhsl = list_append (rhsl, rhs);
      d.signl = list_append (d.signl, sn);
      for (scalar s in (scalar *){z, rhs, sn})
        tmp = list_append (tmp, s);

      face vector Am = new face vector, Fm = new face vector;
      d.A_cum[m] = Am;
      d.Fl[m] = Fm;
      foreach_dimension()
        for (scalar s in (scalar *){Am.x, Fm.x})
          tmp = list_append (tmp, s);
    }

    double rhs_amp[3];
    for (int m = 0; m < M; m++) {
      double s = amp[m];
      for (int j = 0; j < M; j++)
        s += Cval*sq(k)*Aval[min (m, j)]*(gval[j] + sval[j]*sq(k))*amp[j];
      rhs_amp[m] = s;
    }

    foreach() {
      double cx = cos (k*x);
      for (int m = 0; m < M; m++) {
        scalar zm = zl[m], rm = rhsl[m], snm = d.signl[m];
        zm[]  = 0. [1];
        rm[]  = rhs_amp[m]*cx;
        snm[] = sval[m];
      }
    }
    foreach_face() {
      for (int m = 0; m < M; m++) {
        face vector Am = d.A_cum[m];
        Am.x[] = Aval[m];
      }
    }
    boundary (zl);
    boundary (d.signl);

    mgstats mg = solve_coupled_interfaces (zl, rhsl, &d, 4, 1, 1e-12 [1]);

    double err[3] = {0., 0., 0.};
    foreach (reduction(max:err[:3])) {
      double cx = cos (k*x);
      for (int m = 0; m < M; m++) {
        scalar zm = zl[m];
        double e = fabs (zm[] - amp[m]*cx);
        if (e > err[m]) err[m] = e;
      }
    }

    fprintf (stderr, "%d %.6e %.6e %.6e %d\n",
             N_cur, err[0], err[1], err[2], mg.i);

    assert (mg.i <= 30);
    if (prev_err > 0.) {
      double rate = log (prev_err/err[0])/log (2.);
      assert (rate > 1.9);
    }
    prev_err = err[0];

    delete (tmp), free (tmp);
    free (zl), free (rhsl), free (d.signl);
  }
}

/**
## See also

* [`coupled-helmholtz.h`](../coupled-helmholtz.h) — coupled $M \times M$
  Helmholtz--capillary multigrid solver.
* [`multi-phase-implicit.h`](../multi-phase-implicit.h) — multilayer
  time-implicit multi-phase extension.
* [`tests/three_fluid_implicit.c`](three_fluid_implicit.c) — full three-fluid
  thin-film standing-wave test. */
