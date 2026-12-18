/**
# Three-fluid thin-film capillary--gravity standing wave (`multi-phase-implicit.h`)

We simulate a small-amplitude inviscid standing capillary--gravity wave in a
three-fluid stack with a thin intermediate film,
$$
H = (0.25,\, 0.05,\, 0.25)\,\lambda, \qquad
\rho = (3,\, 2,\, 1), \qquad
\sigma = (0.02,\, 0.015,\, 0.01),
$$
with $g = 1$ and $k = 2\pi/\lambda = 2\pi$ ($\lambda = L_0 = 1$). Because the
middle film is thin ($k H_1 = 0.1\pi \ll 1$), the two internal interfaces are
strongly coupled; we excite the exact sinuous Mode $r = 1$ of the 3-layer
non-hydrostatic linear dispersion relation ($\omega_{\text{ex}} = 2.049259$,
eigenmode amplitudes $\mathbf{a} = (+0.873731, +1.000000, -0.436051)$).

Using [`multi-phase-implicit.h`](../multi-phase-implicit.h) (coupled
$M \times M$ block-LU multigrid), we run at $\Delta t = 10\,\Delta t_{\text{cap}}$
(well above the explicit capillary stability limit) and verify that the
numerical oscillation frequency matches exact 3-fluid linear theory to within
$1\%$ while `mg_coupled` converges in $\le 15$ V-cycles.

~~~pythonplot Interface displacements vs. exact 3-fluid linear theory ($\Delta t = 10\,\Delta t_{\text{cap}}$).
import numpy as np
import matplotlib.pyplot as plt

data = np.loadtxt('log')
t, z0, z1, z2 = data[:,0], data[:,1], data[:,2], data[:,3]
omega = 2.0492589992
T = 2.*np.pi/omega
amp = 1e-4
a0, a1, a2 = 0.87373080, 1.0, -0.43605121

fig, ax = plt.subplots(figsize=(6.0, 3.4))
ax.plot(t/T, z0/amp, color='#08519c', lw=1.6, label=r'$\zeta_0$ (lower)')
ax.plot(t/T, z1/amp, color='#238b45', lw=1.6, label=r'$\zeta_1$ (upper film)')
ax.plot(t/T, z2/amp, color='#cb181d', lw=1.6, label=r'$\zeta_2$ (free surface)')
ax.plot(t/T, a0*np.cos(omega*t), '--', color='k', lw=0.9, label='Linear theory')
ax.plot(t/T, a1*np.cos(omega*t), '--', color='k', lw=0.9)
ax.plot(t/T, a2*np.cos(omega*t), '--', color='k', lw=0.9)
ax.set_xlabel('$t / T$')
ax.set_ylabel(r'Normalised displacement $\zeta_m / a$')
ax.set_xlim([0, 3])
ax.legend(loc='upper right', ncol=2, fontsize=8.5)
plt.tight_layout()
plt.savefig('three_fluid_modes.svg')
~~~

~~~pythonplot Three-fluid cross-section (amplified $250\times$ for visibility) at $t = 3T$.
import numpy as np
import matplotlib.pyplot as plt

data = np.loadtxt('out', comments='#')
x, z0, z1, z2 = data[:,0], data[:,1], data[:,2], data[:,3]
H0, H1, H2 = 0.25, 0.05, 0.25
scale = 250.
y0 = H0 + scale*(z0 - H0)
y1 = H0 + H1 + scale*(z1 - (H0 + H1))
y2 = H0 + H1 + H2 + scale*(z2 - (H0 + H1 + H2))

fig, ax = plt.subplots(figsize=(6.0, 3.2))
ax.fill_between(x, 0., y0, color='#c6dbef', label=r'Phase 0 ($\rho=3$)')
ax.fill_between(x, y0, y1, color='#bae4b3', label=r'Phase 1 ($\rho=2$, thin film)')
ax.fill_between(x, y1, y2, color='#fee6ce', label=r'Phase 2 ($\rho=1$)')
ax.plot(x, y0, color='#08519c', lw=1.4)
ax.plot(x, y1, color='#238b45', lw=1.4)
ax.plot(x, y2, color='#cb181d', lw=1.4)
ax.set_xlabel(r'$x / \lambda$')
ax.set_ylabel(r'$z / \lambda$')
ax.set_xlim([0, 1])
ax.set_ylim([0, 0.65])
ax.legend(loc='lower right', fontsize=8.5)
plt.tight_layout()
plt.savefig('three_fluid_profile.svg')
~~~
*/

#include "grid/multigrid1D.h"
#include "acastillo/layered/hydro-tension.h"
#include "acastillo/layered/nh.h"
#include "acastillo/layered/remap.h"
#include "acastillo/layered/multi-phase-implicit.h"

double H_ph[3] = {0.25 [1], 0.05 [1], 0.25 [1]};
double eig_a[3] = {0.87373080 [0], 1.0 [0], -0.43605121 [0]};
double omega_ex = 2.0492589992 [0,-1];
double T_ex = 3.0660767183 [0,1];
double amp = 1e-4 [1];
double k_w = 2.*pi [-1];
double sig_top = 0.01 [3,-2];
scalar sig_field[];

int max_mgc = 0;
double prev2_t = 0. [0,1], prev1_t = 0. [0,1];
double prev2_v = 0. [1],   prev1_v = 0. [1];
int n_ext = 0;
double t_ext[16];

int main()
{
  L0 = 1. [1];
  N = 64;
  nl = 15;
  G = 1. [1,-2];
  periodic (right);

  n_phases = 3;
  multi_rho[0] = 3. [0]; multi_rho[1] = 2. [0]; multi_rho[2] = 1. [0];
  multi_sig[0] = 0.02 [3,-2];   multi_sig[1] = 0.015 [3,-2];
  multi_nl[0]  = 5;      multi_nl[1]  = 5;      multi_nl[2]  = 5;

  sigma = sig_field;
  double dt_cap = multi_dt_cap_grid (sig_top);
  DT = 10.*dt_cap;
  TOLERANCE = 1e-10 [*];
  run();
}

event init (i = 0)
{
  foreach() {
    sigma[] = sig_top;
    zb[] = 0.;
    double c = cos (k_w*x);
    double z0 = H_ph[0] + amp*eig_a[0]*c;
    double z1 = H_ph[0] + H_ph[1] + amp*eig_a[1]*c;
    double z2 = H_ph[0] + H_ph[1] + H_ph[2] + amp*eig_a[2]*c;
    double dh[3] = {z0, z1 - z0, z2 - z1};
    for (int p = 0; p < 3; p++)
      foreach_layer_range (multi_l0[p], multi_l1[p]) {
        h[] = dh[p]/multi_nl[p];
        u.x[] = 0.;
        w[] = 0.;
      }
  }
}

event logfile (i++; t <= 3.*T_ex)
{
  double c0 = 0., c1 = 0., c2 = 0.;
  foreach (reduction(+:c0) reduction(+:c1) reduction(+:c2)) {
    double zacc = zb[], zint[3];
    for (int p = 0; p < 3; p++) {
      foreach_layer_range (multi_l0[p], multi_l1[p])
        zacc += h[];
      zint[p] = zacc;
    }
    double cw = cos (k_w*x)*Delta*2./L0;
    c0 += (zint[0] - H_ph[0])*cw;
    c1 += (zint[1] - (H_ph[0] + H_ph[1]))*cw;
    c2 += (zint[2] - (H_ph[0] + H_ph[1] + H_ph[2]))*cw;
  }
  if (i > 0 && mg_coupled.i > max_mgc)
    max_mgc = mg_coupled.i;
  fprintf (stderr, "%g %.8e %.8e %.8e %d\n", t, c0, c1, c2, mg_coupled.i);

  if (i >= 2 && n_ext < 16) {
    if ((prev1_v > prev2_v && prev1_v >= c1) ||
        (prev1_v < prev2_v && prev1_v <= c1)) {
      double denom = prev2_v - 2.*prev1_v + c1;
      double delta = denom != 0. ? 0.5*(prev2_v - c1)/denom : 0.;
      t_ext[n_ext++] = prev1_t + delta*(t - prev1_t);
    }
  }
  prev2_t = prev1_t; prev2_v = prev1_v;
  prev1_t = t;       prev1_v = c1;
}

event check (t = end)
{
  foreach (serial) {
    double zacc = zb[], zint[3];
    for (int p = 0; p < 3; p++) {
      foreach_layer_range (multi_l0[p], multi_l1[p])
        zacc += h[];
      zint[p] = zacc;
    }
    printf ("%g %.8e %.8e %.8e\n", x, zint[0], zint[1], zint[2]);
  }
  if (n_ext >= 4) {
    double T_half = (t_ext[3] - t_ext[1])/2.;
    double omega_num = pi/T_half;
    double rel_err = fabs (omega_num - omega_ex)/omega_ex;
    assert (rel_err < 0.01);
  }
  assert (max_mgc <= 15);
}

/**
## References

~~~bib
@article{popinet2020,
  title = {A vertically-Lagrangian, non-hydrostatic, multilayer model
           for multiscale free-surface flows},
  author = {Popinet, St\'ephane},
  journal = {Journal of Computational Physics},
  volume = {418},
  pages = {109609},
  year = {2020},
  doi = {10.1016/j.jcp.2020.109609}
}

@article{popinet2018,
  title = {Numerical models of surface tension},
  author = {Popinet, St\'ephane},
  journal = {Annual Review of Fluid Mechanics},
  volume = {50},
  pages = {49--75},
  year = {2018},
  doi = {10.1146/annurev-fluid-122316-045034}
}
~~~

## See also

* [`multi-phase-implicit.h`](../multi-phase-implicit.h) — coupled
  $M \times M$ time-implicit multi-phase solver.
* [`multi-phase.h`](../multi-phase.h) — explicit multi-phase counterpart.
* [`tests/kt94_faraday.c`](kt94_faraday.c) — two-fluid viscous Faraday
  instability using `two-phase-implicit.h`.
*/
