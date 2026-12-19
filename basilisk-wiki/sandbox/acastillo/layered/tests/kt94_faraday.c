/**
# Two-fluid Faraday instability: Kumar & Tuckerman (1994, Fig. 1b)

Using the two-fluid multilayer model with time-implicit internal surface
tension (`two-phase-implicit.h`) and a no-slip rigid upper lid
(`rigid = true`, `lambda_t = 0`), we reproduce the viscous two-fluid
Faraday instability benchmark of Kumar & Tuckerman (1994, Fig. 1b): a
deep interface between liquid and vapor CO$_2$ near its critical point
($\rho_1 = 519.933~\text{kg/m}^3$, $\rho_2 = 415.667~\text{kg/m}^3$,
$\mu_1 = 3.908 \times 10^{-5}~\text{Pa}\cdot\text{s}$,
$\mu_2 = 3.124 \times 10^{-5}~\text{Pa}\cdot\text{s}$,
$\nu_1 = \nu_2 = 7.516 \times 10^{-8}~\text{m}^2/\text{s}$,
$\sigma_{12} = 2.181 \times 10^{-3}~\text{N/m}$), subjected to vertical
harmonic acceleration at $f = 100~\text{Hz}$,
$$
g_{\text{eff}}(t) = g\,(1 - \Gamma \cos\Omega t),
$$
at the first subharmonic resonant wavenumber $k = 3440.5~\text{m}^{-1}$
($\lambda = 1.826~\text{mm}$) with forcing amplitude $\Gamma = 8$.

Variables are nondimensionalized by $\lambda$, the forcing period
$T = 1/f$ ($\Omega = 2\pi/T$), and the upper-fluid density $\rho_2$,
with deep layers $H_1 = H_2 = \lambda$ ($k H_i = 2\pi \gg 1$). Linear
Floquet analysis of the full hydrodynamic system (Kumar & Tuckerman,
1994) predicts subharmonic exponential growth with rate
$\sigma_{\text{KT}} T = 0.16735$.

We get the following figures, showing subharmonic exponential growth in
agreement with Kumar & Tuckerman (1994) Floquet theory and the two-layer
cross-section at $t = 40T$.

~~~pythonplot Internal interface displacement $|z_{\text{int}} - H_1|/\lambda$ at $x = 0$ vs. KT94 Floquet theory.
import numpy as np
import matplotlib.pyplot as plt

data = np.loadtxt('log')
t, dzint = data[:,0], data[:,1]

fig, ax = plt.subplots(figsize=(5.5, 3.5))
ax.semilogy(t, np.abs(dzint), color='#08519c',
            label='$|z_{\\mathrm{int}} - H_1| / \\lambda$')
ax.semilogy(t[::16], np.abs(dzint[::16]), 'o', ms=4, color='#08519c')
ax.semilogy(t, 5.5e-5*np.exp(0.167347*t), '--', color='k',
            label='KT94 Floquet (0.1673)')
ax.set_xlabel('$t / T$')
ax.set_ylabel('Displacement / $\\lambda$')
ax.set_xlim([0, 40])
ax.legend(loc='lower right')
plt.tight_layout()
plt.savefig('kt94_faraday_growth.svg')
~~~

~~~pythonplot Two-layer cross-section at $t = 40T$ (true physical height in mm).
import numpy as np
import matplotlib.pyplot as plt

data = np.loadtxt('out', comments='#')
x, zint, eta = data[:,0], data[:,1], data[:,2]

fig, ax = plt.subplots(figsize=(5.5, 3.5))
ax.fill_between(x, 0., zint, color='#c6dbef', label='Fluid 1 (liquid)')
ax.fill_between(x, zint, eta, color='#fee6ce', label='Fluid 2 (vapor)')
ax.plot(x, zint, color='#08519c', lw=1.5)
ax.plot(x, eta, color='#666666', lw=1.5)
ax.axhline(1.826, ls=':', color='#666666', lw=1.)
ax.set_xlabel('$x / \\lambda$')
ax.set_ylabel('$z$ (mm)')
ax.set_xlim([0, 2])
ax.set_ylim([0, 3.9])
ax.legend(loc='upper right')
plt.tight_layout()
plt.savefig('kt94_faraday_profile.svg')
~~~
*/

#include "grid/multigrid1D.h"
#include "acastillo/layered/hydro.h"
#include "acastillo/layered/nh.h"
#include "acastillo/layered/remap.h"
#include "acastillo/layered/two-phase-implicit.h"
#include "acastillo/layered/viscous_surface.h"

/**
Physical and forcing parameters nondimensionalized by $\lambda$, $T$,
and $\rho_2$. */

double H1_0 = 1. [1], H2_0 = 1. [1], lam_mm = 0.;
double g0 = 0. [1,-2], Gamma = 8. [0];
double Omega = 2.*pi [0,-1];
double a0 = 1e-4 [1];
double sigT_ex = 0.167347 [0];

int main()
{
  double freq_hz = 100.0 [0], k_m = 3440.5 [0], r_ref = 415.667 [0];
  double lam = 2.*pi/k_m;
  lam_mm = lam*1e3;

  L0 = 2. [1];
  origin (0.);
  periodic (right);
  N = 64;
  nl = 32;
  nl1 = 16;
  TOLERANCE = 1e-10 [*];
  DT = 1. [0,1]/128.;

  g0      = 9.81 [1,-2]/(lam*sq(freq_hz));
  G       = g0;
  rho1    = 519.933 [0]/r_ref;
  rho2    = 1.0 [0];
  mu1     = 3.908e-5 [2,-1]/(r_ref*sq(lam)*freq_hz);
  mu2     = 3.124e-5 [2,-1]/(r_ref*sq(lam)*freq_hz);
  sigma12 = 2.181e-3 [3,-2]/(r_ref*cube(lam)*sq(freq_hz));

  rigid = true;
  theta_H = 0.5;
  lambda_t[] = {0.};

  run();
}

/**
We cluster layers geometrically towards the internal interface to
resolve the interfacial Stokes boundary layer
$\delta / \lambda \approx 0.012$, and seed a small cosine perturbation
at rest across two wavelengths. */

event init (i = 0)
{
  geometric_beta_interface (0.05, 0.05);

  double k = 4.*pi/L0;
  foreach() {
    zb[] = 0.;
    double dzint = a0*cos (k*x);
    double H1 = H1_0 + dzint;
    double H2 = H2_0 - dzint;
    foreach_layer() {
      h[] = (point.l < nl1 ? H1 : H2)*beta[point.l];
      u.x[] = 0.;
      w[] = 0.;
    }
  }
}

/**
The harmonic parametric forcing $-G \Gamma \cos(\Omega t)$ is applied
at the midpoint of each timestep to the internal interface pressure
gradient (the upper boundary is a flat rigid lid). */

event acceleration (i++)
{
  double a_par = G*Gamma*cos (Omega*(t + dt/2.));
  scalar zint[];
  foreach() {
    double H1 = 0.;
    foreach_layer_range (0, nl1)
      H1 += h[];
    zint[] = zb[] + H1;
  }
  foreach_face() {
    double ax_int =
      a_par*(rho1 - rho2)/rho1*gmetric(0)*(zint[] - zint[-1])/Delta;
    foreach_layer_range (0, nl1)
      ha.x[] += hf.x[]*ax_int;
  }
}

/**
We track the internal interface displacement $z_{\text{int}} - H_1$ at
$x = 0$ over 40 forcing periods and verify subharmonic alternation and
growth rate against Kumar & Tuckerman (1994, Fig. 1b). */

double a_14 = 0. [1], a_15 = 0. [1];

event logfile (t += 1. [0,1]/16.; t <= 40. [0,1] + 1e-9)
{
  double dzint = 0.;
  foreach_point (0., serial) {
    double zint = zb[];
    foreach_layer_range (0, nl1)
      zint += h[];
    dzint = zint - H1_0;
  }
  fprintf (stderr, "%g %g\n", t, dzint);

  if (fabs (t - 14.) < 1e-6)
    a_14 = dzint;
  else if (fabs (t - 15.) < 1e-6)
    a_15 = dzint;
  else if (fabs (t - 16.) < 1e-6) {
    double sigT = 0.5*log (fabs (dzint/a_14));
    assert (a_15*dzint < 0.);
    assert (fabs (sigT - sigT_ex)/sigT_ex < 0.08);
  }
}

/**
At the end of the run ($t = 40T$), we output the physical interface
heights (in mm) across the two-wavelength domain. */

event profiles (t = end)
{
  foreach (serial) {
    double zint = zb[];
    foreach_layer_range (0, nl1)
      zint += h[];
    double Htot = 0.;
    foreach_layer()
      Htot += h[];
    assert (fabs (zb[] + Htot - (H1_0 + H2_0)) < 1e-10);
    printf ("%g %g %g\n", x, zint*lam_mm, (zb[] + Htot)*lam_mm);
  }
}

/**
## References

~~~bib
@article{kumar1994,
  title={Parametric instability of the interface between two fluids},
  author={Kumar, Krishna and Tuckerman, Laurette S.},
  journal={Journal of Fluid Mechanics},
  volume={279},
  pages={49--68},
  year={1994},
  doi={10.1017/S0022112094003812}
}
~~~

## See also

* [Open-bath zigzag Faraday mode](pb06_zigzag.c)
* [Open-bath varicose Faraday mode](pb06_varicose.c)
* [Viscous dissipation of a linear interfacial wave](viscous_two_phase.c)
*/
