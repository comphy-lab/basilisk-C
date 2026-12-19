/**
# Two-fluid Faraday instability: varicose mode (Pototsky & Bestehorn, 2016)

Using the two-fluid multilayer model, we reproduce the baroclinic
(varicose) subharmonic Faraday mode from Pototsky & Bestehorn (2016,
Fig. 4a): an open bath of $1.9~\text{mm}$ isopropanol
($\rho_2 = 785~\text{kg/m}^3$,
$\mu_2 = 1.8 \times 10^{-3}~\text{Pa}\cdot\text{s}$) floating on
$5.0~\text{mm}$ perfluorinated oil ($\rho_1 = 1850~\text{kg/m}^3$,
$\mu_1 = 2.6 \times 10^{-2}~\text{Pa}\cdot\text{s}$), with
interfacial tension $\sigma_{12} = 6.3 \times 10^{-3}~\text{N/m}$ and
free-surface tension $\sigma = 2.4 \times 10^{-2}~\text{N/m}$,
subjected to vertical harmonic acceleration at $f = 10~\text{Hz}$,
$$
g_{\text{eff}}(t) = g\,(1 - \Gamma \cos\Omega t),
$$
with wavenumber $k = 0.35~\text{mm}^{-1}$ and forcing amplitude
$\Gamma = 0.90$.

Variables are nondimensionalized by the wavelength $\lambda = 2\pi/k$,
the forcing period $T = 1/f$ ($\Omega = 2\pi/T$), and the upper-fluid
density $\rho_2$. Linear Floquet theory predicts subharmonic
exponential growth with rate $\sigma_F T = 0.29746$ and an
out-of-phase (varicose) displacement of both interfaces.

We get the following figures, showing exponential growth in agreement
with Floquet theory.

~~~pythonplot Interface displacements at $x = 0$ vs. Floquet theory.
import numpy as np
import matplotlib.pyplot as plt

data = np.loadtxt('log')
t, dzint, deta = data[:,0], data[:,1], data[:,2]

fig, ax = plt.subplots(figsize=(5.5, 3.5))
ax.semilogy(t, np.abs(dzint), color='#08519c',
            label='$|z_{\\mathrm{int}} - H_1| / \\lambda$')
ax.semilogy(t, np.abs(deta), color='#d94801',
            label='$|\\eta - \\eta_0| / \\lambda$')
ax.semilogy(t[::16], np.abs(dzint[::16]), 'o', ms=4, color='#08519c')
ax.semilogy(t, 5.5e-5*np.exp(0.297455*t), '--', color='k',
            label='Floquet (0.2975)')
ax.set_xlabel('$t / T$')
ax.set_ylabel('Displacement / $\\lambda$')
ax.set_xlim([0, 20])
ax.legend(loc='lower right')
plt.tight_layout()
plt.savefig('pb06_varicose_growth.svg')
~~~

~~~pythonplot Two-layer cross-section at $t = 20T$ (true physical height in mm)
import numpy as np
import matplotlib.pyplot as plt

data = np.loadtxt('out', comments='#')
x, zint, eta = data[:,0], data[:,1], data[:,2]

fig, ax = plt.subplots(figsize=(5.5, 3.5))
ax.fill_between(x, 0., zint, color='#c6dbef', label='Fluid 1 (oil)')
ax.fill_between(x, zint, eta, color='#fee6ce', label='Fluid 2 (isopropanol)')
ax.plot(x, zint, color='#08519c', lw=1.5)
ax.plot(x, eta, color='#d94801', lw=1.5)
ax.axhline(5.0, ls=':', color='#666666', lw=1.)
ax.axhline(6.9, ls=':', color='#666666', lw=1.)
ax.set_xlabel('$x / \\lambda$')
ax.set_ylabel('$z$ (mm)')
ax.set_xlim([0, 2])
ax.set_ylim([0, max(8.5, 1.1*np.max(eta))])
ax.legend(loc='lower left')
plt.tight_layout()
plt.savefig('pb06_varicose_profile.svg')
~~~
*/

#include "grid/multigrid1D.h"
#include "acastillo/layered/hydro-tension.h"
#include "acastillo/layered/nh.h"
#include "acastillo/layered/remap.h"
#include "acastillo/layered/two-phase.h"
#include "acastillo/layered/viscous_surface.h"

/**
Physical and forcing parameters nondimensionalized by $\lambda$, $T$,
and $\rho_2$. */

double H1_0 = 0. [1], H2_0 = 0. [1], lam_mm = 0.;
double Gamma = 0.90 [0];
double Omega = 2.*pi [0,-1];
double a0 = 1e-4 [1];
double sigT_ex = 0.297455 [0];

int main()
{
  double freq_hz = 10.0, k_mm = 0.35;
  double lam = 2.*pi/(k_mm*1e3);
  double r_ref = 785.0;
  lam_mm = lam*1e3;

  L0 = 2. [1];
  origin (0.);
  periodic (right);
  N = 64;
  nl = 32;
  nl1 = 16;
  TOLERANCE = 1e-10 [*];
  DT = 1. [0,1]/128.;

  H1_0    = 5.0e-3/lam;
  H2_0    = 1.9e-3/lam;
  G       = 9.81/(lam*sq(freq_hz));
  rho1    = 1850.0/r_ref;
  rho2    = 1.0;
  mu1     = 0.026/(r_ref*sq(lam)*freq_hz);
  mu2     = 0.0018/(r_ref*sq(lam)*freq_hz);
  sigma12 = 0.0063/(r_ref*cube(lam)*sq(freq_hz));
  double s_top = 0.024/(r_ref*cube(lam)*sq(freq_hz));
  const scalar sig_field[] = s_top;
  sigma = sig_field;

  run();
}

/**
We cluster layers towards the internal interface and seed a small
out-of-phase cosine perturbation at rest across two wavelengths. */

event init (i = 0)
{
  geometric_beta_interface (0.2, 0.2);

  double k = 4.*pi/L0;
  foreach() {
    zb[] = 0.;
    double dzint = a0*cos (k*x);
    double deta  = - 0.5*a0*cos (k*x);
    double H1 = H1_0 + dzint;
    double H2 = H2_0 + (deta - dzint);
    foreach_layer() {
      h[] = (point.l < nl1 ? H1 : H2)*beta[point.l];
      u.x[] = 0.;
      w[] = 0.;
    }
  }
}

/**
The harmonic parametric forcing $-G \Gamma \cos(\Omega t)$ is applied
at the midpoint of each timestep to both interface pressure gradients. */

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
    double ax_top = a_par*rho2*gmetric(0)*(eta[] - eta[-1])/Delta;
    double ax_int =
      a_par*(rho1 - rho2)/rho1*gmetric(0)*(zint[] - zint[-1])/Delta;
    foreach_layer() {
      ha.x[] += hf.x[]*ax_top/face_rho (h, rho, 0);
      if (point.l < nl1)
        ha.x[] += hf.x[]*ax_int;
    }
  }
}

/**
We track the interface displacements $z_{\text{int}} - H_1$ and
$\eta - (H_1 + H_2)$ at the first grid point ($x = \Delta/2$) over 16
forcing periods, and check subharmonic alternation, growth rate, and
out-of-phase (varicose) polarity. */

double a_10 = 0. [1], a_11 = 0. [1];

event logfile (t += 1. [0,1]/16.; t <= 20. [0,1] + 1e-9)
{
  double dzint = 0., deta = 0.;
  foreach_point (0., serial) {
    double zint = zb[];
    foreach_layer_range (0, nl1)
      zint += h[];
    dzint = zint - H1_0;
    deta  = eta[] - (H1_0 + H2_0);
  }
  fprintf (stderr, "%g %g %g\n", t, dzint, deta);

  double a = dzint;
  if (fabs (t - 10.) < 1e-6)
    a_10 = a;
  else if (fabs (t - 11.) < 1e-6)
    a_11 = a;
  else if (fabs (t - 12.) < 1e-6) {
    double sigT = 0.5*log (fabs (a/a_10));
    assert (a_11*a < 0.);
    assert (fabs (sigT - sigT_ex)/sigT_ex < 0.05);
    assert (deta*dzint < 0.);
  }
}

/**
At the end of the run ($t = 20T$), we output the physical interface
heights (in mm) across the two-wavelength domain. */

event profiles (t = end)
{
  foreach (serial) {
    double zint = zb[];
    foreach_layer_range (0, nl1)
      zint += h[];
    printf ("%g %g %g\n", x, zint*lam_mm, eta[]*lam_mm);
  }
}

/**
## References

~~~bib
@article{pototsky2016,
  title={Faraday instability of a two-layer liquid film with a free upper surface},
  author={Pototsky, Andrey and Bestehorn, Michael},
  journal={Physical Review Fluids},
  volume={1},
  number={2},
  pages={023901},
  year={2016},
  publisher={APS},
  doi={10.1103/PhysRevFluids.1.023901}
}
~~~

## See also

* [Zigzag mode at $k = 0.14~\text{mm}^{-1}$](pb06_zigzag.c)
* [Viscous dissipation of a linear interfacial wave](viscous_two_phase.c)
*/
