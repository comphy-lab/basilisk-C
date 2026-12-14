/**
# Viscous Faraday Wave Growth Rate (Kumar 1996, Fig. 1)

Linear 1D $(x, z)$ verification of
[`acastillo/layered/viscous_surface.h`](../viscous_surface.h) against the exact
viscous Floquet solution of [Kumar (1996, Fig. 1)](#kumar1996). For these
parameters, the Floquet subharmonic growth rate is $\sigma_F T = 0.36972$.
*/

#include "grid/multigrid1D.h"
#include "layered/hydro-tension.h"
#include "layered/nh.h"
#include "layered/remap.h"
#include "acastillo/layered/viscous_surface.h"

/** 
For glycerine--water in a $h = 2~\text{mm}$ layer oscillated at $f = 60~\text{Hz}$:

* $\nu = 1.02\times 10^{-4}~\text{m}^2/\text{s}$,
  $\sigma/\rho = 5.541\times 10^{-5}~\text{m}^3/\text{s}^2$,
  $g = 9.81~\text{m}/\text{s}^2$,
* Critical wavenumber $k_c = 0.80135~\text{mm}^{-1}$
  ($\lambda_c = 7.8407~\text{mm}$, $k_c h = 1.6027$),
* Critical threshold $a_c/g = 13.767$, viscous parameter
  $2\nu k_c^2/(\omega/2) = 0.694$,
* Supercritical forcing $\Gamma = 1.25\,a_c/g = 17.209$.

We nondimensionalize using $[L] = \lambda_c$ and $[T] = 1/f$, so $L_0 = 1$ and
$\omega = 2\pi$. */

double h0, g0, sig0, nu0;
double Gamma = 17.209;
double omega = 2.*pi;
double a0    = 1e-6;
double tend  = 5.;

int main()
{
  double lam_c = 7.8407e-3, freq = 60.;
  h0   = 2.0e-3   / lam_c;
  g0   = 9.81     / (lam_c*sq(freq));
  sig0 = 5.541e-5 / (cube(lam_c)*sq(freq));
  nu0  = 1.02e-4  / (sq(lam_c)*freq);

  nl = 16;
  N  = 32;

  linearised = true;
  L0 = 1.;
  origin (0.);
  periodic (right);

  G = g0;
  nu = nu0;
  const scalar sig_field[] = sig0;
  sigma = sig_field;

  TOLERANCE = 1e-8;
  CFL_H = 0.5;
  DT = 1./256.;

  run();
}

/**
## Initial conditions

We start from rest on a flat bottom (`zb = 0`) with a small-amplitude cosine
perturbation $\eta(x, 0) = h_0 + a_0 \cos(2\pi x/L_0)$ distributed across the
`nl` layers. */

event init (i = 0)
{
  foreach() {
    zb[] = 0.;
    double H = h0 + a0*cos (2.*pi*x/L0);
    foreach_block_inner()
      h[] = beta[point.l]*H;
  }
}

/**
## External forcing

In the vibrating frame, the effective gravity is
$$
\displaystyle
g_{\text{eff}}(t) = g_0\bigl(1 - \Gamma\cos(\omega t)\bigr),
$$
so the barotropic acceleration splits into two parts. Here, constant `G = g0` is
handled implicitly by the barotropic solver, while the oscillatory term is added
explicitly at the midpoint $t + \Delta t/2$. 
*/

event acceleration (i++)
{
  double a_par = g0*Gamma*cos (omega*(t + dt/2.));
  foreach_face() {
    double ax = a_par*gmetric(0)*(eta[] - eta[-1])/Delta;
    foreach_block_inner()
      ha.x[] += hf.x[]*ax;
  }
}

/**
## Outputs

We record the fundamental cosine Fourier amplitude
$$
\displaystyle
\hat{\eta}_{\cos}(t) =
\frac{2}{L_0}\int_0^{L_0} (\eta - h_0)\cos(2\pi x/L_0)\,dx,
$$
the total kinetic energy, and the non-hydrostatic multigrid iteration count
`mgp.i`. */

event logfile (t += 1./32.; t <= tend + 1e-9)
{
  double eta_cos = 0., ke = 0.;
  foreach (reduction(+:eta_cos) reduction(+:ke)) {
    eta_cos += (eta[] - h0)*cos (2.*pi*x/L0)*Delta;
    foreach_block_inner()
      ke += 0.5*h[]*(sq(u.x[]) + sq(w[]))*Delta;
  }
  eta_cos *= 2./L0;
  fprintf (stdout, "%.8f %.10e %.10e %d\n", t, eta_cos, ke, mgp.i);
}

/**
~~~pythonplot Subharmonic free-surface envelope vs. Kumar (1996) Floquet theory
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({
    "font.size": 8,
    "axes.titlesize": 8.5,
    "axes.labelsize": 7.5,
    "xtick.labelsize": 7,
    "ytick.labelsize": 7,
    "legend.fontsize": 7,
})

data = np.loadtxt("out")
t, eta_cos = data[:, 0], np.abs(data[:, 1])

# Fit envelope growth rate across peaks in t in [2, 5]
m1 = (t >= 2.0) & (t <= 3.0)
m2 = (t >= 4.0) & (t <= 5.0)
i1 = np.where(m1)[0][np.argmax(eta_cos[m1])]
i2 = np.where(m2)[0][np.argmax(eta_cos[m2])]
sig_num = np.log(eta_cos[i2] / eta_cos[i1]) / (t[i2] - t[i1])
sig_ref = 0.36972

fig, ax = plt.subplots(figsize=(4.8, 3.6), constrained_layout=True)
ax.semilogy(t, np.maximum(eta_cos, 1e-12), lw=1.2,
            label=rf"Multilayer ($\sigma T = {sig_num:.5f}$)")
ax.semilogy(t, eta_cos[i1] * np.exp(sig_ref * (t - t[i1])), "k--", lw=1.2,
            label=rf"Kumar (1996) ($\sigma_F T = {sig_ref:.5f}$)")
ax.set_xlabel(r"$t / T$")
ax.set_ylabel(r"$|\hat{\eta}_{\cos}| / \lambda_c$")
ax.set_xlim(0, t[-1])
ax.set_ylim(1e-7, 2e-5)
ax.grid(True, which="both", alpha=0.3)
ax.legend(loc="lower right")
ax.set_title("Kumar (1996, Fig. 1) Viscous Faraday Growth Rate")

plt.savefig("faraday_kumar_1d_envelope.png", dpi=150)
plt.close(fig)
~~~

## References

~~~bib
@article{kumar1996,
  author  = {Kumar, Krishna},
  title   = {Linear theory of {Faraday} instability in viscous liquids},
  journal = {Proceedings of the Royal Society of London. Series A: Mathematical, Physical and Engineering Sciences},
  volume  = {452},
  number  = {1948},
  pages   = {1113--1126},
  year    = {1996},
  doi     = {10.1098/rspa.1996.0056}
}
~~~
*/
