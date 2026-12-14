/**
# Faraday Waves in an Annulus

We simulate standing Faraday waves confined to a submerged annular channel
($R_{\text{in}} < r < R_{\text{out}}$) using the non-hydrostatic multilayer
solver with [`viscous_surface.h`](../../layered/viscous_surface.h).

The fluid properties match the glycerine–water mixture of
[Edwards & Fauve (1994)](#edwards1994), driven monochromatically at
$f_1 = 58.4\text{ Hz}$ ($\lambda_1 = 9.52\text{ mm}$). Both the central island
($r < R_{\text{in}}$) and the outer shelf ($r > R_{\text{out}}$) are raised to
depth $0.4\,h_0$, damping the waves outside the channel without solid walls
piercing the free surface.

## Solver & parameters */

#include "grid/multigrid.h"
#include "layered/hydro-tension.h"
#include "layered/nh.h"
#include "layered/remap.h"
#include "acastillo/layered/viscous_surface.h"

double h0, g0, sig0, nu0;
double Gamma = 11.0;
double omega = 2.*pi;
double R_in  = 2.00;
double R_out = 3.20;
double w_rim = 0.10;
double a0    = 5e-3;
double tend  = 12.;

int main()
{
  const double g_dim    = 9.81;
  const double nu_dim   = 1.02e-4;
  const double sig_dim  = 5.541e-5;
  const double h_dim    = 2.9e-3;
  const double f1_dim   = 58.4;
  const double lam1_dim = 9.52e-3;
  const double T1_dim   = 1./f1_dim;

  h0   = h_dim/lam1_dim;
  g0   = g_dim*sq(T1_dim)/lam1_dim;
  sig0 = sig_dim*sq(T1_dim)/cube(lam1_dim);
  nu0  = nu_dim*T1_dim/sq(lam1_dim);

  L0 = 8.;
  origin (-L0/2., -L0/2.);
  periodic (right);
  periodic (top);

  N  = 128;
  nl = 5;
  G  = g0;
  nu = nu0;
  const scalar sig_field[] = sig0;
  sigma = sig_field;

  TOLERANCE = 1e-4;
  CFL_H = HUGE;
  DT = 1./64.;

  run();
}

/**
## Submerged bathymetry & initial condition

The channel width is $R_{\text{out}} - R_{\text{in}} = 1.2\,\lambda_1$ with
mean radius $R_0 = 2.6\,\lambda_1$ (circumference $2\pi R_0 \approx 16.3\,\lambda_1$).
We seed a global $m = 16$ azimuthal crown mode; the shallow central island and
outer shelf damp the perturbation outside the annulus. */

event init (i = 0)
{
  scalar e0[];
  double mean = 0.;
  foreach (reduction(+:mean)) {
    double r = hypot (x, y);
    double th = atan2 (y, x);
    e0[] = a0*cos (16.*th)*tanh (r);
    mean += e0[];
  }
  mean /= sq(N);

  foreach() {
    double r = hypot (x, y);
    double mask = 0.5*(1. + tanh ((r - R_in)/w_rim))
                * 0.5*(1. - tanh ((r - R_out)/w_rim));
    zb[] = 0.6*h0*(1. - mask);
    double H = h0 - zb[] + (e0[] - mean);
    foreach_block_inner()
      h[] = beta[point.l]*H;
  }
}

/**
## Parametric forcing */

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
## Outputs */

event logfile (t = 0.; t <= tend + 1e-9; t += 1./16.)
{
  double eta_rms = 0., eta_max = 0., area = 0.;
  foreach (reduction(+:eta_rms) reduction(max:eta_max) reduction(+:area)) {
    double r = hypot (x, y);
    if (r > R_in && r < R_out) {
      double e = eta[] - h0;
      eta_rms += sq(e)*dv();
      eta_max = max (eta_max, fabs (e));
      area += dv();
    }
  }
  eta_rms = area > 0. ? sqrt (eta_rms/area) : 0.;
  if (pid() == 0) {
    fprintf (stdout, "%.6f %.8e %.8e %d\n", t, eta_rms, eta_max, mgp.i);
    fflush (stdout);
  }
}

event final_field (t = end)
{
  scalar eta_p[];
  foreach()
    eta_p[] = eta[] - h0;
  FILE * fp = fopen ("eta_final.dat", "w");
  output_field ({eta_p, zb}, fp, N, linear = false);
  fclose (fp);
}

/**
## Results

~~~pythonplot Time evolution of the surface elevation inside the annulus
import numpy as np
import matplotlib.pyplot as plt

data = np.loadtxt("out")
t, rms, emax = data[:, 0], data[:, 1], data[:, 2]
sigma_th = 0.2091  # Kumar (1996) Floquet growth rate at k = 2*pi, Gamma = 11

m = (t >= 1.5) & (t <= 2.5)
i0 = np.where(m)[0][np.argmax(rms[m])]
t_ref = np.linspace(t[i0], 10.0, 100)

fig, ax = plt.subplots(figsize=(4.8, 3.6))
ax.semilogy(t, rms, label=r"$\eta_{\mathrm{rms}}/\lambda_1$")
ax.semilogy(t, emax, ":", label=r"$\eta_{\max}/\lambda_1$")
ax.semilogy(t_ref, rms[i0]*np.exp(sigma_th*(t_ref - t[i0])), "k--", lw=1.2,
            label=rf"Theory ($\sigma_{{\mathrm{{th}}}} T_1 = {sigma_th:.3f}$)")
ax.set_xlabel(r"$t / T_1$")
ax.set_ylabel(r"Amplitude / $\lambda_1$")
ax.set_xlim(0, 12)
ax.legend(frameon=False, fontsize=8)
ax.grid(True, alpha=0.3)
fig.tight_layout()
plt.savefig("amplitude.png", dpi=150)
~~~

~~~pythonplot Final surface elevation and shadowgraph
import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.axes_grid1 import make_axes_locatable

d = np.loadtxt("eta_final.dat")
n = int(round(np.sqrt(len(d))))
x = d[:, 0].reshape(n, n)
y = d[:, 1].reshape(n, n)
eta = d[:, 2].reshape(n, n)
zb = d[:, 3].reshape(n, n)
dx = x[1, 0] - x[0, 0]

lap = (np.roll(eta, -1, 0) + np.roll(eta, 1, 0) +
       np.roll(eta, -1, 1) + np.roll(eta, 1, 1) - 4.0*eta) / dx**2
lscale = np.percentile(np.abs(lap[zb < 0.5*zb.max()]), 99) + 1e-12
shadow = np.clip(0.5 - 0.5 * lap / lscale, 0.0, 1.0)

fig, axes = plt.subplots(1, 2, figsize=(7.6, 3.4))
vmax = max(np.max(np.abs(eta)), 1e-6)
ext = [x.min(), x.max(), y.min(), y.max()]
im0 = axes[0].imshow(eta.T, origin="lower", extent=ext,
                     cmap="RdBu_r", vmin=-vmax, vmax=vmax)
axes[0].contour(x, y, zb, levels=[0.5*zb.max()], colors="k", linewidths=0.8)
axes[0].set_title(r"$\eta'/\lambda_1$")
axes[0].set_xlabel(r"$x/\lambda_1$")
axes[0].set_ylabel(r"$y/\lambda_1$")
cax0 = make_axes_locatable(axes[0]).append_axes("right", size="5%", pad=0.08)
fig.colorbar(im0, cax=cax0)

axes[1].imshow(shadow.T, origin="lower", extent=ext, cmap="gray", vmin=0, vmax=1)
axes[1].contour(x, y, zb, levels=[0.5*zb.max()], colors="gold", linewidths=0.8, alpha=0.8)
axes[1].set_title("Shadowgraph")
axes[1].set_xlabel(r"$x/\lambda_1$")
axes[1].set_ylabel(r"$y/\lambda_1$")
cax1 = make_axes_locatable(axes[1]).append_axes("right", size="5%", pad=0.08)
cax1.axis("off")

fig.tight_layout()
plt.savefig("surface.png", dpi=150)
~~~

## See also

- [VOF version](../vof/annulus.c)

## References

~~~bib
@article{edwards1994,
  title={Patterns and quasi-patterns in the Faraday experiment},
  author={Edwards, W. Stuart and Fauve, St{\'e}phan},
  journal={Journal of Fluid Mechanics},
  volume={278},
  pages={123--148},
  year={1994},
  doi={10.1017/S0022112094003642}
}
~~~
*/
