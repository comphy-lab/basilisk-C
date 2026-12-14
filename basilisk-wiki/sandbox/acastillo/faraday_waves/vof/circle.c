/**
# Faraday Quasipattern in a Circle (VOF)

We simulate a 3D 12-fold dodecagonal Faraday quasipattern ($Q$-pattern)
confined inside a submerged circular well using the two-phase Navier–Stokes
VOF solver on an $8\times 8\times 1$ non-cubic adaptive octree
([`acastillo/grid/octree.h`](../../grid/readme)) with submerged bathymetry via
[`embed.h`](/src/embed.h).

The fluid properties and 4:5 two-frequency forcing match
[Edwards & Fauve (1994)](#edwards1994) (glycerine–water with air as the upper
phase, $h_0 = 2.9\text{ mm}$, $f_1 = 58.4\text{ Hz}$, $f_2 = 73.0\text{ Hz}$,
$\lambda_1 = 9.52\text{ mm}$). Because the submerged shelf stays below the free
surface, no contact-angle boundary condition is needed.

## Solver & parameters */

#define FILTERED 1
#include "acastillo/grid/octree.h"
#include "embed.h"
#include "poisson.h"
#include "navier-stokes/centered.h"
#include "two-phase.h"
#include "navier-stokes/conserving.h"
#include "tension.h"
#include "reduced.h"
#include "view.h"

int minlevel = 2, maxlevel = 4;
double h0, g0;
double Gamma = 15.0;
double chi   = 62.*pi/180.;
double phi_f = 0.;
double omega = 2.*pi;
double Rwell = 3.20;
double w_rim = 0.12;
double a0    = 5e-3;
double tend  = 12.;

static double zb_circle (double x, double y)
{
  double r = hypot (x, y);
  return 0.6*h0*0.5*(1. + tanh ((r - Rwell)/w_rim));
}

static double q_seed (double x, double y)
{
  double q = 0.;
  for (int m = 0; m < 6; m++) {
    double th = m*pi/6.;
    q += cos (2.*pi*(x*cos (th) + y*sin (th)));
  }
  return (a0/6.)*q;
}

int main()
{
  const double g_dim    = 9.81;
  const double rho_liq  = 1220.;
  const double rho_air  = 1.205;
  const double nu_liq   = 1.02e-4;
  const double mu_air   = 1.82e-5;
  const double sig_dim  = 5.541e-5;
  const double h_dim    = 2.9e-3;
  const double f1_dim   = 58.4;
  const double lam1_dim = 9.52e-3;
  const double T1_dim   = 1./f1_dim;

  h0      = h_dim/lam1_dim;
  g0      = g_dim*sq(T1_dim)/lam1_dim;
  rho1    = 1.;
  rho2    = rho_air/rho_liq;
  mu1     = nu_liq*T1_dim/sq(lam1_dim);
  mu2     = (mu_air/rho_liq)*T1_dim/sq(lam1_dim);
  f.sigma = sig_dim*sq(T1_dim)/cube(lam1_dim);
  G.z     = -g0;

  dimensions (nx = 8, ny = 8, nz = 1);
  L0 = 8.;
  origin (-L0/2., -L0/2., -h0);
  periodic (right);
  periodic (top);

  N = 8*(1 << minlevel);
  CFL = 0.5;
  DT = 1./48.;
  TOLERANCE = 1e-4;

  run();
}

/**
## Boundary conditions

No-slip on the submerged bathymetry (`embed`) and lower wall at $-z$ (`back`),
open atmospheric boundary at $+z$ (`front`), periodic in $x$ and $y$. */

u.n[embed] = dirichlet (0.);
u.t[embed] = dirichlet (0.);
u.r[embed] = dirichlet (0.);
u.n[back]  = dirichlet (0.);
u.t[back]  = dirichlet (0.);
u.r[back]  = dirichlet (0.);
u.n[front] = neumann (0.);
p[front]   = dirichlet (0.);
pf[front]  = dirichlet (0.);

/**
## Submerged bathymetry & initial condition */

event init (i = 0)
{
  for (int l = minlevel + 1; l <= maxlevel; l++)
    refine (z < 0.25 && level < l);

  solid (cs, fs, z - (-h0 + zb_circle (x, y)));
  fractions_cleanup (cs, fs);

  fraction (f, q_seed (x, y) - z);

  foreach()
    foreach_dimension()
      u.x[] = 0.;
}

/**
## Two-frequency 4:5 parametric forcing */

event acceleration (i++)
{
  double tm = t + dt/2.;
  G.z = -g0*(1. - Gamma*(cos (chi)*cos (omega*tm)
                       + sin (chi)*cos (1.25*omega*tm + phi_f)));
}

/**
## Outputs */

event logfile (t = 0.; t <= tend + 1e-9; t += 1./16.)
{
  double ke = 0.;
  foreach (reduction(+:ke)) {
    if (cs[] > 0.) {
      double u2 = 0.;
      foreach_dimension()
        u2 += sq(u.x[]);
      ke += 0.5*rho(f[])*u2*cs[]*dv();
    }
  }
  ke /= sq(L0);
  if (pid() == 0) {
    fprintf (stdout, "%.6f %.8e %d %ld\n", t, ke, mgp.i, grid->tn);
    fflush (stdout);
  }
}

event final_view (t = end)
{
  scalar Z[];
  foreach()
    Z[] = z;
  view (fov = 24, theta = 0.5, phi = 0.7, width = 600, height = 600);
  draw_vof ("f", color = "Z", min = -0.05, max = 0.05, linear = true, map = cool_warm);
  draw_vof ("cs", fc = {0.7, 0.7, 0.7});
  save ("surface.png");
}

/**
## Results

![Free surface and submerged circular well at $t = 12\,T_1$](circle/surface.png)

~~~pythonplot Time evolution of the kinetic energy
import numpy as np
import matplotlib.pyplot as plt

data = np.loadtxt("out")
t, ke = data[1:, 0], np.maximum(data[1:, 1], 1e-16)
sigma_th = 0.1630  # Unconfined 4:5 Floquet growth rate at k = 2*pi, Gamma = 15

m = (t >= 1.5) & (t <= 2.5)
i0 = np.where(m)[0][np.argmax(ke[m])]
t_ref = np.linspace(t[i0], 8.5, 100)

fig, ax = plt.subplots(figsize=(4.8, 3.6))
ax.semilogy(t, ke, label=r"$E_k$")
ax.semilogy(t_ref, ke[i0]*np.exp(2*sigma_th*(t_ref - t[i0])), "k--", lw=1.2,
            label=rf"Unconfined theory ($2\sigma_{{\mathrm{{th}}}} T_1 = {2*sigma_th:.3f}$)")
ax.set_xlabel(r"$t / T_1$")
ax.set_ylabel(r"Kinetic energy")
ax.set_xlim(0, 12)
ax.legend(frameon=False, fontsize=8)
ax.grid(True, alpha=0.3)
fig.tight_layout()
plt.savefig("energy.png", dpi=150)
~~~

## See also

- [Multilayer version](../layered/circle.c)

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
