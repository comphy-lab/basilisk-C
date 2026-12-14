/**
# Faraday Square Pattern (VOF)

We simulate square Faraday waves in a $4\times 4\times 1$ periodic box using the
two-phase Navier–Stokes VOF solver on a non-cubic adaptive octree
([`acastillo/grid/octree.h`](../../grid/readme)). The fluid properties match the
glycerine–water mixture of [Edwards & Fauve (1994)](#edwards1994) (with air as
the upper phase), driven monochromatically at $f_1 = 58.4\text{ Hz}$ ($\lambda_1
= 9.52\text{ mm}$).

## Solver & parameters

We non-dimensionalize lengths by $\lambda_1$, time by $T_1 = 1/f_1$, and density
by the liquid density $\rho_1$. The lower boundary sits at $z = -h_0$ (`back`),
the resting interface lies at $z = 0$, and the upper boundary sits at
$z = 1 - h_0$ (`front`). */

#define FILTERED 1
#include "acastillo/grid/octree.h"
#include "poisson.h"
#include "navier-stokes/centered.h"
#include "two-phase.h"
#include "navier-stokes/conserving.h"
#include "tension.h"
#include "reduced.h"
#include "view.h"

int minlevel = 2, maxlevel = 4;
double h0, g0;
double Gamma = 11.0;
double omega = 2.*pi;
double a0    = 5e-3;
double tend  = 12.;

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

  dimensions (nx = 4, ny = 4, nz = 1);
  L0 = 4.;
  origin (-L0/2., -L0/2., -h0);
  periodic (right);
  periodic (top);

  N = 4*(1 << minlevel);
  CFL = 0.5;
  DT = 1./32.;
  TOLERANCE = 1e-4;

  run();
}

/**
## Boundary conditions

No-slip on the lower wall at $-z$ (`back`) and open atmospheric boundary at
$+z$ (`front`); periodic in $x$ and $y$. */

u.n[back]  = dirichlet (0.);
u.t[back]  = dirichlet (0.);
u.r[back]  = dirichlet (0.);
u.n[front] = neumann (0.);
p[front]   = dirichlet (0.);
pf[front]  = dirichlet (0.);

/**
## Initial condition & static refined band

We statically refine the liquid layer and wave-crest band ($z < 0.20$) to
`maxlevel` (giving 16 cells per wavelength horizontally) while keeping the
upper air layer coarse at `minlevel`, avoiding per-step remeshing overhead. We
initialize a $4\times 4$ square lattice perturbation on $z = 0$. */

event init (i = 0)
{
  for (int l = minlevel + 1; l <= maxlevel; l++)
    refine (z < 0.20 && level < l);

  fraction (f, 0.5*a0*(cos (2.*pi*x) + cos (2.*pi*y)) - z);

  foreach()
    foreach_dimension()
      u.x[] = 0.;
}

/**
## Parametric forcing

Using [`reduced.h`](/src/reduced.h), the effective vertical gravity
$g_{\text{eff}}(t) = g_0\bigl(1 - \Gamma\cos(\omega t)\bigr)$ is applied
directly at the interface via `G.z = -g_eff`, eliminating hydrostatic pressure
jumps across the density ratio. */

event acceleration (i++)
{
  G.z = -g0*(1. - Gamma*cos (omega*(t + dt/2.)));
}

/**
## Outputs

We log the kinetic energy and pressure-solver iteration count every $T_1/16$,
and render the 3D free surface at $t = t_{\text{end}}$ with `draw_vof("f")`. */

event logfile (t = 0.; t <= tend + 1e-9; t += 1./16.)
{
  double ke = 0.;
  foreach (reduction(+:ke)) {
    double u2 = 0.;
    foreach_dimension()
      u2 += sq(u.x[]);
    ke += 0.5*rho(f[])*u2*dv();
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
  view (fov = 24, theta = 0.6, phi = 0.6, width = 600, height = 600);
  draw_vof ("f", color = "Z", min = -0.05, max = 0.05, linear = true, map = cool_warm);
  save ("surface.png");
}

/**
## Results

![Free surface at $t = 12\,T_1$](square/surface.png)

~~~pythonplot Time evolution of the kinetic energy
import numpy as np
import matplotlib.pyplot as plt

data = np.loadtxt("out")
t, ke = data[1:, 0], np.maximum(data[1:, 1], 1e-16)
sigma_th = 0.2091  # Kumar (1996) Floquet growth rate at k = 2*pi, Gamma = 11

m = (t >= 1.5) & (t <= 2.5)
i0 = np.where(m)[0][np.argmax(ke[m])]
t_ref = np.linspace(t[i0], 10.0, 100)

fig, ax = plt.subplots(figsize=(4.8, 3.6))
ax.semilogy(t, ke, label=r"$E_k$")
ax.semilogy(t_ref, ke[i0]*np.exp(2*sigma_th*(t_ref - t[i0])), "k--", lw=1.2,
            label=rf"Theory ($2\sigma_{{\mathrm{{th}}}} T_1 = {2*sigma_th:.3f}$)")
ax.set_xlabel(r"$t / T_1$")
ax.set_ylabel(r"Kinetic energy")
ax.set_xlim(0, 12)
ax.legend(frameon=False, fontsize=8)
ax.grid(True, alpha=0.3)
fig.tight_layout()
plt.savefig("energy.png", dpi=150)
~~~

## See also

- [Multilayer version](../layered/square.c)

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
