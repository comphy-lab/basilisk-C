/**
# Non-Boussinesq lock-exchange with variable density and viscosity

Using the same rigid-lid $8 \times 1$ box and smooth hyperbolic-tangent
initialization as [`lock_exchange_boussinesq.c`](lock_exchange_boussinesq.c)
(modeled on [`src/test/kh.c`](/src/test/kh.c)), we push the density contrast
deep into the non-Boussinesq regime with a **$10{:}1$ density ratio**
($\rho_L = 1$, $\rho_R = 10$) and a **$100{:}1$ dynamic-viscosity contrast**
($\mu_L = 10^{-4}$, $\mu_R = 10^{-2}$).

This test verifies the composition of:

* [`baroclinic.h`](../baroclinic.h) — non-Boussinesq baroclinic hydrostatic
  pressure anomaly $q'$,
* [`properties.h`](../properties.h) — local `scalar rho` and `scalar mu`,
* momentum-conserving BCG advection ([`hydro.h`](../hydro.h)) and coupled
  $(\rho, \rho\mathbf{u})$ monotonic remapping ([`remap.h`](../remap.h),
  `cell_lim = mono_limit`),
* conservative harmonic-viscosity horizontal diffusion
  ([`horizontal_diffusion.h`](../horizontal_diffusion.h)) and vertical
  viscous diffusion ([`diffusion.h`](../diffusion.h)).

Unlike the symmetric Boussinesq gravity current, the large density contrast
produces the characteristic **dense/light front asymmetry** described by
[Lowe et al. (2005)](#lowe2005) and [Birman et al. (2005)](#birman2005): the
dense bottom current becomes thinner and faster while the lighter upper front
remains thicker and slower.

~~~pythonplot Ten equally-spaced density contours at $t = 3$ (1:1 aspect ratio).
import numpy as np
import matplotlib.pyplot as plt

data = np.loadtxt('out', comments='#')
nx = len(np.unique(data[:, 0]))
nl = len(data) // nx
X = data[:, 0].reshape(nx, nl)
Z = data[:, 1].reshape(nx, nl)
R = data[:, 2].reshape(nx, nl)

fig, ax = plt.subplots(figsize=(8.0, 1.55))
levels = np.linspace(1.5, 9.5, 10)
ax.contour(X, Z, R, levels=levels, colors='k', linewidths=0.7)
ax.set_aspect('equal')
ax.set_xlim([-4, 4])
ax.set_ylim([0, 1])
ax.set_yticks([])
ax.set_xlabel('$x$')
plt.tight_layout()
plt.savefig('lock_exchange_contours.svg')
~~~

~~~pythonplot Density field $\rho(x, z)$ at $t = 3$ (1:1 aspect ratio).
import numpy as np
import matplotlib.pyplot as plt

data = np.loadtxt('out', comments='#')
nx = len(np.unique(data[:, 0]))
nl = len(data) // nx
X = data[:, 0].reshape(nx, nl)
Z = data[:, 1].reshape(nx, nl)
R = data[:, 2].reshape(nx, nl)

fig, ax = plt.subplots(figsize=(8.0, 1.75))
pcm = ax.pcolormesh(X, Z, R, shading='gouraud', cmap='RdYlBu_r',
                    vmin=1., vmax=10., rasterized=True)
levels = np.linspace(1.5, 9.5, 10)
ax.contour(X, Z, R, levels=levels, colors='k', linewidths=0.45, alpha=0.6)
cbar = fig.colorbar(pcm, ax=ax, pad=0.015, aspect=12)
cbar.set_label(r'$\rho / \rho_L$')
ax.set_aspect('equal')
ax.set_xlim([-4, 4])
ax.set_ylim([0, 1])
ax.set_yticks([])
ax.set_xlabel('$x$')
plt.tight_layout()
plt.savefig('lock_exchange_rho.svg', dpi=150)
~~~

~~~pythonplot Density bounds and kinetic energy evolution.
import numpy as np
import matplotlib.pyplot as plt

data = np.loadtxt('log')
t, rmin, rmax, mom, ke = data[:,0], data[:,1], data[:,2], data[:,3], data[:,4]

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.0, 3.0))
ax1.plot(t, rmin, label=r'$\min(\rho)$', color='#2166ac')
ax1.plot(t, rmax, label=r'$\max(\rho)$', color='#b2182b')
ax1.axhline(1., ls='--', lw=0.8, color='k')
ax1.axhline(10., ls='--', lw=0.8, color='k')
ax1.set_xlabel('$t$')
ax1.set_ylabel(r'$\rho$')
ax1.legend(loc='center right')

ax2.plot(t, ke, color='#08519c', label='Kinetic energy')
ax2.set_xlabel('$t$')
ax2.set_ylabel('$E_k$')
ax2.legend(loc='upper left')
plt.tight_layout()
plt.savefig('lock_exchange_diagnostics.svg')
~~~
*/

#include "grid/multigrid1D.h"
#include "acastillo/layered/hydro.h"
#include "acastillo/layered/nh.h"
#include "acastillo/layered/remap.h"
#include "acastillo/layered/baroclinic.h"
#include "acastillo/layered/horizontal_diffusion.h"

double H0 = 1. [1], rho_L = 1. [0], rho_R = 10. [0];
double mu_L = 1e-4 [2,-1], mu_R = 1e-2 [2,-1];
int max_mgp_i = 0;

int main()
{
  L0 = 8. [1];
  X0 = -L0/2.;
  nl = 32;
  N = nl*8;
  G = 1. [1,-2];
  rho0 = rho_L;
  rigid = true;
  theta_H = 0.51;
  cell_lim = mono_limit;
  lambda_b[] = {HUGE};
  DT = 0.015 [0,1];
  TOLERANCE = 1e-6 [*];
  run();
}

event init (i = 0)
{
  init_local_mu (true);
  foreach() {
    double zc = zb[];
    foreach_layer() {
      h[] = H0/nl;
      zc += h[]/2.;
      double f = 0.5*(1. + tanh ((x + 0.1 [1]*cos (pi*zc/(2. [1])))/0.04 [1]));
      rho[] = rho_L + (rho_R - rho_L)*f;
      mu[]  = mu_L  + (mu_R  - mu_L)*f;
      zc += h[]/2.;
    }
  }
}

event viscous_term (i++)
{
  implicit_horizontal_diffusion_ml ({u, w}, 0., dt);
}

event logfile (t += 0.1 [0,1]; t <= 3.0 [0,1] + 1e-9)
{
  double rmin = HUGE, rmax = -HUGE, mom = 0., ke = 0.;
  foreach (reduction(min:rmin) reduction(max:rmax)
           reduction(+:mom) reduction(+:ke))
    foreach_layer() {
      if (rho[] < rmin) rmin = rho[];
      if (rho[] > rmax) rmax = rho[];
      mom += rho[]*h[]*u.x[]*Delta;
      ke  += 0.5*rho[]*h[]*(sq(u.x[]) + sq(w[]))*Delta;
    }
  if (mgp.i > max_mgp_i) max_mgp_i = mgp.i;
  fprintf (stderr, "%g %.6f %.6f %.4e %.4e %d\n",
           t, rmin, rmax, mom, ke, mgp.i);
  assert (rmin >= rho_L - 1e-6);
  assert (rmax <= rho_R + 1e-6);
}

event end (t = 3.0 [0,1])
{
  foreach (serial) {
    double zc = zb[];
    foreach_layer() {
      zc += h[]/2.;
      printf ("%g %g %.6f\n", x, zc, rho[]);
      zc += h[]/2.;
    }
  }
  assert (max_mgp_i <= 40);
}

/**
## References

~~~bib
@article{lowe2005,
  title = {The non-Boussinesq lock-exchange problem. {Part 1}. Theory and
           experiments},
  author = {Lowe, R. J. and Rottman, J. W. and Linden, P. F.},
  journal = {Journal of Fluid Mechanics},
  volume = {537},
  pages = {101--124},
  year = {2005},
  doi = {10.1017/S0022112005005069}
}

@article{birman2005,
  title = {The non-Boussinesq lock-exchange problem. {Part 2}.
           High-resolution simulations},
  author = {Birman, V. K. and Martin, J. E. and Meiburg, E.},
  journal = {Journal of Fluid Mechanics},
  volume = {537},
  pages = {125--144},
  year = {2005},
  doi = {10.1017/S0022112005005082}
}

@article{rudman1998,
  title = {A volume-tracking method for incompressible multifluid flows
           with large density variations},
  author = {Rudman, Murray},
  journal = {International Journal for Numerical Methods in Fluids},
  volume = {28},
  number = {2},
  pages = {357--378},
  year = {1998},
  doi = {10.1002/(SICI)1097-0363(19980815)28:2<357::AID-FLD750>3.0.CO;2-D}
}
~~~

## See also

* [`tests/lock_exchange_boussinesq.c`](lock_exchange_boussinesq.c) —
  Boussinesq counterpart ($\Delta\rho/\rho_0 = 10^{-2}$).
* [`baroclinic.h`](../baroclinic.h) — non-Boussinesq baroclinic hydrostatic
  pressure anomaly.
* [`horizontal_diffusion.h`](../horizontal_diffusion.h) — conservative
  harmonic-viscosity horizontal diffusion.
* [`properties.h`](../properties.h) — local `scalar rho` and `scalar mu`
  primitives.
*/
