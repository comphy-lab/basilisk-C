/**
# Boussinesq lock-exchange (Kelvin--Helmholtz shear instability)

We reproduce the non-hydrostatic lock-exchange test of
[Berntsen et al. (2006)](#berntsen2006) and upstream
[`src/test/kh.c`](/src/test/kh.c) using the non-Boussinesq local-density
multilayer solver ([`hydro.h`](../hydro.h), [`nh.h`](../nh.h),
[`remap.h`](../remap.h), [`baroclinic.h`](../baroclinic.h)) in the Boussinesq
limit $\Delta\rho/\rho_0 = 10^{-2}$.

A rectangular horizontal box $[-4, 4] \times [0, 1]$ with rigid-lid
(`rigid = true`) and symmetric slip top/bottom boundaries (`lambda_b = {HUGE}`)
is filled with a viscous, diffusive fluid ($\nu = 2 \times 10^{-4}$,
$\mathrm{Sc} = 1$). The left half is slightly lighter ($\rho = 0.995$) than
the right half ($\rho = 1.005$), separated by a smooth hyperbolic-tangent
transition.

~~~pythonplot Ten equally-spaced density contours at $t = 21$ (1:1 aspect ratio, compare with [`src/test/kh.c`](/src/test/kh.c)).
import numpy as np
import matplotlib.pyplot as plt

data = np.loadtxt('out', comments='#')
nx = len(np.unique(data[:, 0]))
nl = len(data) // nx
X = data[:, 0].reshape(nx, nl)
Z = data[:, 1].reshape(nx, nl)
R = data[:, 2].reshape(nx, nl)

fig, ax = plt.subplots(figsize=(8.0, 1.55))
levels = np.linspace(0.9955, 1.0045, 10)
ax.contour(X, Z, R, levels=levels, colors='k', linewidths=0.7)
ax.set_aspect('equal')
ax.set_xlim([-4, 4])
ax.set_ylim([0, 1])
ax.set_yticks([])
ax.set_xlabel('$x$')
plt.tight_layout()
plt.savefig('kh_boussinesq_contours.svg')
~~~

~~~pythonplot Density field $\rho(x, z)$ at $t = 21$ (1:1 aspect ratio).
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
                    vmin=0.995, vmax=1.005, rasterized=True)
levels = np.linspace(0.9955, 1.0045, 10)
ax.contour(X, Z, R, levels=levels, colors='k', linewidths=0.45, alpha=0.6)
cbar = fig.colorbar(pcm, ax=ax, pad=0.015, aspect=12)
cbar.set_label(r'$\rho / \rho_0$')
ax.set_aspect('equal')
ax.set_xlim([-4, 4])
ax.set_ylim([0, 1])
ax.set_yticks([])
ax.set_xlabel('$x$')
plt.tight_layout()
plt.savefig('kh_boussinesq_rho.svg', dpi=150)
~~~
*/

#include "grid/multigrid1D.h"
#include "acastillo/layered/hydro.h"
#include "acastillo/layered/nh.h"
#include "acastillo/layered/remap.h"
#include "acastillo/layered/baroclinic.h"
#include "acastillo/layered/implicit_diffusion.h"

int max_mgp_i = 0;

int main()
{
  L0 = 8. [1];
  X0 = -L0/2.;
  G = 9.81 [1,-2];
  nl = 32;
  N = nl*8;
  nu = 2e-4 [2,-1];
  rho0 = 1. [0];

  rigid = true;
  TOLERANCE = 1e-4 [*];
  theta_H = 0.51;
  DT = 0.03 [0,1];
  cell_lim = mono_limit;
  lambda_b[] = {HUGE};

  run();
}

event init (i = 0)
{
  foreach() {
    double zc = zb[];
    foreach_layer() {
      h[] = 1. [1]/nl;
      zc += h[]/2.;
      double T0 = - 0.5*tanh ((x + 0.1 [1]*cos (pi*zc/(2. [1])))/0.04 [1]);
      rho[] = 1. - 0.01*T0;
      zc += h[]/2.;
    }
  }
}

event viscous_term (i++)
{
  implicit_diffusion ({rho}, nu, nu, dt, NULL, NULL, false, false,
                      (scalar){-1}, (scalar){-1}, 0., HUGE, 0., HUGE);
}

event logfile (t += 1. [0,1]; t <= 21. [0,1] + 1e-9)
{
  double rmin = HUGE, rmax = -HUGE, ke = 0.;
  foreach (reduction(min:rmin) reduction(max:rmax) reduction(+:ke))
    foreach_layer() {
      if (rho[] < rmin) rmin = rho[];
      if (rho[] > rmax) rmax = rho[];
      ke += 0.5*rho[]*h[]*(sq(u.x[]) + sq(w[]))*Delta;
    }
  if (mgp.i > max_mgp_i) max_mgp_i = mgp.i;
  fprintf (stderr, "%g %.8f %.8f %.6e %d\n", t, rmin, rmax, ke, mgp.i);
  assert (rmin >= 0.995 - 1e-6);
  assert (rmax <= 1.005 + 1e-6);
}

event density (t = 21. [0,1])
{
  foreach (serial) {
    double zc = zb[];
    foreach_layer() {
      zc += h[]/2.;
      printf ("%g %g %.8f\n", x, zc, rho[]);
      zc += h[]/2.;
    }
  }
  assert (max_mgp_i <= 40);
}

/**
## References

~~~bib
@article{berntsen2006,
  title = {Assessment of non-hydrostatic ocean models using
           laboratory scale problems},
  author = {Berntsen, Jarle and Xing, Jiuxing and Alendal, Guttorm},
  journal = {Continental Shelf Research},
  volume = {26},
  number = {12--13},
  pages = {1433--1447},
  year = {2006},
  doi = {10.1016/j.csr.2006.02.014}
}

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
~~~

## See also

* [`src/test/kh.c`](/src/test/kh.c) — upstream Boussinesq reference test.
* [`tests/lock_exchange_nb.c`](lock_exchange_nb.c) — strongly non-Boussinesq
  ($10{:}1$ density, $100{:}1$ viscosity) counterpart.
* [`baroclinic.h`](../baroclinic.h) — non-Boussinesq baroclinic hydrostatic
  pressure anomaly.
*/
