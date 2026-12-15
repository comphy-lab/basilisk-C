/**
# Viscous dissipation of a linear wave

This test is adapted directly from [`src/test/viscous.c`](/src/test/viscous.c),
adding [`acastillo/layered/viscous_surface.h`](../viscous_surface.h) to enforce
the linearized viscous free-surface stress and incompressibility boundary
conditions.

Using the multilayer model, we reproduce the prediction of Lamb (1932) that the
total energy of a small amplitude (linear) deep-water wave decreases like
$$
\displaystyle
E(t) = E_0 \exp(-4 \nu k^2 t)
$$
with $\nu$ the kinematic viscosity and $k$ the wavenumber.

In the stock [`src/test/viscous.c`](/src/test/viscous.c) test (free-slip top
boundary condition without normal viscous stress), the multilayer solver instead
recovers the Joseph & Wang (2004) rate
$$
\displaystyle
E(t) = E_0 \exp(-2 \nu k^2 t).
$$

With [`viscous_surface.h`](../viscous_surface.h), the numerical results closely
follow Lamb's prediction.

~~~gnuplot Evolution of the numerical and theoretical energies.
set xlabel 't/T_0'
set ylabel 'Normalised energy E/E_0'
k = 2.*pi
nu = 1./20000.
lambda = 1.
g = 1.
T0 = k*lambda/sqrt(g*k)
set xrange [0:10]
plot 'log' u ($1/T0):4 every 30 w p t 'Numerical (viscous\_surface.h)', \
     exp(-2.*nu*k**2*x*T0) w l t 'Joseph and Wang', \
     exp(-4.*nu*k**2*x*T0) w l t 'Lamb'
~~~

## References

~~~bib
@article{joseph2004,
  title={The dissipation approximation and viscous potential flow},
  author={Joseph, Daniel D and Wang, Jing},
  journal={Journal of Fluid Mechanics},
  volume={505},
  pages={365--377},
  year={2004},
  publisher={Cambridge University Press}
}
~~~

## See also

* [Original multilayer test without free-surface viscous BCs](/src/test/viscous.c)
* [Equivalent case with the Navier-Stokes solver](/src/test/viscous-ns.c)
* [`viscous_surface.h`](../viscous_surface.h)
* [`faraday_kumar_1d.c`](faraday_kumar_1d.c)
*/

#include "grid/multigrid1D.h"
#include "layered/hydro.h"
#include "layered/nh.h"
#include "layered/remap.h"
#include "layered/perfs.h"
#include "acastillo/layered/viscous_surface.h"

/**
We reuse the Stokes wave initialisation routine for simplicity. The
nonlinear Stokes terms do not matter since the amplitude is small,
although this could be checked by using a pure linear wave
solution. */

#include "test/stokes.h"

/**
The wavenumber is $k=2\pi$, the amplitude/slope $ak$ is small enough
(decreasing it has little effect on the results). The viscosity is
$\nu=1./RE$. Decreasing the viscosity (or increasing it) does not
affect the results qualitatively.

Note that we set the fluid depth to `h_ = 2` (i.e. twice the wavelength)
to be in the deep water limit. This is important to match the
theory. Further increasing the depth does not change the results. */

double k_ = 2.*pi, h_ = 2., g_ = 1., ak = 0.01;
double RE = 20000.;

/**
This is the wave period. */

#define T0  (k_*L0/sqrt(g_*k_))

int main()
{
  periodic (right);
  G = g_;
  nu = 1./RE;

  /**
  We adjust the numerical parameters for convergence. The vertical
  resolution matters, as do the convergence of the multigrid solver
  and timestep. The values below are converged i.e. increasing N, nl
  and NITERMIN or decreasing DT has little effect on the results. */

  N = 256;
  nl = 60;
  NITERMIN = 3;
  DT = 1e-2 [0,1];

  run();
}

/**
We optimise layers using a geometric distribution to better resolve
the surface, and initialize the wave height and velocity
components. */

event init (i = 0)
{
  geometric_beta (1./3., true);

  foreach() {
    zb[] = - h_;
    double H = wave(x, 0) - zb[];
    double z = zb[];
    foreach_layer() {
      h[] = H*beta[point.l];
      z += h[]/2.;
      u.x[] = u_x(x, z);
      w[] = u_y(x, z);
      z += h[]/2.;
    }
  }
}

/**
Horizontal viscous diffusion and the linearized free-surface stress and
incompressibility boundary conditions are applied automatically by
[`viscous_surface.h`](../viscous_surface.h).

We plot some free surface profiles, as a visual check. We only do 10
wave periods. This is largely sufficient to measure dissipation.

This confirms that the wave evolution matches the theoretical wave
period. The decrease in amplitude is also visible.

~~~gnuplot Evolution of the free surface profiles
set xlabel 'x'
set ylabel 'z'
set xrange [0:1]
plot 'out' w l t ''
~~~
*/

event profiles (t += T0/4.; t <= 10.*T0) {
  foreach (serial) {
    double H = zb[];
    foreach_layer()
      H += h[];
    printf ("%g %g\n", x, H);
  }
  printf ("\n\n");
}

/**
We compute and log the kinetic, potential and total (normalised)
energies. */

event logfile (i++)
{
  double ke = 0., gpe = 0.;
  foreach (reduction(+:ke) reduction(+:gpe)) {
    double zc = zb[];
    foreach_layer() {
      double norm2 = sq(w[]);
      foreach_dimension()
	norm2 += sq(u.x[]);
      ke += norm2*h[]*dv();
      gpe += (zc + h[]/2.)*h[]*dv();
      zc += h[];
    }
  }
  double Ec = ke/2., Ep = g_*(gpe + L0*sq(h_)/2.);
  double E = Ec + Ep;
  static double E0 = 0.;
  if (i == 0)
    E0 = E;
  fprintf (stderr, "%g %g %g %g\n", t, Ec, Ep, E/E0);
}
