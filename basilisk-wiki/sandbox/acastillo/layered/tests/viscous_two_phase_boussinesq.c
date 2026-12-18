/**
# Viscous dissipation of a linear interfacial wave (Boussinesq)

Using Basilisk's standard Boussinesq multilayer model
([isopycnal.h](/src/layered/isopycnal.h)), we attempt to reproduce the same
small-amplitude standing interfacial gravity wave as in
[viscous_two_phase.c](viscous_two_phase.c).

Because the Boussinesq approximation retains the density jump $\Delta\rho =
(\rho_1 - \rho_2)/\rho_2 = 1$ only in the hydrostatic buoyancy term while
keeping uniform inertia $\rho_0 = \rho_2$, it underestimates the inertia of the
lower fluid. Compared with the exact linear viscous theory of Harrison (1908)
and Prosperetti (1981) ($\omega = 1.39352$, $\gamma = 0.06178$), we get the
following figures, which show that the Boussinesq model overpredicts both the
oscillation frequency and the energy decay rate.

~~~gnuplot Evolution of the numerical and theoretical energies.
set xlabel 't/T_0'
set ylabel 'Normalised energy E/E_0'
omega = 1.3935223259
gamma = 0.0617822536
T0 = 2.*pi/omega
set xrange [0:5]
set yrange [0:1.05]
plot 'log' u ($1/T0):4 every 15 w p t 'Boussinesq', \
     exp(-2.*gamma*x*T0) w l t 'Linear theory'
~~~

~~~gnuplot Evolution of the interfacial amplitude.
set xlabel 't/T_0'
set ylabel 'Normalised amplitude {/Symbol z}/a'
omega = 1.3935223259
gamma = 0.0617822536
T0 = 2.*pi/omega
set xrange [0:5]
set yrange [-1.1:1.1]
plot 'log' u ($1/T0):5 w l t 'Boussinesq', \
     cos(omega*x*T0)*exp(-gamma*x*T0) w l dt 2 t 'Linear theory'
~~~
*/

#include "grid/multigrid1D.h"
#include "layered/hydro.h"
#include "layered/nh.h"
#include "layered/isopycnal.h"
#include "acastillo/layered/viscous_surface.h"

/**
The physical and numerical parameters are identical to
[viscous_two_phase.c](viscous_two_phase.c). Both fluids share the same
kinematic viscosity $\nu = 1/\mathrm{Re}$. */

double k_ = 2.*pi [-1], h1_ = 1. [1], h2_ = 1. [1], g_ = 1. [1,-2];
double rho1_ = 2. [0], rho2_ = 1. [0];
double amp = 1e-3 [1], amp_eta = 0. [1];
double RE = 2000. [-2,1];

/**
This is the theoretical eigenfrequency and wave period. */

double omega_ex = 1.3935223259 [0,-1];
double gamma_ex = 0.0617822536 [0,-1];

#define T0 (2.*pi/omega_ex)

int nl1 = 20;
double * drho = NULL;

/**
We cluster layers geometrically towards the internal interface $z = 0$
with the same minimum layer ratio (`rmin = 0.05`) used in
[viscous_two_phase.c](viscous_two_phase.c). */

static void set_interface_beta (double * b, int n1, int ntot, double rmin)
{
  double sum = 0., r = rmin;
  for (int l = n1 - 1; l >= 0; l--) {
    b[l] = r;
    sum += r;
    r = min (r*1.25, 1.);
  }
  for (int l = 0; l < n1; l++)
    b[l] /= sum;

  sum = 0.; r = rmin;
  for (int l = n1; l < ntot; l++) {
    b[l] = r;
    sum += r;
    r = min (r*1.25, 1.);
  }
  for (int l = n1; l < ntot; l++)
    b[l] /= sum;
}

int main()
{
  L0 = 1. [1];
  origin (0.);
  periodic (right);
  G = g_;
  nu = 1./RE;

  N = 64;
  nl = 40;
  nl1 = 20;
  TOLERANCE = 1e-10 [*];
  DT = 1e-2 [0,1];

  drho = calloc (nl, sizeof (double));
  for (int l = 0; l < nl1; l++)
    drho[l] = (rho1_ - rho2_)/rho2_;

  double c1 = 1./tanh (k_*h1_), c2 = 1./tanh (k_*h2_);
  double s2 = 1./sinh (k_*h2_);
  double g12 = (rho1_ - rho2_)/rho1_*G;
  double A = rho1_*c1*c2 + rho2_;
  double B = G*k_*(rho1_*c1 + rho2_*c2) + rho1_*g12*k_*c2;
  double C = rho1_*G*g12*sq(k_);
  double w2m = (B - sqrt (sq(B) - 4.*A*C))/(2.*A);
  amp_eta = amp*(w2m*s2)/(w2m*c2 - G*k_);

  run();
  free (drho);
}

/**
We initialize the same clustered layer distribution and standing wave
from rest. */

event init (i = 0)
{
  double b[nl];
  set_interface_beta (b, nl1, nl, 0.05);

  foreach() {
    zb[] = - h1_;
    double H1 = h1_ + amp*cos (k_*x);
    double H2 = h2_ + (amp_eta - amp)*cos (k_*x);
    foreach_layer() {
      h[] = (point.l < nl1 ? H1 : H2)*b[point.l];
      u.x[] = 0.;
      w[] = 0.;
    }
  }
}

/**
We plot some internal interface profiles, as a visual check.

~~~gnuplot Evolution of the internal interface profiles.
reset
set xlabel 'x'
set ylabel 'z'
set xrange [0:1]
plot 'out' w l t ''
~~~
*/

event profiles (t += T0/4.; t <= 5.*T0)
{
  foreach (serial) {
    double z1 = zb[];
    for (int l = 0; l < nl1; l++)
      z1 += h[0,0,l];
    printf ("%g %g\n", x, z1);
  }
  printf ("\n\n");
}

/**
We compute and log the Boussinesq mechanical energy (kinetic energy
with uniform inertial density $\rho_2$ plus gravitational potential
energy) together with the fundamental cosine mode of the internal
interface. */

event logfile (i++; t <= 5.*T0)
{
  double ke = 0., gpe = 0., z1_cos = 0.;
  foreach (reduction(+:ke) reduction(+:gpe) reduction(+:z1_cos)) {
    double zc = zb[], z1 = zb[];
    foreach_layer() {
      double r_pot = point.l < nl1 ? rho1_ : rho2_;
      double norm2 = sq(w[]);
      foreach_dimension()
        norm2 += sq(u.x[]);
      ke += rho2_*norm2*h[]*dv();
      gpe += r_pot*(zc + h[]/2.)*h[]*dv();
      if (point.l < nl1)
        z1 += h[];
      zc += h[];
    }
    z1_cos += z1*cos (k_*x)*Delta*2./L0;
  }
  double Ep0 = g_*L0*(- 0.5*rho1_*sq(h1_) + 0.5*rho2_*sq(h2_));
  double Ec = ke/2., Ep = g_*gpe - Ep0;
  double E = Ec + Ep;
  static double E0 = 0.;
  if (i == 0)
    E0 = E;
  fprintf (stderr, "%g %g %g %g %g\n", t, Ec, Ep, E/E0, z1_cos/amp);
}

/**
## References

~~~bib
@article{harrison1908,
  title={The influence of viscosity on the oscillations of superposed fluids},
  author={Harrison, W. J.},
  journal={Proceedings of the London Mathematical Society},
  volume={s2-6},
  number={1},
  pages={396--405},
  year={1908},
  doi={10.1112/plms/s2-6.1.396}
}

@article{prosperetti1981,
  title={Motion of two superposed viscous fluids},
  author={Prosperetti, Andrea},
  journal={The Physics of Fluids},
  volume={24},
  number={7},
  pages={1217--1223},
  year={1981},
  doi={10.1063/1.863522}
}
~~~

## See also

* [Equivalent case with the two-phase solver](viscous_two_phase.c)
* [Single-fluid viscous wave](/src/test/viscous.c)
*/
