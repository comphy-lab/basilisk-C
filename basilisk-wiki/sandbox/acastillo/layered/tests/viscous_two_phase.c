/**
# Viscous dissipation of a linear interfacial wave

Using a two-fluid multilayer model, we reproduce the linear viscous
prediction of Harrison (1908) and Prosperetti (1981) for a
small-amplitude standing gravity wave at the interface between two
deep viscous fluids of densities $\rho_1 = 2$, $\rho_2 = 1$ (Atwood
number $A = (\rho_1 - \rho_2)/(\rho_1 + \rho_2) = 1/3$) and identical
kinematic viscosity $\nu_1 = \nu_2 = \nu = 1/\mathrm{Re}$.

In the linear regime, the complex eigenfrequency
$s = -\gamma + i\omega$ (here $\omega = 1.39352$, $\gamma = 0.06178$)
predicts that the total energy should decrease like
$$
E(t) = E_0 \exp(-2 \gamma t)
$$
while the fundamental Fourier mode of the internal interface evolves as
$$
\hat{\zeta}(t) = a \cos(\omega t) \exp(-\gamma t).
$$

We get the following figures, which show good agreement between the
two-phase multilayer solver and exact linear theory for both the
energy decay and the oscillation frequency.

~~~gnuplot Evolution of the numerical and theoretical energies.
set xlabel 't/T_0'
set ylabel 'Normalised energy E/E_0'
omega = 1.3935223259
gamma = 0.0617822536
T0 = 2.*pi/omega
set xrange [0:5]
set yrange [0:1.05]
plot 'log' u ($1/T0):4 every 15 w p t 'Numerical', \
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
plot 'log' u ($1/T0):5 w l t 'Numerical', \
     cos(omega*x*T0)*exp(-gamma*x*T0) w l dt 2 t 'Linear theory'
~~~
*/

#include "grid/multigrid1D.h"
#include "acastillo/layered/hydro.h"
#include "acastillo/layered/nh.h"
#include "acastillo/layered/remap.h"
#include "acastillo/layered/two-phase.h"
#include "acastillo/layered/viscous_surface.h"
#include "acastillo/layered/implicit_diffusion.h"

/**
The wavenumber is $k = 2\pi$, the amplitude $a$ is small enough to
stay in the linear regime, and the kinematic viscosity is
$\nu = 1/\mathrm{Re}$ in both fluids ($\mu_1 = \rho_1 \nu$,
$\mu_2 = \rho_2 \nu$). Both depths are set to $h_1 = h_2 = 1$ (one
wavelength) to be in the deep-water limit ($k h_i = 2\pi \gg 1$). */

double k_ = 2.*pi [-1], h1_ = 1. [1], h2_ = 1. [1], g_ = 1. [1,-2];
double amp = 1e-3 [1], amp_eta = 0. [1];
double RE = 2000. [-2,1];

/**
This is the theoretical eigenfrequency and wave period. */

double omega_ex = 1.3935223259 [0,-1];
double gamma_ex = 0.0617822536 [0,-1];

#define T0 (2.*pi/omega_ex)

int main()
{
  L0 = 1. [1];
  origin (0.);
  periodic (right);
  G = g_;
  rho1 = 2. [0];
  rho2 = 1. [0];
  mu1 = rho1/RE;
  mu2 = rho2/RE;

  /**
  We adjust the numerical parameters for convergence. The vertical
  resolution near the internal interface is important to resolve the
  interfacial Stokes boundary layer $\delta = \sqrt{2\nu/\omega}$. */

  N = 64;
  nl = 40;
  nl1 = 20;
  TOLERANCE = 1e-10 [*];
  DT = 1e-2 [0,1];

  /**
  We match the small free-surface elevation `amp_eta` to the inviscid
  baroclinic eigenvector so that the barotropic mode is not excited. */

  double c1 = 1./tanh (k_*h1_), c2 = 1./tanh (k_*h2_);
  double s2 = 1./sinh (k_*h2_);
  double g12 = (rho1 - rho2)/rho1*G;
  double A = rho1*c1*c2 + rho2;
  double B = G*k_*(rho1*c1 + rho2*c2) + rho1*g12*k_*c2;
  double C = rho1*G*g12*sq(k_);
  double w2m = (B - sqrt (sq(B) - 4.*A*C))/(2.*A);
  amp_eta = amp*(w2m*s2)/(w2m*c2 - G*k_);

  run();
}

/**
We optimise layers using a geometric distribution clustered towards
the internal interface $z = 0$, and initialize a standing wave from
rest. */

event init (i = 0)
{
  geometric_beta_interface (0.05, 0.05);

  foreach() {
    zb[] = - h1_;
    double H1 = h1_ + amp*cos (k_*x);
    double H2 = h2_ + (amp_eta - amp)*cos (k_*x);
    foreach_layer() {
      h[] = (point.l < nl1 ? H1 : H2)*beta[point.l];
      u.x[] = 0.;
      w[] = 0.;
    }
  }
}

/**
We plot some internal interface profiles, as a visual check. We only
do 5 wave periods, which is sufficient to measure both frequency and
dissipation.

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
    foreach_layer_range (0, nl1)
      z1 += h[];
    printf ("%g %g\n", x, z1);
  }
  printf ("\n\n");
}

/**
We compute and log the kinetic, potential and total (normalised)
energies together with the fundamental cosine mode of the internal
interface. */

double prev2_t = 0. [0,1], prev1_t = 0. [0,1];
double prev2_v = 0. [1],   prev1_v = 0. [1];
int n_ext = 0;
double t_ext[16], v_ext[16];

event logfile (i++; t <= 5.*T0)
{
  double ke = 0., gpe = 0., z1_cos = 0.;
  foreach (reduction(+:ke) reduction(+:gpe) reduction(+:z1_cos)) {
    double zc = zb[], z1 = zb[];
    foreach_layer() {
      double r = cell_rho (rho);
      double norm2 = sq(w[]);
      foreach_dimension()
        norm2 += sq(u.x[]);
      ke += r*norm2*h[]*dv();
      gpe += r*(zc + h[]/2.)*h[]*dv();
      if (point.l < nl1)
        z1 += h[];
      zc += h[];
    }
    z1_cos += z1*cos (k_*x)*Delta*2./L0;
  }
  double Ep0 = g_*L0*(- 0.5*rho1*sq(h1_) + 0.5*rho2*sq(h2_));
  double Ec = ke/2., Ep = g_*gpe - Ep0;
  double E = Ec + Ep;
  static double E0 = 0.;
  if (i == 0)
    E0 = E;
  fprintf (stderr, "%g %g %g %g %g\n", t, Ec, Ep, E/E0, z1_cos/amp);

  if (i >= 2 && n_ext < 16) {
    if ((prev1_v > prev2_v && prev1_v >= z1_cos) ||
        (prev1_v < prev2_v && prev1_v <= z1_cos)) {
      double denom = prev2_v - 2.*prev1_v + z1_cos;
      double delta = denom != 0. ? 0.5*(prev2_v - z1_cos)/denom : 0.;
      t_ext[n_ext] = prev1_t + delta*(t - prev1_t);
      v_ext[n_ext] = prev1_v - 0.25*(prev2_v - z1_cos)*delta;
      n_ext++;
    }
  }
  prev2_t = prev1_t; prev2_v = prev1_v;
  prev1_t = t;       prev1_v = z1_cos;
}

event check (t = end)
{
  if (n_ext >= 4) {
    double T_half = (t_ext[3] - t_ext[1])/2.;
    double omega_num = pi/T_half;
    double gamma_num = - log (fabs (v_ext[3]/v_ext[1]))/(2.*T_half);
    assert (fabs (omega_num - omega_ex)/omega_ex < 0.01);
    assert (fabs (gamma_num - gamma_ex)/gamma_ex < 0.05);
  }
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

* [Equivalent case with the Boussinesq solver](viscous_two_phase_boussinesq.c)
* [Single-fluid viscous wave](/src/test/viscous.c)
*/
