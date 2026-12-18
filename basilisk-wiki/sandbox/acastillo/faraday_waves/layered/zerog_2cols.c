/**
# Zero-Gravity Two-Column Capillary Faraday Waves

We simulate purely capillary ($g = 0$) Faraday waves at the interface between
two immiscible viscous fluids using the non-Boussinesq multilayer solver with
time-implicit internal surface tension and viscous stress conditions.
*/

#include "grid/multigrid1D.h"
#include "acastillo/layered/hydro-tension.h"
#include "acastillo/layered/nh.h"
#include "acastillo/layered/remap.h"
#include "acastillo/layered/two-phase-implicit.h"
#include "acastillo/layered/viscous_surface.h"
#include "mixing_width.h"

#ifndef NX
# define NX 128
#endif
#ifndef NL
# define NL 32
#endif
#ifndef RMIN
# define RMIN 0.35
#endif

/**
## Solver & parameters

We consider LST Heavy Liquid ($\rho_1 = 2850\text{ kg/m}^3$, $\nu_1 = 4.1\times
10^{-6}\text{ m}^2/\text{s}$) and $20\text{ cSt}$ silicone oil ($\rho_2 =
950\text{ kg/m}^3$, $\nu_2 = 20.0\times 10^{-6}\text{ m}^2/\text{s}$), with
surface tension $\sigma_{12} = 25\text{ mN/m}$. The system is forced at $f =
56\text{ Hz}$ with vibrational velocity $a\omega = 0.1\text{ m/s}$ ($a =
0.284\text{ mm}$).

The domain spans four subharmonic capillary wavelengths,
$L^* = 4\lambda_F \approx 15.0\text{ mm}$ with
$$\lambda_F = 2\pi\bigl[\sigma_{12}/((\rho_1 + \rho_2)(\omega/2)^2)\bigr]^{1/3}
\approx 3.75\text{ mm}$$
Lengths are nondimensionalized by $L^*$, time by the forcing period $T^* = 1/f$,
and density by $\rho_2$. */

double H1_0 = 0.5 [1], H2_0 = 0.5 [1];
double Omega = 2.*pi [0,-1];
double a_par0 = 0. [1,-2];
double a0 = 1e-4 [1];                 // ~1.5 um initial noise
double tend = 120. [0,1];             // 120 forcing periods

int main()
{
  const double f_dim     = 56.0 [0];   // forcing frequency [Hz]
  const double T_dim     = 1./f_dim;   // forcing period [s]
  const double omega_dim = 2.*pi*f_dim;
  const double v_dim     = 0.1 [0];    // velocity amplitude a*omega [m/s]
  const double rho1_dim  = 2850.0 [0]; // LST density [kg/m^3]
  const double rho2_dim  = 950.0 [0];  // V20 density [kg/m^3]
  const double nu1_dim   = 4.1e-6 [0]; // LST kinematic viscosity [m^2/s]
  const double nu2_dim   = 20.0e-6 [0];// V20 kinematic viscosity [m^2/s]
  const double sig_dim   = 0.025 [0];  // interfacial tension [N/m]
  const double kF_dim    = cbrt ((rho1_dim + rho2_dim)*sq(omega_dim/2.)/sig_dim);
  const double L_dim     = 4.*(2.*pi/kF_dim); // 4 Faraday wavelengths (~15.0 mm)

  L0 = 1. [1];
  origin (0.);
  periodic (right);

  N = NX;
  nl = NL;
  nl1 = nl/2;
  TOLERANCE = 1e-5 [*];
  CFL_H = HUGE;
  DT = 1. [0,1]/64.;

  // Disable gravity and the gravity-scaled breaking limiter in nh.h.
  G = 0. [1,-2];
  breaking = HUGE;

  a_par0  = (v_dim*omega_dim*sq(T_dim)/L_dim) * 1. [1,-2];
  rho1    = rho1_dim/rho2_dim;
  rho2    = 1.0 [0];
  mu1     = rho1*(nu1_dim*T_dim/sq(L_dim)) * 1. [2,-1];
  mu2     = rho2*(nu2_dim*T_dim/sq(L_dim)) * 1. [2,-1];
  sigma12 = (sig_dim*sq(T_dim)/(rho2_dim*cube(L_dim))) * 1. [3,-2];

  // Unforced top surface tension keeps the top boundary flat at G = 0.
  const scalar sig_field[] = sigma12;
  sigma = sig_field;

  run();
}

/**
## Initial condition

We cluster layers geometrically toward the internal interface to resolve the
Stokes boundary layers and use a zero-mean random-phase perturbation. */

event init (i = 0)
{
  geometric_beta_interface (RMIN, RMIN);

  const int nmodes = 32;
  double phi[32];
  srand (0);
  for (int m = 0; m < nmodes; m++)
    phi[m] = 2.*pi*(double)rand()/(double)RAND_MAX;
  double amp = a0*sqrt (2./nmodes);

  foreach() {
    zb[] = 0.;
    double dz = 0.;
    for (int m = 1; m <= nmodes; m++)
      dz += amp*cos (2.*pi*m*x/L0 + phi[m - 1]);
    double H1 = H1_0 + dz;
    double H2 = H2_0 - dz;
    foreach_layer() {
      h[] = (point.l < nl1 ? H1 : H2)*beta[point.l];
      u.x[] = 0.;
      w[] = 0.;
    }
  }
}

/**
## Parametric forcing

The harmonic body force $a_{\text{par}}(t) = a\omega^2 \sin(\omega t)$ is
applied at the midpoint $t + \Delta t/2$ to the internal-interface pressure
jump $(\rho_1 - \rho_2)\,a_{\text{par}}(t)\,\partial_x z_{\text{int}}$. */

event acceleration (i++)
{
  double a_par = a_par0*sin (Omega*(t + dt/2.));
  scalar zint[];
  foreach() {
    double H1 = 0.;
    foreach_layer_range (0, nl1)
      H1 += h[];
    zint[] = zb[] + H1;
  }
  foreach_face() {
    double ax_int =
      -a_par*(rho1 - rho2)/rho1*gmetric(0)*(zint[] - zint[-1])/Delta;
    foreach_layer_range (0, nl1)
      ha.x[] += hf.x[]*ax_int;
  }
}

/**
## Outputs

Every $1/16$ forcing period, we log the integral mixing-layer width $L$ from
[`mixing_width.h`](mixing_width.h) and the mean kinetic energy $E_k$ to
`stdout`. */

event logfile (t += 1. [0,1]/16.; t <= tend + 1e-9)
{
  scalar zint[];
  double ke = 0.;
  foreach (reduction(+:ke)) {
    double H1 = 0.;
    foreach_layer() {
      if (point.l < nl1)
        H1 += h[];
      ke += 0.5*rho_l (point.l)*h[]*(sq(u.x[]) + sq(w[]))*dv();
    }
    zint[] = zb[] + H1;
  }
  ke /= L0;

  double L = mixing_width (zint);
  if (pid() == 0) {
    fprintf (stdout, "%.6f %.8e %.8e %d %d\n", t, L, ke, mgp.i, mg_coupled.i);
    fflush (stdout);
  }
}

/** 
And we output the interface
*/
event final_interface (t = end)
{
  double * zbuf = calloc (N, sizeof(double));
  double * ebuf = calloc (N, sizeof(double));
  foreach() {
    int idx = (int) floor ((x - X0)/L0*N);
    if (idx >= 0 && idx < N) {
      double H1 = 0.;
      foreach_layer_range (0, nl1)
        H1 += h[];
      zbuf[idx] = zb[] + H1;
      ebuf[idx] = eta[];
    }
  }
#if _MPI
  MPI_Allreduce (MPI_IN_PLACE, zbuf, N, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce (MPI_IN_PLACE, ebuf, N, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
#endif
  if (pid() == 0) {
    for (int idx = 0; idx < N; idx++) {
      double xc = X0 + (idx + 0.5)*L0/N;
      fprintf (stderr, "%.8e %.8e %.8e\n", xc, zbuf[idx], ebuf[idx]);
    }
  }
  free (zbuf);
  free (ebuf);
}

/**
## Results

~~~pythonplot Integral mixing-layer width $L / a$
import numpy as np
import matplotlib.pyplot as plt

omega = 2.0 * np.pi * 56.0
kF = ((2850.0 + 950.0) * (omega / 2.0)**2 / 0.025)**(1.0 / 3.0)
L_dim = 4.0 * (2.0 * np.pi / kF)
a_disp = (0.1 / omega) / L_dim  # a / L*
d = np.loadtxt("out")
t, L = d[:, 0], d[:, 1]

fig, ax = plt.subplots(figsize=(4.8, 3.6))
ax.semilogy(t, L / a_disp, "b-", lw=1.0, label=r"$L / a$")
sigma_th = 0.0825  # Kumar & Tuckerman (1994) Floquet growth rate at k_F
m = (t >= 20) & (t <= 22)
i0 = np.where(m)[0][np.argmax(L[m])]
t_ref = np.linspace(t[i0], 72.0, 100)
ax.semilogy(t_ref, (L[i0] / a_disp) * np.exp(sigma_th * (t_ref - t[i0])),
            "k--", lw=1.2, label=rf"Floquet ($\sigma T = {sigma_th:.4f}$)")
ax.set_xlabel(r"$t / T$")
ax.set_ylabel(r"$L / a$")
ax.set_xlim(0, 120)
ax.legend(frameon=False, fontsize=8, loc="lower right")
ax.grid(True, alpha=0.3)

fig.tight_layout()
plt.savefig("mixing_width.png", dpi=150)
~~~

~~~pythonplot Interface elevation at $t = 120\,T$ (1:1 aspect ratio)
import numpy as np
import matplotlib.pyplot as plt

p = np.loadtxt("log")
x, zint, eta = p[:, 0], p[:, 1], p[:, 2]

fig, ax = plt.subplots(figsize=(5.2, 4.8))
ax.fill_between(x, 0.0, zint, color="#6baed6", alpha=0.7, label="LST")
ax.fill_between(x, zint, eta, color="#fdae6b", alpha=0.55, label="V20 oil")
ax.plot(x, zint, "k-", lw=1.2)
ax.set_xlim(0.0, 1.0)
ax.set_ylim(0.0, 1.0)
ax.set_aspect("equal")
ax.set_xlabel(r"$x / L^*$")
ax.set_ylabel(r"$z / L^*$")
ax.legend(frameon=False, loc="upper right", fontsize=9)

fig.tight_layout()
plt.savefig("interface.png", dpi=150)
~~~

## See also

- [Two-fluid Faraday benchmark (Kumar & Tuckerman, 1994)](../../layered/tests/kt94_faraday.c)
- [Non-Boussinesq multilayer extensions](../../layered/readme)
*/
