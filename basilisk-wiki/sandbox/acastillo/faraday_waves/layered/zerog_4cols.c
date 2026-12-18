/**
# Zero-Gravity Four-Column Capillary Faraday Waves

We simulate purely capillary ($g = 0$) Faraday waves in four alternating
immiscible viscous layers (`LST`–`V20`–`LST`–`V20`) using the non-Boussinesq
multilayer solver with time-implicit coupled multi-interface surface tension
and viscous stress conditions.
*/

#include "grid/multigrid1D.h"
#include "acastillo/layered/hydro-tension.h"
#include "acastillo/layered/nh.h"
#include "acastillo/layered/remap.h"
#include "acastillo/layered/multi-phase-implicit.h"
#include "acastillo/layered/viscous_surface.h"
#include "mixing_width.h"

#ifndef NX
# define NX 128
#endif
#ifndef NL
# define NL 48
#endif

/**
## Solver & parameters

Same fluid pair and forcing as [`zerog_2cols.c`](zerog_2cols.c): LST Heavy
Liquid ($\rho_1 = 2850\text{ kg/m}^3$, $\nu_1 = 4.1\times 10^{-6}\text{ m}^2/\text{s}$)
and $20\text{ cSt}$ silicone oil ($\rho_2 = 950\text{ kg/m}^3$,
$\nu_2 = 20.0\times 10^{-6}\text{ m}^2/\text{s}$), with surface tension
$\sigma_{12} = 25\text{ mN/m}$, forced at $f = 56\text{ Hz}$ with
$a\omega = 0.1\text{ m/s}$ ($a = 0.284\text{ mm}$).

The $L^* \times L^*$ domain ($L^* = 4\lambda_F \approx 15.0\text{ mm}$) is
divided into four equal columns of thickness $H_p = 0.25\,L^* = \lambda_F$,
forming three internal interfaces (`LST/V20`, `V20/LST`, `LST/V20`). Lengths
are scaled by $L^*$, time by $T^* = 1/f$, and density by $\rho_2$. */

double Hp_0 = 0.25 [1];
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
  n_phases = 4;
  // Equalize interfacial layer counts: outer phases 1-sided, interior 2-sided.
  multi_nl[0] = nl/6;
  multi_nl[1] = nl/3;
  multi_nl[2] = nl/3;
  multi_nl[3] = nl/6;

  TOLERANCE = 1e-5 [*];
  CFL_H = HUGE;
  DT = 1. [0,1]/64.;

  // Disable gravity and the gravity-scaled breaking limiter in nh.h.
  G = 0. [1,-2];
  breaking = HUGE;

  a_par0 = (v_dim*omega_dim*sq(T_dim)/L_dim) * 1. [1,-2];
  double r_lst = rho1_dim/rho2_dim, r_oil = 1.0 [0];
  double m_lst = r_lst*(nu1_dim*T_dim/sq(L_dim)) * 1. [2,-1];
  double m_oil = r_oil*(nu2_dim*T_dim/sq(L_dim)) * 1. [2,-1];
  double sig   = (sig_dim*sq(T_dim)/(rho2_dim*cube(L_dim))) * 1. [3,-2];

  multi_rho[0] = r_lst; multi_mu[0] = m_lst; multi_sig[0] = sig;
  multi_rho[1] = r_oil; multi_mu[1] = m_oil; multi_sig[1] = sig;
  multi_rho[2] = r_lst; multi_mu[2] = m_lst; multi_sig[2] = sig;
  multi_rho[3] = r_oil; multi_mu[3] = m_oil; multi_sig[3] = 0. [3,-2];

  // Unforced top surface tension keeps the top boundary flat at G = 0.
  const scalar sig_field[] = sig;
  sigma = sig_field;

  run();
}

/**
## Initial condition

We cluster layers geometrically toward all three internal interfaces (two-sided
in the interior phases) and seed independent zero-mean random-phase
perturbations on each interface. */

static void geometric_beta_two_sided (double rmin, int l0, int nlb)
{
  assert (nlb >= 4 && nlb % 2 == 0);
  int nh = nlb/2;
  double r = 1. + 2.*(1./rmin - 1.)/(nh - 1.);
  double hmin = 0.5*(r - 1.)/(pow (r, nh) - 1.);
  for (int j = 0; j < nh; j++) {
    double w = hmin*pow (r, j);
    beta[l0 + j] = w;
    beta[l0 + nlb - 1 - j] = w;
  }
}

event init (i = 0)
{
  geometric_beta (0.35, true,  multi_l0[0], multi_nl[0]);
  geometric_beta_two_sided (0.35, multi_l0[1], multi_nl[1]);
  geometric_beta_two_sided (0.35, multi_l0[2], multi_nl[2]);
  geometric_beta (0.35, false, multi_l0[3], multi_nl[3]);

  const int nmodes = 32;
  double phi[3][32];
  for (int iface = 0; iface < 3; iface++) {
    srand (iface);
    for (int m = 0; m < nmodes; m++)
      phi[iface][m] = 2.*pi*(double)rand()/(double)RAND_MAX;
  }
  double amp = a0*sqrt (2./nmodes);

  foreach() {
    zb[] = 0.;
    double dz[3] = {0., 0., 0.};
    for (int iface = 0; iface < 3; iface++)
      for (int m = 1; m <= nmodes; m++)
        dz[iface] += amp*cos (2.*pi*m*x/L0 + phi[iface][m - 1]);

    double Hp[4];
    Hp[0] = Hp_0 + dz[0];
    Hp[1] = Hp_0 + dz[1] - dz[0];
    Hp[2] = Hp_0 + dz[2] - dz[1];
    Hp[3] = Hp_0 - dz[2];

    for (int k = 0; k < 4; k++) {
      foreach_layer_range (multi_l0[k], multi_l1[k]) {
        h[] = Hp[k]*beta[point.l];
        u.x[] = 0.;
        w[] = 0.;
      }
    }
  }
}

/**
## Parametric forcing

The harmonic body force $a_{\text{par}}(t) = a\omega^2 \sin(\omega t)$ is
applied at the midpoint $t + \Delta t/2$ across all three internal interfaces.
Because $\Delta\rho_1 = \rho_2 - \rho_1 = -\Delta\rho_0$, the middle `V20/LST`
interface is forced $\pi$-out-of-phase with the two `LST/V20` interfaces. */

event acceleration (i++)
{
  double a_par = a_par0*sin (Omega*(t + dt/2.));
  scalar z0[], z1[], z2[];
  foreach() {
    double z = zb[];
    foreach_layer_range (multi_l0[0], multi_l1[0]) z += h[];
    z0[] = z;
    foreach_layer_range (multi_l0[1], multi_l1[1]) z += h[];
    z1[] = z;
    foreach_layer_range (multi_l0[2], multi_l1[2]) z += h[];
    z2[] = z;
  }
  foreach_face() {
    double dp0 = -a_par*(multi_rho[0] - multi_rho[1])*gmetric(0)*(z0[] - z0[-1])/Delta;
    double dp1 = -a_par*(multi_rho[1] - multi_rho[2])*gmetric(0)*(z1[] - z1[-1])/Delta;
    double dp2 = -a_par*(multi_rho[2] - multi_rho[3])*gmetric(0)*(z2[] - z2[-1])/Delta;
    foreach_layer() {
      double dp = 0.;
      if (point.l < multi_l1[0]) dp += dp0;
      if (point.l < multi_l1[1]) dp += dp1;
      if (point.l < multi_l1[2]) dp += dp2;
      if (dp != 0.)
        ha.x[] += hf.x[]*dp/rho_l (point.l);
    }
  }
}

/**
## Outputs

Every $1/16$ forcing period, we log the integral mixing-layer width of each
interface from [`mixing_width.h`](mixing_width.h) and the mean kinetic energy
$E_k$ to `stdout`. */

event logfile (t += 1. [0,1]/16.; t <= tend + 1e-9)
{
  scalar z0[], z1[], z2[];
  double ke = 0.;
  foreach (reduction(+:ke)) {
    double z = zb[];
    foreach_layer_range (multi_l0[0], multi_l1[0]) z += h[];
    z0[] = z;
    foreach_layer_range (multi_l0[1], multi_l1[1]) z += h[];
    z1[] = z;
    foreach_layer_range (multi_l0[2], multi_l1[2]) z += h[];
    z2[] = z;
    foreach_layer()
      ke += 0.5*rho_l (point.l)*h[]*(sq(u.x[]) + sq(w[]))*dv();
  }
  ke /= L0;

  double L0_w = mixing_width (z0);
  double L1_w = mixing_width (z1);
  double L2_w = mixing_width (z2);
  if (pid() == 0) {
    fprintf (stdout, "%.6f %.8e %.8e %.8e %.8e %d %d\n",
             t, L0_w, L1_w, L2_w, ke, mgp.i, mg_coupled.i);
    fflush (stdout);
  }
}

/**
And we output all three interfaces at $t = \text{end}$. */

event final_interface (t = end)
{
  double * z0b = calloc (N, sizeof(double));
  double * z1b = calloc (N, sizeof(double));
  double * z2b = calloc (N, sizeof(double));
  double * eb  = calloc (N, sizeof(double));
  foreach() {
    int idx = (int) floor ((x - X0)/L0*N);
    if (idx >= 0 && idx < N) {
      double z = zb[];
      foreach_layer_range (multi_l0[0], multi_l1[0]) z += h[];
      z0b[idx] = z;
      foreach_layer_range (multi_l0[1], multi_l1[1]) z += h[];
      z1b[idx] = z;
      foreach_layer_range (multi_l0[2], multi_l1[2]) z += h[];
      z2b[idx] = z;
      eb[idx]  = eta[];
    }
  }
#if _MPI
  MPI_Allreduce (MPI_IN_PLACE, z0b, N, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce (MPI_IN_PLACE, z1b, N, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce (MPI_IN_PLACE, z2b, N, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce (MPI_IN_PLACE, eb,  N, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
#endif
  if (pid() == 0) {
    for (int idx = 0; idx < N; idx++) {
      double xc = X0 + (idx + 0.5)*L0/N;
      fprintf (stderr, "%.8e %.8e %.8e %.8e %.8e\n",
               xc, z0b[idx], z1b[idx], z2b[idx], eb[idx]);
    }
  }
  free (z0b); free (z1b); free (z2b); free (eb);
}

/**
## Results

~~~pythonplot Integral mixing-layer widths $L / a$ for all three interfaces
import numpy as np
import matplotlib.pyplot as plt

omega = 2.0 * np.pi * 56.0
kF = ((2850.0 + 950.0) * (omega / 2.0)**2 / 0.025)**(1.0 / 3.0)
L_dim = 4.0 * (2.0 * np.pi / kF)
a_disp = (0.1 / omega) / L_dim  # a / L*
d = np.loadtxt("out")
t, L0, L1, L2 = d[:, 0], d[:, 1], d[:, 2], d[:, 3]

sigma_th = 0.0825  # Kumar & Tuckerman (1994) Floquet growth rate at k_F
fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.0), sharex=True, sharey=True)
specs = [
  (L0, "b-", r"$z_0$ (LST/V20)"),
  (L1, "r-", r"$z_1$ (V20/LST)"),
  (L2, "g-", r"$z_2$ (LST/V20)"),
]
for ax, (Lk, style, label) in zip(axes, specs):
  ax.semilogy(t, Lk / a_disp, style, lw=0.9, label=label)
  m = (t >= 20) & (t <= 22)
  i0 = np.where(m)[0][np.argmax(Lk[m])]
  t_ref = np.linspace(t[i0], 72.0, 100)
  ax.semilogy(t_ref, (Lk[i0] / a_disp) * np.exp(sigma_th * (t_ref - t[i0])),
              "k--", lw=1.1, label=rf"Floquet ($\sigma T = {sigma_th:.4f}$)")
  ax.set_xlabel(r"$t / T$")
  ax.set_xlim(0, 120)
  ax.legend(frameon=False, fontsize=8, loc="lower right")
  ax.grid(True, alpha=0.3)
axes[0].set_ylabel(r"$L / a$")

fig.tight_layout()
plt.savefig("mixing_width.png", dpi=150)
~~~

~~~pythonplot Four-column stack at $t = 120\,T$ (1:1 aspect ratio)
import numpy as np
import matplotlib.pyplot as plt

p = np.loadtxt("log")
x, z0, z1, z2, eta = p[:, 0], p[:, 1], p[:, 2], p[:, 3], p[:, 4]

fig, ax = plt.subplots(figsize=(5.2, 4.8))
ax.fill_between(x, 0.0, z0, color="#6baed6", alpha=0.7, label="LST")
ax.fill_between(x, z0, z1, color="#fdae6b", alpha=0.55, label="V20 oil")
ax.fill_between(x, z1, z2, color="#6baed6", alpha=0.7)
ax.fill_between(x, z2, eta, color="#fdae6b", alpha=0.55)
for zk in (z0, z1, z2):
  ax.plot(x, zk, "k-", lw=1.1)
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

- [Two-column version](zerog_2cols.c)
- [Non-Boussinesq multilayer extensions](../../layered/readme)
*/
