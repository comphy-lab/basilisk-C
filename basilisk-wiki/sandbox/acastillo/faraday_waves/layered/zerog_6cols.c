/**
# Zero-Gravity Six-Column Capillary Faraday Waves

We simulate purely capillary ($g = 0$) Faraday waves in six alternating
immiscible viscous layers (`LST`–`V20`–`LST`–`V20`–`LST`–`V20`) using the
non-Boussinesq multilayer solver with time-implicit coupled multi-interface
surface tension and viscous stress conditions.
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
# define NL 80
#endif

/**
## Solver & parameters

Same fluid pair and forcing as [`zerog_2cols.c`](zerog_2cols.c) and
[`zerog_4cols.c`](zerog_4cols.c): LST Heavy Liquid
($\rho_1 = 2850\text{ kg/m}^3$, $\nu_1 = 4.1\times 10^{-6}\text{ m}^2/\text{s}$)
and $20\text{ cSt}$ silicone oil ($\rho_2 = 950\text{ kg/m}^3$,
$\nu_2 = 20.0\times 10^{-6}\text{ m}^2/\text{s}$), with surface tension
$\sigma_{12} = 25\text{ mN/m}$, forced at $f = 56\text{ Hz}$ with
$a\omega = 0.1\text{ m/s}$ ($a = 0.284\text{ mm}$).

The $L^* \times L^*$ domain ($L^* = 4\lambda_F \approx 15.0\text{ mm}$) is
divided into six equal columns of thickness $H_p = \frac{1}{6}L^* = \frac{2}{3}\lambda_F$
($k_F H_p = 4\pi/3 \approx 4.19$), forming five alternating internal interfaces.
Lengths are scaled by $L^*$, time by $T^* = 1/f$, and density by $\rho_2$. */

#define NCOLS 6
#define NIFACE (NCOLS - 1)

double Hp_0 = 1. [1]/NCOLS;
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
  n_phases = NCOLS;
  // Equalize interfacial layer counts: outer phases 1-sided (nl/10), interior 2-sided (nl/5).
  int n_outer = nl/(2*NIFACE);
  for (int k = 0; k < NCOLS; k++)
    multi_nl[k] = (k == 0 || k == NCOLS - 1) ? n_outer : 2*n_outer;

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

  for (int k = 0; k < NCOLS; k++) {
    bool is_lst = (k % 2 == 0);
    multi_rho[k] = is_lst ? r_lst : r_oil;
    multi_mu[k]  = is_lst ? m_lst : m_oil;
    multi_sig[k] = (k < NIFACE) ? sig : 0. [3,-2];
  }

  // Unforced top surface tension keeps the top boundary flat at G = 0.
  const scalar sig_field[] = sig;
  sigma = sig_field;

  run();
}

/**
## Initial condition

We cluster layers geometrically toward all five internal interfaces (two-sided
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
  geometric_beta (0.35, true, multi_l0[0], multi_nl[0]);
  for (int k = 1; k < NCOLS - 1; k++)
    geometric_beta_two_sided (0.35, multi_l0[k], multi_nl[k]);
  geometric_beta (0.35, false, multi_l0[NCOLS - 1], multi_nl[NCOLS - 1]);

  const int nmodes = 32;
  double phi[NIFACE][32];
  for (int m = 0; m < NIFACE; m++) {
    srand (m);
    for (int j = 0; j < nmodes; j++)
      phi[m][j] = 2.*pi*(double)rand()/(double)RAND_MAX;
  }
  double amp = a0*sqrt (2./nmodes);

  foreach() {
    zb[] = 0.;
    double dz[NIFACE];
    for (int m = 0; m < NIFACE; m++) {
      dz[m] = 0.;
      for (int j = 1; j <= nmodes; j++)
        dz[m] += amp*cos (2.*pi*j*x/L0 + phi[m][j - 1]);
    }

    for (int k = 0; k < NCOLS; k++) {
      double Hp = Hp_0
        + (k < NIFACE ? dz[k] : 0.)
        - (k > 0 ? dz[k - 1] : 0.);
      foreach_layer_range (multi_l0[k], multi_l1[k]) {
        h[] = Hp*beta[point.l];
        u.x[] = 0.;
        w[] = 0.;
      }
    }
  }
}

/**
## Parametric forcing

The harmonic body force $a_{\text{par}}(t) = a\omega^2 \sin(\omega t)$ is
applied at the midpoint $t + \Delta t/2$ across all five internal interfaces.
Alternating signs of $\Delta\rho_m = \rho_m - \rho_{m+1}$ drive adjacent
interfaces $\pi$-out-of-phase. */

event acceleration (i++)
{
  double a_par = a_par0*sin (Omega*(t + dt/2.));
  scalar * zl = NULL;
  for (int m = 0; m < NIFACE; m++) {
    scalar zm = new scalar;
    zl = list_append (zl, zm);
  }
  foreach() {
    double z = zb[];
    for (int m = 0; m < NIFACE; m++) {
      foreach_layer_range (multi_l0[m], multi_l1[m])
        z += h[];
      scalar zm = zl[m];
      zm[] = z;
    }
  }
  boundary (zl);

  foreach_face() {
    double dpm[NIFACE];
    for (int m = 0; m < NIFACE; m++) {
      scalar zm = zl[m];
      dpm[m] = -a_par*(multi_rho[m] - multi_rho[m + 1])*
        gmetric(0)*(zm[] - zm[-1])/Delta;
    }
    foreach_layer() {
      double dp = 0.;
      for (int m = 0; m < NIFACE; m++)
        if (point.l < multi_l1[m])
          dp += dpm[m];
      if (dp != 0.)
        ha.x[] += hf.x[]*dp/rho_l (point.l);
    }
  }
  delete (zl), free (zl);
}

/**
## Outputs

Every $1/16$ forcing period, we log the integral mixing-layer width of all five
interfaces from [`mixing_width.h`](mixing_width.h) and the mean kinetic energy
$E_k$ to `stdout`. */

event logfile (t += 1. [0,1]/16.; t <= tend + 1e-9)
{
  scalar * zl = NULL;
  for (int m = 0; m < NIFACE; m++) {
    scalar zm = new scalar;
    zl = list_append (zl, zm);
  }
  double ke = 0.;
  foreach (reduction(+:ke)) {
    double z = zb[];
    for (int m = 0; m < NIFACE; m++) {
      foreach_layer_range (multi_l0[m], multi_l1[m])
        z += h[];
      scalar zm = zl[m];
      zm[] = z;
    }
    foreach_layer()
      ke += 0.5*rho_l (point.l)*h[]*(sq(u.x[]) + sq(w[]))*dv();
  }
  ke /= L0;

  double Lw[NIFACE];
  for (int m = 0; m < NIFACE; m++)
    Lw[m] = mixing_width (zl[m]);

  if (pid() == 0) {
    fprintf (stdout, "%.6f", t);
    for (int m = 0; m < NIFACE; m++)
      fprintf (stdout, " %.8e", Lw[m]);
    fprintf (stdout, " %.8e %d %d\n", ke, mgp.i, mg_coupled.i);
    fflush (stdout);
  }
  delete (zl), free (zl);
}

/**
And we output all five interfaces at $t = \text{end}$. */

event final_interface (t = end)
{
  double * zb_all = calloc ((NIFACE + 1)*N, sizeof(double));
  foreach() {
    int idx = (int) floor ((x - X0)/L0*N);
    if (idx >= 0 && idx < N) {
      double z = zb[];
      for (int m = 0; m < NIFACE; m++) {
        foreach_layer_range (multi_l0[m], multi_l1[m])
          z += h[];
        zb_all[m*N + idx] = z;
      }
      zb_all[NIFACE*N + idx] = eta[];
    }
  }
#if _MPI
  MPI_Allreduce (MPI_IN_PLACE, zb_all, (NIFACE + 1)*N,
                 MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
#endif
  if (pid() == 0) {
    for (int idx = 0; idx < N; idx++) {
      double xc = X0 + (idx + 0.5)*L0/N;
      fprintf (stderr, "%.8e", xc);
      for (int m = 0; m <= NIFACE; m++)
        fprintf (stderr, " %.8e", zb_all[m*N + idx]);
      fprintf (stderr, "\n");
    }
  }
  free (zb_all);
}

/**
## Results

~~~pythonplot Integral mixing-layer widths $L / a$ for all five interfaces
import numpy as np
import matplotlib.pyplot as plt

omega = 2.0 * np.pi * 56.0
kF = ((2850.0 + 950.0) * (omega / 2.0)**2 / 0.025)**(1.0 / 3.0)
L_dim = 4.0 * (2.0 * np.pi / kF)
a_disp = (0.1 / omega) / L_dim  # a / L*
d = np.loadtxt("out")
t = d[:, 0]

sigma_th = 0.0825  # Kumar & Tuckerman (1994) Floquet growth rate at k_F
fig, axes = plt.subplots(2, 3, figsize=(10.5, 5.2), sharex=True, sharey=True)
axes_flat = axes.ravel()
colors = ["b-", "r-", "g-", "m-", "c-"]
types = ["LST/V20", "V20/LST", "LST/V20", "V20/LST", "LST/V20"]

for m in range(5):
  ax = axes_flat[m]
  Lm = d[:, m + 1]
  ax.semilogy(t, Lm / a_disp, colors[m], lw=0.8, label=rf"$z_{m}$ ({types[m]})")
  mask = (t >= 20) & (t <= 22)
  i0 = np.where(mask)[0][np.argmax(Lm[mask])]
  t_ref = np.linspace(t[i0], 72.0, 100)
  ax.semilogy(t_ref, (Lm[i0] / a_disp) * np.exp(sigma_th * (t_ref - t[i0])),
              "k--", lw=1.0, label=rf"Floquet ($\sigma T = {sigma_th:.4f}$)")
  ax.set_xlim(0, 120)
  ax.legend(frameon=False, fontsize=8, loc="lower right")
  ax.grid(True, alpha=0.3)

axes_flat[5].axis("off")
for ax in (axes[0, 0], axes[1, 0]):
  ax.set_ylabel(r"$L / a$")
for ax in (axes[1, 0], axes[1, 1], axes[0, 2]):
  ax.set_xlabel(r"$t / T$")
  ax.tick_params(labelbottom=True)

fig.tight_layout()
plt.savefig("mixing_width.png", dpi=150)
~~~

~~~pythonplot Six-column stack at $t = 120\,T$ (1:1 aspect ratio)
import numpy as np
import matplotlib.pyplot as plt

p = np.loadtxt("log")
x = p[:, 0]
zs = [np.zeros_like(x)] + [p[:, m + 1] for m in range(6)]

fig, ax = plt.subplots(figsize=(5.2, 4.8))
for k in range(6):
  col = "#6baed6" if k % 2 == 0 else "#fdae6b"
  alp = 0.7 if k % 2 == 0 else 0.55
  lbl = "LST" if k == 0 else ("V20 oil" if k == 1 else None)
  ax.fill_between(x, zs[k], zs[k + 1], color=col, alpha=alp, label=lbl)
for m in range(1, 6):
  ax.plot(x, zs[m], "k-", lw=1.0)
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
- [Four-column version](zerog_4cols.c)
- [Non-Boussinesq multilayer extensions](../../layered/readme)
*/
