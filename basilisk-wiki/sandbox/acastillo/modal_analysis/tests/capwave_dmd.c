/**
# Capillary wave with Streaming DMD

This is the classical test case first proposed in [Popinet & Zaleski
(1999)](#popinet1999), extended with Streaming DMD ([Hemati et al.
(2014)](#hemati2014)) to extract the oscillation frequency $\omega(k)$ and
viscous damping rate $\gamma(k) = -\sigma(k)$ against
[Prosperetti (1981)](#prosperetti1981).

We use a constant-resolution grid, the Navier--Stokes solver with VOF
interface tracking (optionally coupled with levelset) and surface
tension (optionally using the integral formulation). */

#include "grid/multigrid.h"
#include "navier-stokes/centered.h"
#if CLSVOF
# include "two-phase-clsvof.h"
# include "integral.h"
# include "curvature.h"
#else
# include "vof.h"
# include "tension.h"
/**
The interface is represented by the volume fraction field *f*. */

scalar f[], * interfaces = {f};
#endif
#include "acastillo/modal_analysis/dmd.h"

/**
We make sure that the boundary conditions for the face-centered
velocity field are consistent with the centered velocity field (this
affects the advection term). */

uf.n[left]   = 0.;
uf.n[right]  = 0.;
uf.n[top]    = 0.;
uf.n[bottom] = 0.;

int mode_m = 0;
double kw = 1. [-1], omega0 = 1. [0,-1];
double t_start = 0. [0,1], t_end = 1. [0,1], dt_samp = 0.01 [0,1];
int dmd_rank = 8;
char dmd_name[64];

int main() {

  /**
  The domain is 2x2 to minimise finite-size effects. The surface
  tension is one and the viscosity is constant. */

  size (2. [1]);
  Y0 = -L0/2.;
  N = 128;
#if CLSVOF
  const scalar sigma[] = 1.;
  d.sigmaf = sigma;
  double sig0 = 1.;
#else
  f.sigma = 1.;
  double sig0 = f.sigma;
#endif
  TOLERANCE = 1e-6 [*];
  mu[] = {0.0182571749236, 0.0182571749236};

  /**
  We first loop over six individual wavenumbers ($k = \pi \dots 6\pi$),
  sampling each over $t \in [0.2\,T_0, 2.2\,T_0]$ ($\Delta t = T_0/40$). */

  for (mode_m = 1; mode_m <= 6; mode_m++) {
    kw = mode_m*2.*pi/L0;
    omega0 = sqrt (sig0*cube(kw)/2.*tanh (kw*0.5*L0));
    double period = 2.*pi/omega0;
    t_start = 0.2*period;
    t_end   = 2.2*period;
    dt_samp = period/40.;
    dmd_rank = 8;
    sprintf (dmd_name, "dmd_k%d", mode_m);
    run();
  }

  /**
  We then run a single broadband Gaussian bump (`mode_m = 0`) over
  $t \in [0.05, 1.20]$ ($\Delta t = 0.005$) to extract multiple
  wavenumbers simultaneously. */

  mode_m = 0;
  kw = 2.*pi/(1. [1]);
  omega0 = sqrt (sig0*cube(kw)/2.);
  t_start = 0.05;
  t_end   = 1.20;
  dt_samp = 0.005;
  dmd_rank = 16;
  sprintf (dmd_name, "dmd_gauss");
  run();
}

/**
The initial condition is either a small-amplitude cosine wave of constant
steepness $a k = 0.02\pi$ (`mode_m = 1..6`) or a zero-mean Gaussian bump
($a = 0.015$, $\ell = 0.15$; `mode_m = 0`). */

event init (t = 0) {
  if (mode_m > 0) {
    double a = 0.02*pi/kw;
#if CLSVOF
    foreach()
      d[] = y - a*cos (kw*x);
#else
    fraction (f, y - a*cos (kw*x));
#endif
  }
  else {
    double a = 0.015 [1], ell = 0.15 [1];
    double mean = a*ell*sqrt (pi)/L0;
#if CLSVOF
    foreach()
      d[] = y - (a*exp (-sq ((x - 0.5*L0)/ell)) - mean);
#else
    fraction (f, y - (a*exp (-sq ((x - 0.5*L0)/ell)) - mean));
#endif
  }
}

/**
By default tracers are defined at $t-\Delta t/2$. We use the *first*
keyword to move VOF advection before sampling i.e. at $t+\Delta t/2$. */

event vof (i++, first);

/**
Because standing waves pass through $\mathbf{u} = \mathbf{0}$ twice per
period ([Tu et al. (2014)](#tu2014)), we augment the velocity state with
the rescaled pressure $\tilde{p} = (k/\omega_0)\,p$. */

event sample_dmd (t = t_start; t <= t_end; t += dt_samp) {
  coord box[2] = {{0., -0.5*L0}, {L0, 0.5*L0}};
  double alpha = kw/omega0;
  scalar ps[];
  foreach()
    ps[] = alpha*p[];

  output_dmd ({u.x, u.y, ps}, file = dmd_name, box = box, n = {N, N},
              rank = dmd_rank, linear = true, vti = false);
}

event finish_dmd (t = t_end) {
  dmd_close (dmd_name);
}

/**
## Results

Dispersion relation $\omega(k)$ and viscous damping rate $\gamma(k) = -\sigma(k)$
compared against [Prosperetti (1981)](#prosperetti1981),
$$
z^4 + z^3 - z^2 - z + \left(\frac{\omega_0(k)}{\nu k^2}\right)^2 = 0,
\qquad s = \nu k^2(z^2 - 1) = -\gamma + i\omega.
$$

~~~pythonplot Capillary wave dispersion relation and viscous damping rate
import struct
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({
    "font.size": 8,
    "axes.titlesize": 9,
    "axes.labelsize": 8,
    "xtick.labelsize": 7,
    "ytick.labelsize": 7,
    "legend.fontsize": 7,
})

L0, H, nu, beta = 2.0, 1.0, 0.0182571749236, 0.25

def prosperetti_curve(kp_arr):
    k_arr = kp_arr * np.pi
    w0 = np.sqrt(k_arr**3 / 2.0 * np.tanh(k_arr * H))
    w_ex, g_ex = np.zeros_like(k_arr), np.zeros_like(k_arr)
    for idx, (k, wi) in enumerate(zip(k_arr, w0)):
        W = (wi / (nu * k**2))**2
        zs = np.roots([1.0, 4*beta, 2*(1 - 6*beta), -4*(1 - 3*beta), (1 - 4*beta) + W])
        phys = [z for z in zs if z.real > 0 and z.imag > 0]
        s = nu * k**2 * (phys[0]**2 - 1.0)
        w_ex[idx], g_ex[idx] = s.imag, -s.real
    return w0, 2.0 * nu * k_arr**2, w_ex, g_ex

# Single-mode sweep
ks_s, ws_s, gs_s = [], [], []
for m in range(1, 7):
    k = m * np.pi
    f0 = np.sqrt(k**3 / 2.0 * np.tanh(k * H)) / (2.0 * np.pi)
    d = np.loadtxt(f"dmd_k{m}_spectrum.asc")
    osc = d[(d[:, 5] > 0.3 * f0) & (d[:, 5] < 1.5 * f0)]
    best = osc[np.argmax(osc[:, 6])]
    ks_s.append(m)
    ws_s.append(2.0 * np.pi * best[5])
    gs_s.append(-best[4])

# Broadband Gaussian bump
with open("dmd_gauss.dmd", "rb") as fp:
    assert fp.read(8) == b"BSKDMDM1"
    ndim, nx, ny, nz, nf, r = struct.unpack("=6i", fp.read(24))
    fp.read(72)
    N = nx * ny * nz * nf
    fp.read(r * 16)
    sig  = np.frombuffer(fp.read(r*8), dtype=np.float64)
    freq = np.frombuffer(fp.read(r*8), dtype=np.float64)
    fp.read(r * 16)
    phi_re = np.frombuffer(fp.read(r*N*8), dtype=np.float64).reshape(r, nf, nx, ny)
    phi_im = np.frombuffer(fp.read(r*N*8), dtype=np.float64).reshape(r, nf, nx, ny)

x = np.linspace(0.0, L0, nx, endpoint=False) + L0 / (2.0 * nx)
ks_g, ws_g, gs_g = [], [], []
for j in range(r):
    if freq[j] <= 0.1 or freq[j] > 20.0:
        continue
    prof = phi_re[j, 1, :, ny // 2] + 1j * phi_im[j, 1, :, ny // 2]
    ms = np.arange(1, 20)
    cs = np.array([np.abs(np.mean(prof * np.cos(m * np.pi * x / L0))) for m in ms])
    kp = ms[np.argmax(cs)] / 2.0
    if kp <= 6.5:
        ks_g.append(kp)
        ws_g.append(2.0 * np.pi * freq[j])
        gs_g.append(-sig[j])

kp_th = np.linspace(0.5, 6.6, 250)
w0_th, g_weak, w_ex, g_ex = prosperetti_curve(kp_th)

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(8.6, 3.6))

ax1.plot(kp_th, w0_th, "--", color="0.55", lw=1.2,
         label=r"Inviscid $\omega_0(k) = \sqrt{\frac{\sigma k^3}{2\rho}\tanh(kH)}$")
ax1.plot(kp_th, w_ex, "-", color="black", lw=1.6, label="Prosperetti (1981) exact viscous")
ax1.plot(ks_s, ws_s, "o", color="tab:blue", ms=6, label="DMD (single-$k$ sweep)")
ax1.plot(ks_g, ws_g, "x", color="tab:red", ms=7, mew=1.8, label="DMD (Gaussian bump)")
ax1.set_xlabel(r"Wavenumber $k / \pi$")
ax1.set_ylabel(r"Angular frequency $\omega$ [rad/s]")
ax1.set_xlim(0.5, 6.5)
ax1.set_ylim(0, 62)
ax1.grid(True, alpha=0.3)
ax1.legend(loc="upper left")

ax2.plot(kp_th, g_weak, "--", color="0.55", lw=1.2,
         label=r"Weak-viscosity asymptote $2\nu k^2$")
ax2.plot(kp_th, g_ex, "-", color="black", lw=1.6, label="Prosperetti (1981) exact viscous")
ax2.plot(ks_s, gs_s, "o", color="tab:blue", ms=6, label="DMD (single-$k$ sweep)")
ax2.plot(ks_g, gs_g, "x", color="tab:red", ms=7, mew=1.8, label="DMD (Gaussian bump)")
ax2.set_xlabel(r"Wavenumber $k / \pi$")
ax2.set_ylabel(r"Damping rate $\gamma = -\sigma$ [s$^{-1}$]")
ax2.set_xlim(0.5, 6.5)
ax2.set_ylim(0, 14)
ax2.grid(True, alpha=0.3)
ax2.legend(loc="upper left")

plt.tight_layout()
plt.savefig("capwave_spectrum.png", dpi=200)
~~~

## See also

* [Capillary wave](/src/test/capwave.c)

## References

~~~bib
@article{hemati2014,
  title={Dynamic mode decomposition for large and streaming datasets},
  author={Hemati, Maziar S. and Williams, Matthew O. and Rowley, Clarence W.},
  journal={Physics of Fluids},
  volume={26},
  number={11},
  pages={111701},
  year={2014},
  doi={10.1063/1.4898015}
}

@article{popinet1999,
  title={A front-tracking algorithm for accurate representation of surface tension},
  author={Popinet, St\'ephane and Zaleski, St\'ephane},
  journal={International Journal for Numerical Methods in Fluids},
  volume={30},
  number={6},
  pages={775--793},
  year={1999}
}

@article{prosperetti1981,
  title={Motion of two superposed viscous fluids},
  author={Prosperetti, Andrea},
  journal={Physics of Fluids},
  volume={24},
  number={7},
  pages={1217--1223},
  year={1981},
  doi={10.1063/1.863522}
}

@article{tu2014,
  title={On dynamic mode decomposition: theory and applications},
  author={Tu, Jonathan H. and Rowley, Clarence W. and Luchtenburg, Dirk M. and Brunton, Steven L. and Kutz, J. Nathan},
  journal={Journal of Computational Dynamics},
  volume={1},
  number={2},
  pages={391--421},
  year={2014},
  doi={10.3934/jcd.2014.1.391}
}
~~~
*/
