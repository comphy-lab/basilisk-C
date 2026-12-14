/**
# 3D Multilayer Faraday Waves with Time-Delay (Hankel) DMD

We simulate 3D $(x, y, z)$ single-fluid viscous Faraday waves using the
multilayer solver with
[`acastillo/layered/viscous_surface.h`](../../layered/viscous_surface.h) and
the 30~Hz silicone-oil parameters of [Kahouadji et al. (2015)](#kahouadji2015),
then separate the 2D subharmonic square lattice and its nonlinear quadratic
superlattices using Time-Delay (Hankel) Streaming DMD
([Arbabi & Mezić (2017)](#arbabi2017); [Hemati et al. (2014)](#hemati2014)).

For the 1D multilayer counterpart, see
[faraday_layered_hankel.c](faraday_layered_hankel.c).
*/

#include "grid/multigrid.h"
#include "layered/hydro-tension.h"
#include "layered/nh.h"
#include "layered/remap.h"
#include "acastillo/layered/viscous_surface.h"
#include "acastillo/modal_analysis/dmd.h"

/**
## Simulation Setup
### Dimensionless parameters

For silicone oil in a $h = 14.5~\text{mm}$ deep layer oscillated at
$f = 30~\text{Hz}$ ([Kahouadji et al. (2015)](#kahouadji2015)):

- $\rho = 965~\text{kg/m}^3$, $\mu = 0.02~\text{Pa}\cdot\text{s}$
  ($\nu = 2.0725\times 10^{-5}~\text{m}^2/\text{s}$),
  $\gamma = 0.02~\text{N/m}$ ($\sigma/\rho = 2.0725\times 10^{-5}~\text{m}^3/\text{s}^2$).
- Critical wavenumber $k_c = 552.62~\text{m}^{-1}$
  ($\lambda_c = 11.370~\text{mm}$, $k_c h = 8.013$, deep-water regime).
- Critical threshold $a_c/g = 0.7299$ (two-fluid reference $0.733$); at
  $\Gamma = 1.00$, exact single-fluid Floquet theory gives $\sigma_F T = 0.12841$.

Using $[L] = \lambda_c$ and $[T] = 1/f$ gives a $3\times 3$ periodic domain
($L_0 = 3$) and $\omega = 2\pi$. */

double h0, g0, sig0, nu0;
double Gamma = 1.00;
double omega = 2.*pi;
double a0    = 2e-3;
double tend  = 20.;

int main()
{
  double lam_c = 11.370e-3, freq = 30., rho = 965.;
  h0   = 14.5e-3      / lam_c;
  g0   = 9.81         / (lam_c*sq(freq));
  sig0 = (0.02/rho)   / (cube(lam_c)*sq(freq));
  nu0  = (0.02/rho)   / (sq(lam_c)*freq);

  nl = 8;
  N  = 64;

  L0 = 3.;
  origin (-L0/2., -L0/2.);
  periodic (right);
  periodic (top);

  G = g0;
  nu = nu0;
  const scalar sig_field[] = sig0;
  sigma = sig_field;

  TOLERANCE = 1e-6;
  CFL_H = HUGE;
  DT = 1./64.;

  run();
}

/**
### Initial conditions

Because $k_c h = 8.01$ is in the deep-water regime, we concentrate layers near
the free surface using `geometric_beta (0.25, true)` and seed a clean
$3\times 3$ square lattice $\eta(x, y, 0) = h_0 + a_0(\cos 2\pi x + \cos 2\pi y)$
on a flat bottom (`zb = 0`). */

event init (i = 0)
{
  geometric_beta (0.25, true);

  foreach() {
    zb[] = 0.;
    double H = h0 + a0*(cos (2.*pi*x) + cos (2.*pi*y));
    foreach_block_inner()
      h[] = beta[point.l]*H;
  }
}

/**
### External forcing

In the vibrating frame, $g_{\text{eff}}(t) = g_0\bigl(1 - \Gamma\cos(\omega t)\bigr)$:
constant `G = g0` is handled implicitly by `layered/hydro.h` and the
oscillatory term is added explicitly to `ha` at the midpoint $t + \Delta t/2$. */

event acceleration (i++)
{
  double a_par = g0*Gamma*cos (omega*(t + dt/2.));
  foreach_face() {
    double ax = a_par*gmetric(0)*(eta[] - eta[-1])/Delta;
    foreach_block_inner()
      ha.x[] += hf.x[]*ax;
  }
}

/**
### Outputs

We log $\eta_{\text{rms}}(t)$, $\eta_{\max}(t)$, total kinetic energy, and
`mgp.i` every $T/8$. */

event logfile (t = 0.; t <= tend + 1e-9; t += 1./8.)
{
  double eta_rms = 0., eta_max = 0., ke = 0.;
  foreach (reduction(+:eta_rms) reduction(max:eta_max) reduction(+:ke)) {
    double e = eta[] - h0;
    eta_rms += sq(e)*dv();
    eta_max = max (eta_max, fabs (e));
    foreach_block_inner()
      ke += 0.5*h[]*(sq(u.x[]) + sq(u.y[]) + sq(w[]))*dv();
  }
  eta_rms = sqrt (eta_rms/sq(L0));
  ke /= sq(L0);
  if (pid() == 0) {
    fprintf (stdout, "%.6f %.8e %.8e %.8e %d\n", t, eta_rms, eta_max, ke, mgp.i);
    fflush (stdout);
  }
}

/**
## Time-Delay (Hankel) DMD

After the initial transient, we stream the 2D free-surface elevation
$\eta'(x, y, t) = \eta(x, y, t) - h_0$ over $t \in [4, 18]$ at $\Delta t = 1/8$
with a one-period delay window (`delays = 8`, `rank = 16`, `reflect = "xy"`). */

event sample_dmd (t = 4.; t <= 18. + 1e-9; t += 1./8.)
{
  scalar eta_p[];
  foreach()
    eta_p[] = eta[] - h0;
  output_dmd ({eta_p}, file = "dmd_layered_3d_hankel",
              rank = 16, reflect = "xy", linear = false,
              vti = false, delays = 8);
}

event finalize (t = end)
{
  dmd_close ("dmd_layered_3d_hankel");
}

/**
## Results

### Growth envelope

During the exponential growth window $t \in [4, 18]$, the rms free-surface
elevation grows at a rate closely matching single-fluid Floquet theory
($\sigma_F T = 0.1284$).

~~~pythonplot 3D free-surface growth envelope
import struct
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({
    "font.size": 8,
    "axes.titlesize": 8.5,
    "axes.labelsize": 7.5,
    "xtick.labelsize": 7,
    "ytick.labelsize": 7,
    "legend.fontsize": 7,
})

SIGMA_REF = 0.12841

def load_dmd(path):
    with open(path, "rb") as fp:
        assert fp.read(8) == b"BSKDMDM1"
        ndim, nx, ny, nz, nf, r = struct.unpack("=6i", fp.read(24))
        n_pairs, = struct.unpack("=q", fp.read(8))
        bmin = np.frombuffer(fp.read(24), dtype=np.float64)
        bmax = np.frombuffer(fp.read(24), dtype=np.float64)
        dt, t0 = struct.unpack("=2d", fp.read(16))
        N = nf * nx * ny * nz
        mu = (np.frombuffer(fp.read(8 * r), dtype=np.float64)
              + 1j * np.frombuffer(fp.read(8 * r), dtype=np.float64))
        sig = np.frombuffer(fp.read(8 * r), dtype=np.float64)
        freq = np.frombuffer(fp.read(8 * r), dtype=np.float64)
        amp = (np.frombuffer(fp.read(8 * r), dtype=np.float64)
               + 1j * np.frombuffer(fp.read(8 * r), dtype=np.float64))
        phi = (
            np.frombuffer(fp.read(8 * r * N), dtype=np.float64).reshape(r, nf, nx, ny, nz)
            + 1j * np.frombuffer(fp.read(8 * r * N), dtype=np.float64).reshape(r, nf, nx, ny, nz)
        )
    return dict(mu=mu, sig=sig, freq=freq, amp=amp, phi=phi, bmin=bmin, bmax=bmax)

log = np.loadtxt("out")
t_tf, eta = log[:, 0], log[:, 1]
m_win = (t_tf >= 4.0) & (t_tf <= 18.0)
tw, ew = t_tf[m_win], eta[m_win]
pks = [i for i in range(1, len(ew) - 1) if ew[i] >= ew[i - 1] and ew[i] >= ew[i + 1]]
sig_env = np.polyfit(tw[pks], np.log(ew[pks]), 1)[0]
c_th = ew[pks[0]] * np.exp(-SIGMA_REF * tw[pks[0]])

fig, ax = plt.subplots(figsize=(4.0, 3.0), constrained_layout=True)
ax.set_box_aspect(3.0 / 4.0)
ax.axvspan(4.0, 18.0, color="0.93", label="Sampling window")
ax.semilogy(t_tf, np.maximum(eta, 1e-6), "-", color="#2b6cb0", lw=1.2,
            label=r"$\eta_{\mathrm{rms}}(t)/\lambda_c$")
t_ref = np.linspace(4.0, 18.0, 100)
ax.semilogy(t_ref, c_th * np.exp(SIGMA_REF * t_ref), "--", color="k", lw=1.3,
            label=rf"Floquet ($\sigma_F T = {SIGMA_REF:.4f}$)")
ax.set_xlabel(r"$t / T$")
ax.set_ylabel(r"$\eta_{\mathrm{rms}} / \lambda_c$")
ax.set_xlim(0, 20)
ax.set_title(rf"3D Growth Envelope ($\sigma_\eta T = {sig_env:.4f}$)")
ax.legend(loc="lower right")
plt.savefig("faraday_layered_3d_hankel_envelope.png", dpi=150)
plt.close(fig)
~~~

### Floquet multipliers

Stacking one full forcing period (`delays = 8`, $q\,\Delta t = T$) separates
the subharmonic Floquet comb ($fT = 0.5, 1.5, 2.5$ at $\sigma T$) from the
nonlinear quadratic harmonics ($fT = 0, 1, 2$ at $2\sigma T$), and even
resolves the onset of cubic saturation ($fT = 0.5, 1.5$ at $3\sigma T$).

~~~pythonplot 3D Floquet multipliers and extracted growth rates
dh = load_dmd("dmd_layered_3d_hankel.dmd")
a = np.abs(dh["amp"])
mh = (dh["freq"] >= -1e-9) & (dh["sig"] > 0.25 * SIGMA_REF) & (a > 1e-4 * np.max(a))

fig, (ax_u, ax_s) = plt.subplots(1, 2, figsize=(6.2, 2.6), constrained_layout=True)

th = np.linspace(0, 2 * np.pi, 200)
ax_u.plot(np.cos(th), np.sin(th), "k--", lw=0.8, alpha=0.5)
ax_u.scatter(dh["mu"].real, dh["mu"].imag, s=28, c="#2b6cb0",
             label=r"3D Hankel ($\Delta t = T/8,\ q = 8$)")
ax_u.set_aspect("equal")
ax_u.set_xlim(-1.35, 1.35)
ax_u.set_ylim(-1.0125, 1.0125)
ax_u.set_box_aspect(3.0 / 4.0)
ax_u.set_xlabel(r"$\mathrm{Re}(\mu)$")
ax_u.set_ylabel(r"$\mathrm{Im}(\mu)$")
ax_u.set_title("3D Floquet Multipliers")
ax_u.legend(loc="lower left", fontsize=6.5)

ax_s.scatter([0.5, 1.5, 2.5, 3.5, 0.0, 1.0, 2.0, 3.0, 0.5, 1.5],
             [SIGMA_REF] * 4 + [2.0 * SIGMA_REF] * 4 + [3.0 * SIGMA_REF] * 2,
             s=60, facecolors="none", edgecolors="k", lw=1.2, zorder=4, label="Theory")
ax_s.scatter(dh["freq"][mh], dh["sig"][mh], s=36, c="#2b6cb0", zorder=5, label="3D Hankel DMD")
ax_s.set_box_aspect(3.0 / 4.0)
ax_s.set_xlabel(r"Frequency $f T$")
ax_s.set_ylabel(r"Growth rate $\sigma T$")
ax_s.set_xlim(-0.2, 3.8)
ax_s.set_ylim(0.0, 0.42)
ax_s.set_xticks([0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5])
ax_s.set_title("Extracted Growth Rates")
ax_s.legend(loc="lower right", fontsize=6.5)

plt.savefig("faraday_layered_3d_hankel_spectrum.png", dpi=150)
plt.close(fig)
~~~

### 2D spatial eigenmodes

The subharmonic modes ($fT = 0.5, 1.5, 2.5$) recover the fundamental
$3\times 3$ square lattice ($k_c$), while the quadratic harmonics
($fT = 0, 1, 2$) isolate the diagonal ($\sqrt{2}\,k_c$) and $2 k_c$ nonlinear
superlattices.

~~~pythonplot 2D spatial eigenmodes (subharmonics and quadratic harmonics)
fig, axes = plt.subplots(2, 3, figsize=(8.4, 5.6), sharex=True, sharey=True,
                         constrained_layout=True)
rows = [
    [(0.5, "Fundamental"), (1.5, "Sideband"), (2.5, "Sideband")],
    [(0.0, "Harmonic"),    (1.0, "Harmonic"), (2.0, "Harmonic")],
]
ext = [dh["bmin"][0], dh["bmax"][0], dh["bmin"][1], dh["bmax"][1]]
for r_idx, targets in enumerate(rows):
    for c_idx, (ft, lbl) in enumerate(targets):
        ax = axes[r_idx, c_idx]
        cands = [j for j in range(len(dh["mu"]))
                 if abs(dh["freq"][j] - ft) < 0.08 and dh["sig"][j] > 0.25 * SIGMA_REF]
        if not cands:
            ax.axis("off")
            continue
        j = max(cands, key=lambda idx: abs(dh["amp"][idx]))
        field = dh["phi"][j, 0, :, :, 0]
        idx_max = np.unravel_index(np.argmax(np.abs(field)), field.shape)
        fr = (field * np.exp(-1j * np.angle(field[idx_max]))).real.T
        vm_m = float(np.max(np.abs(fr))) or 1.0
        ax.imshow(fr, origin="lower", extent=ext, cmap="RdBu_r",
                  vmin=-vm_m, vmax=vm_m, aspect="equal")
        ax.set_title(rf"{lbl} ($f T = {dh['freq'][j]:.2f},\ \sigma T = {dh['sig'][j]:+.3f}$)")
        if r_idx == 1:
            ax.set_xlabel(r"$x / \lambda_c$")
        if c_idx == 0:
            ax.set_ylabel(r"$y / \lambda_c$")

plt.savefig("faraday_layered_3d_hankel_modes.png", dpi=150)
plt.close(fig)
~~~

## References

~~~bib
@article{kahouadji2015,
  author  = {Kahouadji, Lyes and P{\'e}rinet, Nicolas and Tuckerman, Laurette S. and Shin, Seungwon and Chergui, Jalel and Juric, Damir},
  title   = {Numerical simulation of supersquare patterns in {Faraday} waves},
  journal = {Journal of Fluid Mechanics},
  volume  = {772},
  pages   = {R2},
  year    = {2015},
  doi     = {10.1017/jfm.2015.213}
}

@article{arbabi2017,
  title={Ergodic theory, dynamic mode decomposition, and computation of spectral properties of the Koopman operator},
  author={Arbabi, Hassan and Mezi{\'c}, Igor},
  journal={SIAM Journal on Applied Dynamical Systems},
  volume={16},
  number={4},
  pages={2096--2126},
  year={2017},
  publisher={SIAM},
  doi={10.1137/17M1125236}
}

@article{hemati2014,
  title={Dynamic mode decomposition for large and streaming datasets},
  author={Hemati, Maziar S. and Williams, Matthew O. and Rowley, Clarence W.},
  journal={Physics of Fluids},
  volume={26},
  number={11},
  pages={111701},
  year={2014},
  publisher={AIP Publishing},
  doi={10.1063/1.4898015}
}
~~~
*/
