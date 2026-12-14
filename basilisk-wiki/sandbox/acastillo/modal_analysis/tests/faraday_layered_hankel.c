/**
# Multilayer Faraday Waves with Time-Delay (Hankel) DMD

We simulate the single-fluid viscous Faraday instability of
[Kumar (1996, Fig. 1)](#kumar1996) using the multilayer solver with
[`acastillo/layered/viscous_surface.h`](../../layered/viscous_surface.h) and
separate its temporal Floquet sidebands using Time-Delay (Hankel) Streaming DMD
([Arbabi & Mezić (2017)](#arbabi2017); [Hemati et al. (2014)](#hemati2014)).

For the 2D two-phase CLSVOF counterpart, see
[faraday_hankel.c](faraday_hankel.c). Streaming the 1D free-surface elevation
$\eta'(x, t) = \eta(x, t) - h_0$ shrinks the DMD state vector by $384\times$
while recovering both the linear subharmonic comb and the nonlinear quadratic
harmonics.
*/

#include "grid/multigrid1D.h"
#include "layered/hydro-tension.h"
#include "layered/nh.h"
#include "layered/remap.h"
#include "acastillo/layered/viscous_surface.h"
#include "acastillo/modal_analysis/dmd.h"

/**
## Simulation Setup
### Dimensionless parameters

For glycerine--water in a $h = 2~\text{mm}$ layer oscillated at
$f = 60~\text{Hz}$ ([Kumar (1996, Fig. 1)](#kumar1996)):

- $\nu = 1.02\times 10^{-4}~\text{m}^2/\text{s}$,
  $\sigma/\rho = 5.541\times 10^{-5}~\text{m}^3/\text{s}^2$,
  $g = 9.81~\text{m}/\text{s}^2$.
- Critical wavenumber $k_c = 0.80135~\text{mm}^{-1}$
  ($\lambda_c = 7.8407~\text{mm}$, $k_c h = 1.6027$).
- Supercritical forcing $\Gamma = 1.25\,a_c/g = 17.209$, giving the exact
  Floquet subharmonic growth rate $\sigma_F T = 0.36972$.

Using $[L] = \lambda_c$ and $[T] = 1/f$ gives $L_0 = 1$ and $\omega = 2\pi$. */

double h0, g0, sig0, nu0;
double Gamma = 17.209;
double omega = 2.*pi;
double a0    = 5e-4;
double tend  = 8.;

int main()
{
  double lam_c = 7.8407e-3, freq = 60.;
  h0   = 2.0e-3   / lam_c;
  g0   = 9.81     / (lam_c*sq(freq));
  sig0 = 5.541e-5 / (cube(lam_c)*sq(freq));
  nu0  = 1.02e-4  / (sq(lam_c)*freq);

  nl = 16;
  N  = 64;

  L0 = 1.;
  origin (0.);
  periodic (right);

  G = g0;
  nu = nu0;
  const scalar sig_field[] = sig0;
  sigma = sig_field;

  TOLERANCE = 1e-8;
  CFL_H = 0.5;
  DT = 1./256.;

  run();
}

/**
### Initial conditions

We start from rest on a flat bottom (`zb = 0`) with a cosine free-surface
perturbation $\eta(x, 0) = h_0 + a_0 \cos(2\pi x/L_0)$ ($a_0 = 5\times 10^{-4}$,
nonlinear multilayer equations). */

event init (i = 0)
{
  foreach() {
    zb[] = 0.;
    double H = h0 + a0*cos (2.*pi*x/L0);
    foreach_block_inner()
      h[] = beta[point.l]*H;
  }
}

/**
### External forcing

In the vibrating frame, $g_{\text{eff}}(t) = g_0\bigl(1 - \Gamma\cos(\omega t)\bigr)$:
constant `G = g0` is handled implicitly by `layered/hydro.h` and the
oscillatory term is added explicitly at the midpoint $t + \Delta t/2$. */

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

We log the dimensionless interface amplitude $\eta_{\text{amp}}(t)/\lambda_c$
and total kinetic energy $E_k(t)$ to measure the envelope growth rate
independently. */

event logfile (t = 0.; t <= tend + 1e-9; t += 1./16.)
{
  double ke = 0., emax = -HUGE, emin = HUGE;
  foreach (reduction(+:ke) reduction(max:emax) reduction(min:emin)) {
    double e = eta[] - h0;
    if (e > emax) emax = e;
    if (e < emin) emin = e;
    foreach_block_inner()
      ke += 0.5*h[]*(sq(u.x[]) + sq(w[]))*Delta;
  }
  double eta_amp = 0.5*(emax - emin);
  if (pid() == 0) {
    fprintf (stdout, "%g %.8e %.8e\n", t, eta_amp, ke);
    fflush (stdout);
  }
}

/**
## Time-Delay (Hankel) DMD

After a short transient, we stream $\eta'(x, t) = \eta(x, t) - h_0$ over
$t \in [2, 8]$ at $\Delta t = 1/8$ with a one-period delay window
(`delays = 8`, `rank = 16`). */

event sample_dmd (t = 2.; t <= tend + 1e-9; t += 1./8.)
{
  scalar eta_p[];
  foreach()
    eta_p[] = eta[] - h0;
  output_dmd ({eta_p}, file = "dmd_layered_hankel",
              rank = 16, reflect = "x", linear = false,
              vti = false, delays = 8);
}

event finalize (t = end)
{
  dmd_close ("dmd_layered_hankel");
}

/**
## Results

### Growth envelope

During the growth window $t \in [2, 8]$, the interface amplitude
$\eta_{\text{amp}}(t)/\lambda_c$ grows exponentially at a rate closely
tracking $\sigma_F T = 0.36972$.

~~~pythonplot Interface amplitude growth envelope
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

SIGMA_KUMAR = 0.36972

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
    return dict(mu=mu, sig=sig, freq=freq, amp=amp, phi=phi, bmin=bmin, bmax=bmax, nx=nx)

log = np.loadtxt("out")
t_tf, eta = log[:, 0], log[:, 1]
m_win = (t_tf >= 2.0) & (t_tf <= 8.0)
tw, ew = t_tf[m_win], eta[m_win]
pks = [i for i in range(1, len(ew) - 1) if ew[i] >= ew[i - 1] and ew[i] >= ew[i + 1]]
sig_env = np.polyfit(tw[pks], np.log(ew[pks]), 1)[0]
c_th = ew[pks[0]] * np.exp(-SIGMA_KUMAR * tw[pks[0]])

fig, ax = plt.subplots(figsize=(4.0, 3.0), constrained_layout=True)
ax.set_box_aspect(3.0 / 4.0)
ax.axvspan(2.0, 8.0, color="0.93", label="Sampling window")
ax.semilogy(t_tf, np.maximum(eta, 1e-6), "-", color="#2b6cb0", lw=1.2,
            label=r"$\eta_{\mathrm{amp}}(t)/\lambda_c$")
t_ref = np.linspace(2.0, 8.0, 100)
ax.semilogy(t_ref, c_th * np.exp(SIGMA_KUMAR * t_ref), "--", color="k", lw=1.3,
            label=rf"Kumar (1996) ($\sigma_F T = {SIGMA_KUMAR:.4f}$)")
ax.set_xlabel(r"$t / T$")
ax.set_ylabel(r"$\eta_{\mathrm{amp}} / \lambda_c$")
ax.set_xlim(0, 8)
ax.set_ylim(1e-4, 2e-2)
ax.set_title(rf"Interface Growth Envelope ($\sigma_\eta T = {sig_env:.4f}$)")
ax.legend(loc="lower right")
plt.savefig("faraday_layered_hankel_envelope.png", dpi=150)
plt.close(fig)
~~~

### Floquet multipliers

Stacking one full forcing period (`delays = 8`, $q\,\Delta t = T$) makes the
spatially collinear Floquet sidebands orthogonal in delay space, recovering
$f T = 0.5, 1.5, 2.5, 3.5$ ($k_1$) at $\sigma_F T$ and
$f T = 0, 1, 2, 3$ ($2k_1$) at $2\sigma_F T$.

~~~pythonplot Floquet multipliers and extracted growth rates
dh = load_dmd("dmd_layered_hankel.dmd")

def growing_pos(d):
    a = np.abs(d["amp"])
    return (d["freq"] >= -1e-9) & (d["sig"] > 0.1) & (a > 1e-4 * np.max(a))

mh = growing_pos(dh)

fig, (ax_u, ax_s) = plt.subplots(1, 2, figsize=(6.2, 2.6), constrained_layout=True)

th = np.linspace(0, 2 * np.pi, 200)
ax_u.plot(np.cos(th), np.sin(th), "k--", lw=0.8, alpha=0.5)
ax_u.scatter(dh["mu"].real, dh["mu"].imag, s=28, c="#2b6cb0",
             label=r"Hankel ($\Delta t = T/8,\ q = 8$)")
ax_u.set_aspect("equal")
ax_u.set_xlim(-1.35, 1.35)
ax_u.set_ylim(-1.0125, 1.0125)
ax_u.set_box_aspect(3.0 / 4.0)
ax_u.set_xlabel(r"$\mathrm{Re}(\mu)$")
ax_u.set_ylabel(r"$\mathrm{Im}(\mu)$")
ax_u.set_title("Floquet Multipliers")
ax_u.legend(loc="lower left", fontsize=6.5)

ax_s.scatter([0.5, 1.5, 2.5, 3.5, 0.0, 1.0, 2.0, 3.0],
             [SIGMA_KUMAR] * 4 + [2.0 * SIGMA_KUMAR] * 4,
             s=60, facecolors="none", edgecolors="k", lw=1.2, zorder=4, label="Theory")
ax_s.scatter(dh["freq"][mh], dh["sig"][mh], s=36, c="#2b6cb0", zorder=5, label="Hankel DMD")
ax_s.set_box_aspect(3.0 / 4.0)
ax_s.set_xlabel(r"Frequency $f T$")
ax_s.set_ylabel(r"Growth rate $\sigma T$")
ax_s.set_xlim(-0.2, 3.8)
ax_s.set_ylim(0.0, 0.88)
ax_s.set_xticks([0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5])
ax_s.set_title("Extracted Growth Rates")
ax_s.legend(loc="lower right", fontsize=6.5)

plt.savefig("faraday_layered_hankel_spectrum.png", dpi=150)
plt.close(fig)
~~~

### Spatial mode profiles

The subharmonic sidebands share the fundamental $\cos(2\pi x/\lambda_c)$
profile, while the quadratic harmonics display the expected $\cos(4\pi x/\lambda_c)$
double-wavenumber structure.

~~~pythonplot Subharmonic spatial modes (fT = 0.5, 1.5, 2.5)
x = np.linspace(dh["bmin"][0], dh["bmax"][0], dh["nx"], endpoint=False) + 0.5 / dh["nx"]

def plot_mode_row(targets, figsize, color):
    fig, axes = plt.subplots(1, len(targets), figsize=figsize, sharex=True, sharey=True,
                             constrained_layout=True)
    for ax, (ft, lbl) in zip(axes, targets):
        cands = [j for j in range(len(dh["mu"])) if abs(dh["freq"][j] - ft) < 0.08 and dh["sig"][j] > 0.1]
        if not cands:
            continue
        j = max(cands, key=lambda idx: abs(dh["amp"][idx]))
        prof = dh["phi"][j, 0, :, 0, 0]
        prof_r = (prof * np.exp(-1j * np.angle(prof[0]))).real
        prof_r /= np.max(np.abs(prof_r)) or 1.0
        ax.axhline(0.0, color="k", ls="--", lw=0.7, alpha=0.5)
        ax.plot(x, prof_r, "-", color=color, lw=1.5)
        ax.set_ylim(-1.15, 1.15)
        ax.set_xlim(0.0, 1.0)
        ax.set_title(rf"{lbl} ($f T = {dh['freq'][j]:.2f},\ \sigma T = {dh['sig'][j]:+.3f}$)")
        ax.set_xlabel(r"$x / \lambda_c$")
    axes[0].set_ylabel(r"$\mathrm{Re}\,\hat{\eta}_j(x)$")
    return fig

fig = plot_mode_row([(0.5, "Fundamental"), (1.5, "Sideband"), (2.5, "Sideband")],
                    (7.4, 2.2), "#2b6cb0")
plt.savefig("faraday_layered_hankel_subharmonics.png", dpi=150)
plt.close(fig)
~~~

~~~pythonplot Quadratic harmonic spatial modes (fT = 0.0, 1.0)
fig = plot_mode_row([(0.0, "Harmonic"), (1.0, "Harmonic")],
                    (5.2, 2.2), "#c53030")
plt.savefig("faraday_layered_hankel_harmonics.png", dpi=150)
plt.close(fig)
~~~

## References

~~~bib
@article{kumar1996,
  author  = {Kumar, Krishna},
  title   = {Linear theory of {Faraday} instability in viscous liquids},
  journal = {Proceedings of the Royal Society of London. Series A: Mathematical, Physical and Engineering Sciences},
  volume  = {452},
  number  = {1948},
  pages   = {1113--1126},
  year    = {1996},
  doi     = {10.1098/rspa.1996.0056}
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
