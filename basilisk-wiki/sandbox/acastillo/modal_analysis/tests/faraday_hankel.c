/**
# Faraday Waves with Time-Delay (Hankel) DMD

We simulate the two-fluid viscous Faraday instability of
[Périnet, Juric & Tuckerman (2009)](#perinet2009) (Set 1) and separate its
individual temporal Floquet sidebands using Time-Delay (Hankel) Streaming DMD
([Arbabi & Mezić (2017)](#arbabi2017); [Hemati et al. (2014)](#hemati2014)).

For the lightweight stroboscopic monodromy counterpart ($\Delta t = T$,
`delays = 1`), see [faraday_dmd.c](faraday_dmd.c).
*/

#include "acastillo/grid/quadtree.h"
#include "navier-stokes/centered.h"
#include "two-phase-clsvof.h"
#include "integral.h"
#include "acastillo/modal_analysis/dmd.h"

/**
## Simulation Setup
### Dimensionless parameters

Using $[L] = \lambda_c = 13.2~ \text{mm}$, $[T] = 1/12~ \text{s}$, and
$[\rho] = \rho_1 = 1346~ \text{kg/m}^3$, gives a $1 \times 0.75$ domain, and
lower-layer depth $h_1 = 1.6/13.2 \approx 0.1212$. The dimensionless fluid and
forcing groups are:

- Density & viscosity ratios: $\rho_2/\rho_1 = 0.7051$, $\mu_2/\mu_1 = 2.778$.
- Reynolds & Weber numbers: $Re_1 = [L]^2 / (\nu_1 [T])  = 390.88$,
  $We = \rho_1 [L]^3 / (\gamma [T]^2) = 12.737$.
- Gravity & forcing: $Fr^{-2} = g[T]^2/[L] = 5.1610$,
  $\Gamma = a/g = 3.2875$ ($a \approx 1.25\,a_c$).

For these parameters, [Kumar & Tuckerman (1994)](#kumar1994) gives the
dimensionless growth rate $\sigma_{\text{KT}} T = 0.16657$. */

int maxlevel = 5;
double h1 = (1.6/13.2) [1];
double Re1 = 390.8784;
double We  = 12.7368;
double grav = 5.160985 [1,-2];
double Gamma = 3.287462;
double omega = (2.*pi) [0,-1];

u.n[bottom] = dirichlet(0.); u.t[bottom] = dirichlet(0.);
u.n[top]    = dirichlet(0.); u.t[top]    = dirichlet(0.);

int main()
{
  dimensions (nx = 4, ny = 3);
  L0 = 1. [1];
  origin (0., -h1);
  periodic (right);
  init_grid (4*(1 << (maxlevel - 2)));

  rho1 = 1. [0];
  rho2 = 949./1346.;
  mu1  = 1./Re1;
  mu2  = (20./7.2)/Re1;
  const scalar sigma[] = 1./We;
  d.sigmaf = sigma;

  TOLERANCE = 1e-4 [*];
  CFL = 0.25;
  DT = (1./64.) [0,1];

  run();
}

/**
### Initial conditions
To avoid dynamic-remeshing noise in the DMD snapshots, we refine a static band
once at $t = 0$ over the lower layer and upper Stokes layer and never remesh
during the run. The interface is initialized with a small cosine perturbation
about $y = 0$.
*/

event init (t = 0)
{
  refine (y < 0.50 - h1 && level < maxlevel - 1);
  refine (y < 0.30 - h1 && level < maxlevel);
  double a0 = (5.e-5/13.2e-3) [1];
  foreach()
    d[] = a0*cos (2.*pi*x/L0) - y;
}

/**
### External forcing
Vertical parametric forcing with dimensionless period $T = 1$. */

event acceleration (i++)
{
  face vector av = a;
  foreach_face(y)
    av.y[] -= grav*(1. + Gamma*cos (omega*t));
}

/**
### Outputs
We log the dimensionless interface amplitude $\eta(t)/\lambda_c$ and total
kinetic energy $E_k(t)$ to measure the envelope growth rate independently. */

event logfile (t = 0.; t <= 10. + 1e-9; t += 1./16.)
{
  double ke = 0., emax = -1. [1], emin = 1. [1];
  foreach (reduction(+:ke) reduction(max:emax) reduction(min:emin)) {
    ke += 0.5*rho(f[])*(sq(u.x[]) + sq(u.y[]))*dv();
    if (fabs (y) < Delta) {
      double e = d[] + y;
      if (e > emax) emax = e;
      if (e < emin) emin = e;
    }
  }
  double eta_amp = 0.5*(emax - emin);
  if (pid() == 0) {
    fprintf (stdout, "%g %.8e %.8e\n", t, eta_amp, ke);
    fflush (stdout);
  }
}

/**
## Time-Delay (Hankel) DMD

After a short transient, we stream $\{u_x, u_y\}$ over $t \in [3, 10]$ at
$\Delta t = 1/8$ with a one-period delay window (`delays = 8`, `rank = 16`). */

event sample_dmd (t = 3.; t <= 10. + 1e-9; t += 1./8.)
{
  int nx_s = 4*(1 << maxlevel), ny_s = 3*(1 << maxlevel);
  coord box[2] = {{0., -h1}, {L0, 0.75*L0 - h1}};
  output_dmd ({u.x, u.y}, file = "dmd_faraday_hankel", box = box,
              n = {nx_s, ny_s}, rank = 16, reflect = "x", linear = true,
              vti = false, delays = 8);
}

event finalize (t = end)
{
  dmd_close ("dmd_faraday_hankel");
}

/**
## Results

### Growth envelope

During the linear regime, the interface amplitude $\eta(t)/\lambda_c$ grows
exponentially at a rate closely tracking $\sigma_{\text{KT}} T = 0.1666$.

~~~pythonplot Interface amplitude growth envelope
import os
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

sigma_kt = 0.16656649

def load_dmd(path):
    with open(path, "rb") as fp:
        assert fp.read(8) == b"BSKDMDM1"
        ndim, nx, ny, nz, nf, r = struct.unpack("=6i", fp.read(24))
        n_pairs, = struct.unpack("=q", fp.read(8))
        bmin = np.frombuffer(fp.read(24), dtype=np.float64)
        bmax = np.frombuffer(fp.read(24), dtype=np.float64)
        dt, t0 = struct.unpack("=2d", fp.read(16))
        N = nf * nx * ny * nz
        mu = np.frombuffer(fp.read(8 * r), dtype=np.float64) + 1j * np.frombuffer(fp.read(8 * r), dtype=np.float64)
        sig = np.frombuffer(fp.read(8 * r), dtype=np.float64)
        freq = np.frombuffer(fp.read(8 * r), dtype=np.float64)
        amp = np.frombuffer(fp.read(8 * r), dtype=np.float64) + 1j * np.frombuffer(fp.read(8 * r), dtype=np.float64)
        phi = (
            np.frombuffer(fp.read(8 * r * N), dtype=np.float64).reshape(r, nf, nx, ny, nz)
            + 1j * np.frombuffer(fp.read(8 * r * N), dtype=np.float64).reshape(r, nf, nx, ny, nz)
        )
    return dict(mu=mu, sig=sig, freq=freq, amp=amp, phi=phi, bmin=bmin, bmax=bmax)

def velocity_psi(u, v, dx, dy):
    def cumtrapz(a, h, ax):
        out = np.zeros_like(a)
        s0, s1 = [slice(None)] * a.ndim, [slice(None)] * a.ndim
        s0[ax], s1[ax] = slice(None, -1), slice(1, None)
        out[tuple(s1)] = np.cumsum(0.5 * h * (a[tuple(s0)] + a[tuple(s1)]), axis=ax)
        return out
    psi_b = -cumtrapz(v[:, :1], dx, 0) + cumtrapz(u, dy, 1)
    psi_t = -cumtrapz(v[:, -1:], dx, 0) - cumtrapz(u[:, ::-1], dy, 1)[:, ::-1]
    psi = 0.5 * (psi_b + psi_t)
    return psi - psi.mean()

log = np.loadtxt("out")
t_tf, eta = log[:, 0], log[:, 1]
m_win = (t_tf >= 3.0) & (t_tf <= 10.0)
tw, ew = t_tf[m_win], eta[m_win]
pks = [i for i in range(1, len(ew) - 1) if ew[i] >= ew[i - 1] and ew[i] >= ew[i + 1]]
sig_env = np.polyfit(tw[pks], np.log(ew[pks]), 1)[0]
c_kt = ew[pks[0]] * np.exp(-sigma_kt * tw[pks[0]])

fig, ax = plt.subplots(figsize=(4.0, 3.0), constrained_layout=True)
ax.set_box_aspect(3.0 / 4.0)
ax.axvspan(3.0, 10.0, color="0.93", label="Sampling window")
ax.semilogy(t_tf, np.maximum(eta, 1e-5), "-", color="#2b6cb0", lw=1.2, label=r"$\eta(t)/\lambda_c$")
t_ref = np.linspace(3.0, 10.0, 100)
ax.semilogy(t_ref, c_kt * np.exp(sigma_kt * t_ref), "--", color="k", lw=1.3,
            label=rf"Theory ($\sigma T = {sigma_kt:.4f}$)")
ax.set_xlabel(r"$t / T$")
ax.set_ylabel(r"$\eta / \lambda_c$")
ax.set_xlim(0, 10)
ax.set_ylim(1e-3, 2.5e-2)
ax.set_title(rf"Interface Growth Envelope ($\sigma_\eta T = {sig_env:.4f}$)")
ax.legend(loc="lower right")

plt.savefig("faraday_hankel_envelope.png", dpi=150)
plt.close(fig)
~~~

### Floquet multipliers

Stacking one full forcing period (`delays = 8`, $q\,\Delta t = T$) makes the
spatially collinear Floquet sidebands orthogonal in delay space, recovering
$f T = 0.5, 1.5, 2.5$ ($k_1$) at $\sigma T$ and $f T = 0, 1.0$ ($2k_1$) at
$2\sigma T$, overlaid with the stroboscopic multipliers from
[faraday_dmd.c](faraday_dmd.c).

~~~pythonplot Ritz eigenvalues and Floquet growth rates
dh = load_dmd("dmd_faraday_hankel.dmd")
strob_path = "../faraday_dmd/dmd_faraday_strob.dmd"
ds = load_dmd(strob_path) if os.path.exists(strob_path) else None

def growing_pos(d):
    a = np.abs(d["amp"])
    return (d["freq"] >= -1e-9) & (d["sig"] > 0.04) & (a > 5e-3 * np.max(a))

mh = growing_pos(dh)

fig, (ax_u, ax_s) = plt.subplots(1, 2, figsize=(6.2, 2.6), constrained_layout=True)

th = np.linspace(0, 2 * np.pi, 200)
ax_u.plot(np.cos(th), np.sin(th), "k--", lw=0.8, alpha=0.5)
ax_u.scatter(dh["mu"].real, dh["mu"].imag, s=28, c="#2b6cb0", label=r"Hankel ($\Delta t = T/8,\ q = 8$)")
if ds is not None:
    ax_u.scatter(ds["mu"].real, ds["mu"].imag, s=36, marker="^", c="#c53030", label=r"Stroboscopic ($\Delta t = T,\ q = 1$)")
ax_u.set_aspect("equal")
ax_u.set_xlim(-1.55, 1.55)
ax_u.set_ylim(-1.1625, 1.1625)
ax_u.set_box_aspect(3.0 / 4.0)
ax_u.set_xlabel(r"$\mathrm{Re}(\mu)$")
ax_u.set_ylabel(r"$\mathrm{Im}(\mu)$")
ax_u.set_title("Floquet Multipliers")
ax_u.legend(loc="lower left")

ax_s.scatter([0.5, 1.5, 2.5, 0.0, 1.0],
             [sigma_kt, sigma_kt, sigma_kt, 2.0 * sigma_kt, 2.0 * sigma_kt],
             s=60, facecolors="none", edgecolors="k", lw=1.2, zorder=4, label="Theory")
ax_s.scatter(dh["freq"][mh], dh["sig"][mh], s=36, c="#2b6cb0", zorder=5, label="Hankel DMD")
if ds is not None:
    ms = growing_pos(ds)
    ax_s.scatter(ds["freq"][ms], ds["sig"][ms], s=42, marker="^", c="#c53030", zorder=6, label="Stroboscopic DMD")
ax_s.set_box_aspect(3.0 / 4.0)
ax_s.set_xlabel(r"Frequency $f T$")
ax_s.set_ylabel(r"Growth rate $\sigma T$")
ax_s.set_xlim(-0.15, 2.75)
ax_s.set_ylim(0.0, 0.40)
ax_s.set_xticks([0.0, 0.5, 1.0, 1.5, 2.0, 2.5])
ax_s.set_title("Extracted Growth Rates")
ax_s.legend(loc="lower right")

plt.savefig("faraday_hankel_spectrum.png", dpi=150)
plt.close(fig)
~~~

### Spatial modes

Streamfunction $\psi_j$ of the linear Floquet subharmonic ladder ($k_1$, growth
rate $\sigma$: fundamental $f T = 0.5$ and sidebands $f T = 1.5, 2.5$),
followed by the quadratic nonlinear harmonics ($2k_1$, growth rate $2\sigma$:
steady streaming $f T = 0$ and oscillating harmonic $f T = 1.0$).

~~~pythonplot Linear Floquet modes (fundamental and sidebands)
_, nf, nx, ny, _ = dh["phi"].shape
dx = (dh["bmax"][0] - dh["bmin"][0]) / nx
dy = (dh["bmax"][1] - dh["bmin"][1]) / ny
extent = [dh["bmin"][0], dh["bmax"][0], dh["bmin"][1], dh["bmax"][1]]

def plot_mode_row(targets, figsize):
    fig, axes = plt.subplots(1, len(targets), figsize=figsize, sharex=True, sharey=True, constrained_layout=True)
    for ax, (ft, lbl) in zip(axes, targets):
        cands = [j for j in range(len(dh["mu"])) if abs(dh["freq"][j] - ft) < 0.08 and dh["sig"][j] > 0.04]
        if not cands:
            continue
        j = max(cands, key=lambda idx: abs(dh["amp"][idx]))
        arr = dh["phi"][j].real
        psi = velocity_psi(arr[0, :, :, 0], arr[1, :, :, 0], dx, dy).T
        vm = float(np.max(np.abs(psi))) or 1.0
        ax.imshow(psi, origin="lower", extent=extent, cmap="RdBu_r", vmin=-vm, vmax=vm, aspect="equal")
        levels = np.linspace(-0.9 * vm, 0.9 * vm, 9)
        levels = levels[np.abs(levels) > 0.1 * vm]
        ax.contour(psi, levels=levels, origin="lower", extent=extent, colors="k", linewidths=0.45, alpha=0.6)
        ax.axhline(0.0, color="k", ls="--", lw=0.9)
        ax.set_title(rf"{lbl} ($f T = {dh['freq'][j]:.2f},\ \sigma T = {dh['sig'][j]:+.3f}$)")
        ax.set_xlabel(r"$x / \lambda_c$")
    axes[0].set_ylabel(r"$y / \lambda_c$")
    return fig

fig = plot_mode_row([(0.5, "Fundamental"), (1.5, "Sideband"), (2.5, "Sideband")], (7.4, 2.3))
plt.savefig("faraday_hankel_subharmonics.png", dpi=150)
plt.close(fig)
~~~

~~~pythonplot Quadratic harmonic modes (2k_1)
fig = plot_mode_row([(0.0, "Harmonic"), (1.0, "Harmonic")], (6.2, 2.7))
plt.savefig("faraday_hankel_harmonics.png", dpi=150)
plt.close(fig)
~~~

## See also

* [Stroboscopic DMD for Faraday waves](faraday_dmd.c)

# References

~~~bib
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
  doi={10.1063/1.4898015}
}

@article{kumar1994,
  title={Parametric instability of the interface between two fluids},
  author={Kumar, Krishna and Tuckerman, Laurette S.},
  journal={Journal of Fluid Mechanics},
  volume={279},
  pages={49--68},
  year={1994},
  doi={10.1017/S0022112094003812}
}

@article{perinet2009,
  title={Numerical simulation of Faraday waves},
  author={P{\'e}rinet, Nicolas and Juric, Damir and Tuckerman, Laurette S.},
  journal={Journal of Fluid Mechanics},
  volume={635},
  pages={1--26},
  year={2009},
  doi={10.1017/S0022112009007551}
}
~~~
*/
