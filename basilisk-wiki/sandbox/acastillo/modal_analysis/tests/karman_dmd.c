/**
# Bénard–von Kármán Vortex Street (`Re = 100`) with Streaming DMD

DMD analysis of the 2D laminar cylinder wake at $Re = 100$ ([Bagheri
(2013)](#bagheri2013)) using Streaming DMD ([Hemati et al. (2014)](#hemati2014).
The velocity state vector $\{u_x, u_y\}$ is sampled on `[-0.5, 3.5] x [-0.5,
0.5]` (masked by `m[] = cs[] - 0.5`) with $y$-reflection symmetry such that
$$
u_x (x,-y) = +u_x(x,y),
\\
u_y (x,-y) = -u_y(x,y)
$$

Two Streaming DMD models are tracked in parallel:

1. From $t=1.5$ to $t=5.5$ captures the linearly unstable complex-conjugate Hopf
   mode ($\sigma_1 > 0$) driving exponential vortex-street growth before
   saturation.
2. From $t=8$ to $t=18$ separates the mean flow and pure shedding harmonics
   ($St_1, 2St_1, 3St_1$) onto the unit circle $|\mu_j| \approx 1$, then
   evaluates online projection and autonomous linear forecasting on `t in (18,
   25]`.

The 2D velocity modes are visualized below via the streamfunction $\psi_j$ of
their real parts.
*/

#include "acastillo/grid/quadtree.h"
#include "embed.h"
#include "navier-stokes/centered.h"
#include "acastillo/modal_analysis/dmd.h"

double Reynolds = 100.;
double D = 0.125 [1], U0 = 1. [1, -1];
int maxlevel = 6;
int minlevel = 4;
face vector muv[];

int main()
{
  dimensions (8, 1);
  L0 = 8. [1];
  origin (-0.5, -0.5);
  N = 512;
  mu = muv;
  run();
}

event properties (i++)
{
  foreach_face()
    muv.x[] = fm.x[]*D*U0/Reynolds;
}

u.n[left]  = dirichlet(U0);
p[left]    = neumann(0.);
pf[left]   = neumann(0.);

u.n[right] = neumann(0.);
p[right]   = dirichlet(0.);
pf[right]  = dirichlet(0.);

u.n[embed] = dirichlet(0.);
u.t[embed] = dirichlet(0.);

event init (t = 0)
{
  solid (cs, fs, sqrt(sq(x) + sq(y)) - D/2.);
  foreach() {
    u.x[] = cs[] ? U0 : 0.;
    // Tiny localized wake perturbation for reproducible Re = 100 Hopf onset
    u.y[] = cs[] ? 1e-3*U0*exp(-(sq(x - 4.*D) + sq(y))/sq(2.*D)) : 0.;
  }
}

event logfile (i += 100)
  fprintf (stderr, "%d %g %d %d\n", i, t, mgp.i, mgu.i);

static void sample_dmd (const char * name, int rank, bool proj)
{
  scalar m[];
  foreach()
    m[] = cs[] - 0.5;
  coord box[2] = {{-0.5, -0.5}, {3.5, 0.5}};
  output_dmd ({u.x, u.y}, file = name, box = box, n = {256, 64},
              rank = rank, linear = true, project = proj,
              reflect = "y", mask = m);
}

event fit_spinup (t = 1.5; t <= 5.5; t += 0.1)
  sample_dmd ("dmd_spinup", 5, false);

event close_spinup (t = 5.6)
  dmd_close ("dmd_spinup");

event fit_limit (t = 8.; t <= 18.; t += 0.1)
  sample_dmd ("dmd_vel", 9, false);

event eval_limit (t = 18.025; t <= 25.; t += 0.025)
  sample_dmd ("dmd_vel", 9, true);

event adapt (i++)
{
  adapt_wavelet ({cs, u}, (double[]){1e-2, 3e-2, 3e-2}, maxlevel, minlevel);
}

/**
## Results

During the early linear growth phase ($t \in [1.5, 5.5]$), Streaming DMD
isolates the unstable complex-conjugate Hopf mode ($\sigma_1 > 0$) driving the
exponential amplification of the wake perturbation.

~~~pythonplot Spin-up Hopf mode streamfunction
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

def plot_psi_stack(panels, height):
    fig, axes = plt.subplots(len(panels), 1, figsize=(7.5, height), sharex=True, constrained_layout=True)
    if len(panels) == 1:
        axes = [axes]
    for ax, (title, arr) in zip(axes, panels):
        psi = velocity_psi(arr[0, :, :, 0], arr[1, :, :, 0], dx, dy).T
        vm = float(np.max(np.abs(psi))) or 1.0
        ax.imshow(psi, origin="lower", extent=extent, cmap="RdBu_r", vmin=-vm, vmax=vm, aspect="equal")
        levels = np.linspace(-0.9 * vm, 0.9 * vm, 11)
        levels = levels[np.abs(levels) > 0.1 * vm]
        ax.contour(psi, levels=levels, origin="lower", extent=extent, colors="k", linewidths=0.45, alpha=0.55)
        ax.add_patch(plt.Circle((0.0, 0.0), 0.125 / 2.0, facecolor="k", edgecolor="k", zorder=5))
        ax.set_title(title)
        ax.set_ylabel("y")
    axes[-1].set_xlabel("x")
    return fig

D = 0.125
dl = load_dmd("dmd_vel.dmd")
ds = load_dmd("dmd_spinup.dmd")

_, nf, nx, ny, _ = dl["phi"].shape
dx = (dl["bmax"][0] - dl["bmin"][0]) / nx
dy = (dl["bmax"][1] - dl["bmin"][1]) / ny
extent = [dl["bmin"][0], dl["bmax"][0], dl["bmin"][1], dl["bmax"][1]]

pos_idx = [j for j in range(len(dl["mu"])) if dl["freq"][j] > 1e-3]
pos_idx.sort(key=lambda j: abs(dl["amp"][j]), reverse=True)
pos_idx = sorted(pos_idx[:3], key=lambda j: dl["freq"][j])
hopf_idx = max([j for j in range(len(ds["mu"])) if ds["freq"][j] > 1e-3], key=lambda j: ds["sig"][j])

fig = plot_psi_stack([
    (f"Hopf mode ($\\sigma$ = {ds['sig'][hopf_idx]:+.2f}, St = {ds['freq'][hopf_idx]*D:.3f})", ds["phi"][hopf_idx].real)
], 2.2)
plt.savefig("karman_dmd_hopf.png", dpi=140)
plt.close(fig)
~~~

On the saturated limit cycle ($t \in [8, 18]$), DMD cleanly separates the
fundamental vortex-shedding frequency $St_1$ and its higher harmonics
$2 St_1, 3 St_1$ with alternating $y$-symmetry (even streamfunction for odd
harmonics, odd streamfunction for even harmonics).

~~~pythonplot Limit-cycle DMD shedding harmonics
fig = plot_psi_stack([
    (f"DMD $f_{k + 1}$ (St = {dl['freq'][j]*D:.3f})", dl["phi"][j].real)
    for k, j in enumerate(pos_idx[:3])
], 5.6)
plt.savefig("karman_dmd_harmonics.png", dpi=140)
plt.close(fig)
~~~

The spin-up Hopf pair lies outside the unit circle ($\sigma > 0$), whereas the
limit-cycle modes sit on the unit circle ($|\mu_j| \approx 1$, $\sigma \approx 0$)
at integer multiples of $St_1$.

~~~pythonplot Ritz eigenvalues and continuous DMD spectrum
fig, (ax_u, ax_s) = plt.subplots(1, 2, figsize=(7.5, 2.8), constrained_layout=True)

th = np.linspace(0, 2 * np.pi, 200)
ax_u.plot(np.cos(th), np.sin(th), "k--", lw=0.8, alpha=0.5)
ax_u.scatter(dl["mu"].real, dl["mu"].imag, s=30, c="#2b6cb0", label="Limit cycle")
ax_u.scatter(ds["mu"].real, ds["mu"].imag, s=30, marker="^", c="#c53030", label="Spin-up")
ax_u.set_aspect("equal")
ax_u.set_xlabel(r"$\mathrm{Re}(\mu)$")
ax_u.set_ylabel(r"$\mathrm{Im}(\mu)$")
ax_u.set_title("Ritz Eigenvalues (Re = 100)")
ax_u.legend()
ax_u.grid(True, alpha=0.3)

ax_s.axhline(0.0, color="k", ls="--", lw=0.8, alpha=0.5)
ax_s.scatter(dl["freq"] * D, dl["sig"], s=30, c="#2b6cb0", label="Limit cycle")
ax_s.scatter(ds["freq"] * D, ds["sig"], s=30, marker="^", c="#c53030", label="Spin-up")
ax_s.set_xlabel(r"Strouhal number $St = f D / U_0$")
ax_s.set_ylabel(r"Growth rate $\sigma$")
ax_s.set_title("Continuous DMD Spectrum")
ax_s.set_xlim(-0.02, 0.7)
ax_s.legend()
ax_s.grid(True, alpha=0.3)

plt.savefig("karman_dmd_spectrum.png", dpi=140)
plt.close(fig)
~~~

Projecting snapshots ($t \in (18, 25]$) onto the frozen limit-cycle basis
yields a constant coefficient for the stationary mean mode ($f_0$, $St = 0$,
not shown) and clean sinusoidal oscillations in quadrature for the fundamental
($c_1$, $f_1$) and second-harmonic ($c_2$, $f_2$) modes.

~~~pythonplot Online projected DMD modal coefficients
coeffs = np.loadtxt("dmd_vel_coeffs.asc")
ts = coeffs[:, 0]

fig, ax = plt.subplots(figsize=(7.5, 2.4), constrained_layout=True)
ax.plot(ts, coeffs[:, 3], lw=1.1, label=r"$\mathrm{Re}(c_1)$ ($f_1$)")
ax.plot(ts, coeffs[:, 4], lw=1.1, label=r"$\mathrm{Im}(c_1)$ ($f_1$)")
ax.plot(ts, coeffs[:, 5], lw=1.1, label=r"$\mathrm{Re}(c_2)$ ($f_2$)")
ax.plot(ts, coeffs[:, 6], lw=1.1, label=r"$\mathrm{Im}(c_2)$ ($f_2$)")
ax.set_xlabel("t")
ax.set_ylabel("Modal amplitude")
ax.set_xlim(18, 25)
ax.set_title("Online Projected DMD Coefficients")
ax.legend(ncol=4, loc="upper right")
ax.grid(True, alpha=0.3)

plt.savefig("karman_dmd_coeffs.png", dpi=140)
plt.close(fig)
~~~

# References

~~~bib

@article{bagheri2013,
  title={Koopman-mode decomposition of the cylinder wake},
  author={Bagheri, Shervin},
  journal={Journal of Fluid Mechanics},
  volume={726},
  pages={596--623},
  year={2013},
  publisher={Cambridge University Press},
  doi={10.1017/jfm.2013.249}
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
