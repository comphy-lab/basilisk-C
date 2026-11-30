/**
# Bénard–von Kármán Vortex Street (`Re = 100`) with Streaming POD

POD analysis of the 2D laminar cylinder wake at $Re = 100$
([Noack et al. (2003)](#noack2003)).
The velocity state vector $\{u_x, u_y\}$ is sampled on `[-0.5, 3.5] x [-0.5, 0.5]`
(masked by `m[] = cs[] - 0.5`) so the POD eigenvalues measure modal kinetic
energy. We apply $y$-reflection symmetry such that 
$$
u_x (x,-y) = +u_x(x,y),
\\
u_y (x,-y) = -u_y(x,y)
$$

Following [Noack et al. (2003)](#noack2003), the 2D velocity modes
$(\phi_{u,j}, \phi_{v,j})$ are visualized below via their streamfunction
$\psi_j$.
*/

#include "acastillo/grid/quadtree.h"
#include "embed.h"
#include "navier-stokes/centered.h"
#include "acastillo/modal_analysis/pod.h"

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

static void sample_pod (bool proj)
{
  scalar m[];
  foreach()
    m[] = cs[] - 0.5;
  coord box[2] = {{-0.5, -0.5}, {3.5, 0.5}};
  output_pod ({u.x, u.y}, file = "pod_vel", box = box, n = {256, 64},
              n_components = 25, batch_size = 25, linear = true,
              project = proj, reflect = "y", mask = m);
}

event fit_pod (t = 8.; t <= 18.; t += 0.1)
  sample_pod (false);

event project_pod (t = 18.025; t <= 25.; t += 0.025)
  sample_pod (true);

event adapt (i++)
{
  adapt_wavelet ({cs, u}, (double[]){1e-2, 3e-2, 3e-2}, maxlevel, minlevel);
}

/**
## Results

The time-averaged mean flow (below) is strictly symmetric across $y = 0$ by
construction of the $y$-reflection augmentation.

~~~pythonplot Time-averaged mean flow streamfunction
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

def load_pod(path):
    with open(path, "rb") as fp:
        assert fp.read(8) == b"BSKPODM1"
        ndim, nx, ny, nz, nf, k = struct.unpack("=6i", fp.read(24))
        fp.read(8)  # n_seen
        bmin = np.frombuffer(fp.read(24), dtype=np.float64)
        bmax = np.frombuffer(fp.read(24), dtype=np.float64)
        fp.read(8)  # total_ss
        nlen, = struct.unpack("=i", fp.read(4))
        fp.read(nlen)
        N = nf * nx * ny * nz
        mean = np.frombuffer(fp.read(8 * N), dtype=np.float64).reshape(nf, nx, ny, nz)
        S = np.frombuffer(fp.read(8 * k), dtype=np.float64)
        ev = np.frombuffer(fp.read(8 * k), dtype=np.float64)
        evr = np.frombuffer(fp.read(8 * k), dtype=np.float64)
        V = np.frombuffer(fp.read(8 * k * N), dtype=np.float64).reshape(k, nf, nx, ny, nz)
    return dict(mean=mean, V=V, S=S, ev=ev, evr=evr, bmin=bmin, bmax=bmax)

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

d = load_pod("pod_vel.pod")
nf, nx, ny, _ = d["mean"].shape
dx = (d["bmax"][0] - d["bmin"][0]) / nx
dy = (d["bmax"][1] - d["bmin"][1]) / ny
extent = [d["bmin"][0], d["bmax"][0], d["bmin"][1], d["bmax"][1]]

fig = plot_psi_stack([(r"Mean ($\psi$)", d["mean"])], 2.2)
plt.savefig("karman_pod_mean.png", dpi=140)
plt.close(fig)
~~~

Modes 1 and 2 capture ~96.5% of the fluctuation kinetic energy and form a pair
describing the primary von Kármán vortex street (odd velocity / even
streamfunction in $y$).

~~~pythonplot Fundamental shedding POD pair (Modes 1 and 2)
fig = plot_psi_stack([
    (f"Mode {j + 1} ({100.0 * d['evr'][j]:.1f}%)", d["V"][j]) for j in (0, 1)
], 3.9)
plt.savefig("karman_pod_pair1.png", dpi=140)
plt.close(fig)
~~~

Modes 3 and 4 (~2.1% combined energy) form the second pair (even velocity / odd
streamfunction in $y$), concentrated in the near wake.

~~~pythonplot Second-harmonic POD pair (Modes 3 and 4)
fig = plot_psi_stack([
    (f"Mode {j + 1} ({100.0 * d['evr'][j]:.1f}%)", d["V"][j]) for j in (2, 3)
], 3.9)
plt.savefig("karman_pod_pair2.png", dpi=140)
plt.close(fig)
~~~

The POD eigenvalue spectrum decays in harmonic pairs over nearly five orders of
magnitude, with the leading modes capturing almost all of the fluctuation
kinetic energy.

~~~pythonplot POD eigenvalue spectrum and cumulative kinetic energy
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

spec = np.loadtxt("pod_vel_spectrum.asc")
idx = spec[:, 0] + 1

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.5, 2.8), constrained_layout=True)
ax1.semilogy(idx, np.maximum(spec[:, 2], 1e-30), "o-", color="#2b6cb0", lw=1.4, ms=3.5)
ax1.set_xlabel("POD mode index")
ax1.set_ylabel(r"Eigenvalue $\lambda_j$")
ax1.set_title("POD Eigenvalue Spectrum (Re = 100)")
ax1.grid(True, which="both", alpha=0.3)

ax2.plot(idx, 100.0 * spec[:, 4], "o-", color="#c53030", lw=1.4, ms=3.5)
ax2.set_xlabel("Number of modes")
ax2.set_ylabel("Cumulative energy (%)")
ax2.set_ylim(0, 105)
ax2.set_title(f"Cumulative Kinetic Energy ({100.0 * spec[-1, 4]:.2f}%)")
ax2.grid(True, alpha=0.3)

plt.savefig("karman_pod_spectrum.png", dpi=140)
plt.close(fig)
~~~

Projecting snapshots ($t \in (18, 25]$) onto the frozen basis recovers clean
sinusoidal limit-cycle oscillations at the fundamental shedding frequency ($a_1,
a_2$) and its second harmonic ($a_3, a_4$).

~~~pythonplot Online projected POD modal coefficients
coeffs = np.loadtxt("pod_vel_coeffs.asc")
fig, ax = plt.subplots(figsize=(7.5, 2.4), constrained_layout=True)
for j in range(4):
    ax.plot(coeffs[:, 0], coeffs[:, 2 + j], lw=1.1, label=f"$a_{j + 1}$")
ax.set_xlabel("t")
ax.set_ylabel(r"$a_j(t)$")
ax.set_xlim(18, 25)
ax.set_title("Online Projected Modal Coefficients")
ax.legend(ncol=4, loc="upper right")
ax.grid(True, alpha=0.3)

plt.savefig("karman_pod_coeffs.png", dpi=140)
plt.close(fig)
~~~

# References

~~~bib

@article{noack2003,
  title={A hierarchy of low-dimensional models for the transient and post-transient cylinder wake},
  author={Noack, Bernd R. and Afanasiev, Konstantin and Morzy{\'n}ski, Marek and Tadmor, Gilead and Thiele, Frank},
  journal={Journal of Fluid Mechanics},
  volume={497},
  pages={335--363},
  year={2003},
  publisher={Cambridge University Press},
  doi={10.1017/S0022112003006694}
}

~~~
*/
