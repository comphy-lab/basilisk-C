"""
tools_profile — helpers shared by visu_profile_snap.py and visu_profile_movie.py.

Matplotlib only. Plots a 1D profile (e.g. eta(x)) from an
xarray NetCDF output.
"""

from pathlib import Path

import argparse

import numpy as np
import xarray as xr
import matplotlib

matplotlib.use("Agg")  # never opens a window: safe on clusters / over ssh
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.collections import PolyCollection  # noqa: E402
from matplotlib.colors import Normalize  # noqa: E402


# --------------------------------------------------------------------------
# Command-line arguments common to the snapshot and the movie scripts
# --------------------------------------------------------------------------
def add_plot_arguments(p):
    p.add_argument(
        "--method",
        choices=["nearest", "interp"],
        default="nearest",
        help="How to sample simulation time onto the requested time(s)",
    )
    p.add_argument("--var", type=str, default="eta", help="Variable to plot")
    p.add_argument(
        "--y-index",
        type=int,
        default=0,
        help="Index along y used to extract the 1D profile (ignored if no y dim)",
    )
    p.add_argument(
        "--L0",
        type=float,
        default=None,
        help="Horizontal domain size (m). x-limits become [-L0/2, L0/2]",
    )
    p.add_argument(
        "--T0",
        type=float,
        default=None,
        help="Reference period. If given, title shows t/T0 instead of t",
    )
    p.add_argument(
        "--xlim",
        type=float,
        nargs=2,
        default=None,
        metavar=("XMIN", "XMAX"),
        help="x-limits. Overrides --L0. Default: --L0 if given, else data range",
    )
    p.add_argument(
        "--ylim",
        type=float,
        nargs=2,
        default=None,
        metavar=("YMIN", "YMAX"),
        help="y-limits. Default: min/max of the variable over the whole file",
    )
    p.add_argument("--xlabel", type=str, default="x (m)", help="x-axis label")
    p.add_argument("--ylabel", type=str, default="z (m)", help="y-axis label")
    p.add_argument("--color", type=str, default="k", help="Line colour")
    p.add_argument("--linewidth", type=float, default=1.0, help="Line width")
    p.add_argument("--equal-aspect", default=True, help="Use the same scale on x and y")
    p.add_argument(
        "--figsize",
        type=float,
        nargs=2,
        default=[6.0, 6.0],
        metavar=("W", "H"),
        help="Figure size in inches",
    )
    p.add_argument("--dpi", type=int, default=100, help="Figure resolution")
    # Color shading of the water column (like pcolormesh, but on the moving
    # layered mesh: interfaces z_l(x,t) = bottom + sum of h below l)
    p.add_argument(
        "--shade",
        action=argparse.BooleanOptionalAction,
        default=False,
        help="Color the water column with the values of --shade-var, from the free surface down to --shade-to (drawn under the line)",
    )
    p.add_argument(
        "--shade-var",
        type=str,
        default=None,
        help="Layered variable whose values set the color of the column (required for shading; turns --shade on automatically)",
    )
    p.add_argument(
        "--shade-file",
        type=str,
        default=None,
        help="NetCDF file providing --shade-var and its mesh (h and the --shade-to variable). Default: the input file",
    )
    p.add_argument(
        "--shade-to",
        type=str,
        default="zb",
        help="Bottom of the colored column: a variable name (e.g. 'zb') or a number (e.g. -25)",
    )
    p.add_argument(
        "--shade-cmap",
        type=str,
        default="Greys",
        help="Colormap of the shading",
    )
    p.add_argument(
        "--shade-vmin",
        type=float,
        default=None,
        help="Lower bound of the color scale (default: min over the whole record)",
    )
    p.add_argument(
        "--shade-vmax",
        type=float,
        default=None,
        help="Upper bound of the color scale (default: max over the whole record)",
    )
    p.add_argument(
        "--shade-alpha",
        type=float,
        default=1.0,
        help="Shading transparency",
    )
    return p


# --------------------------------------------------------------------------
# Data
# --------------------------------------------------------------------------
def open_profile_dataset(path, skip=0, y_index=0):
    """Open the file, drop duplicated times, skip first steps, pick one y."""
    path = Path(path).expanduser()
    if not path.exists():
        raise FileNotFoundError(f"input file not found: {path}")
    ds = xr.open_dataset(path)
    if "time" in ds.dims:
        ds = ds.isel(time=~ds.indexes["time"].duplicated(keep="first"))
        if skip:
            ds = ds.isel(time=slice(skip, None))
    if y_index is not None and "y" in ds.dims:
        ds = ds.isel(y=y_index)
    return ds


def select_time(da, t, method="nearest"):
    """Sample a DataArray at time t (nearest neighbour or linear interpolation)."""
    if "time" not in da.dims:
        return da
    if method == "interp":
        return da.interp(time=t)
    return da.sel(time=t, method="nearest")


def auto_ylim(da, margin=0.05):
    """Fixed y-limits from the whole record, so the axis doesn't jump in a movie."""
    lo, hi = float(da.min()), float(da.max())
    if lo == hi:
        lo, hi = lo - 1.0, hi + 1.0
    pad = margin * (hi - lo)
    return lo - pad, hi + pad


def resolve_limits(ds, var, xlim=None, ylim=None, L0=None):
    if var not in ds:
        raise ValueError(f"variable '{var}' not found. Available: {list(ds.data_vars)}")
    if xlim is None:
        xlim = (
            (-L0 / 2, L0 / 2)
            if L0 is not None
            else (
                float(ds.x.min()),
                float(ds.x.max()),
            )
        )
    if ylim is None:
        ylim = auto_ylim(ds[var])
    return tuple(xlim), tuple(ylim)


def resolve_shade_var(ds, shade_var):
    """
    Variable that sets the color of the shaded column: a layered (block)
    variable of the dataset, e.g. 'T', 'h', 'w' — it must have a 'level'
    dimension. There is no default: the plotted variable is eta, which is
    not layered, so --shade-var must be given explicitly.
    """
    if shade_var is None:
        raise ValueError(
            "shading needs --shade-var: a layered variable (with a 'level' dimension)"
        )
    if shade_var not in ds:
        raise ValueError(
            f"shade-var '{shade_var}' not found. Available: {list(ds.data_vars)}"
        )
    da = ds[shade_var]
    if "level" not in da.dims:
        raise ValueError(
            f"shade-var '{shade_var}' must be a layered variable (with a 'level' "
            f"dimension). Available layered variables: "
            f"{[v for v in ds.data_vars if 'level' in ds[v].dims]}"
        )
    return da


def resolve_shade_baseline(ds, shade_to):
    """
    Resolve the bottom of the shaded column into either a DataArray (a
    variable of the dataset, e.g. 'zb' — time-dependent, resampled at each
    frame) or a float (a constant level). Raises ValueError if it is neither.
    """
    if isinstance(shade_to, (int, float)):
        return float(shade_to)
    name = str(shade_to)
    if name in ds:
        return ds[name]
    try:
        return float(name)
    except ValueError:
        raise ValueError(
            f"shade-to '{name}': not a variable of the dataset "
            f"and not a number. Available variables: {list(ds.data_vars)}"
        )


def layer_interfaces(x, h, bottom):
    """
    Interfaces of the moving layered mesh.

    h: (nl, nx) layer thicknesses at cell centers; bottom: (nx,) or scalar.
    Returns (x_f, z_f): the nx+1 horizontal face positions and the height of
    the nl+1 interfaces (0 = bottom, nl = free surface) at each face —
    interface heights at faces are the average of the two adjacent columns.
    """
    x = np.asarray(x, dtype=float)
    h = np.nan_to_num(np.asarray(h, dtype=float), nan=0.0)  # dry cells
    bottom = np.asarray(bottom, dtype=float)
    zb = bottom if bottom.ndim else np.full(x.shape, float(bottom))
    zc = np.empty((h.shape[0] + 1, x.size))  # interfaces at cell centers
    zc[0] = zb
    np.cumsum(h, axis=0, out=zc[1:])
    zc[1:] += zb
    # face positions: midpoints between centers, extrapolated at the ends
    dx = np.diff(x)
    x_f = np.concatenate(([x[0] - dx[0] / 2], x[:-1] + dx / 2, [x[-1] + dx[-1] / 2]))
    # interface heights at the faces
    zf = np.empty((zc.shape[0], x.size + 1))
    zf[:, 1:-1] = 0.5 * (zc[:, :-1] + zc[:, 1:])
    zf[:, 0] = zc[:, 0]
    zf[:, -1] = zc[:, -1]
    return x_f, zf


def shade_field(x, h, bottom, values):
    """
    Quads + colors of the shaded column, like a pcolormesh on the moving
    layered mesh.

    h, values: (nl, nx) layer thicknesses and shade-variable values at cell
    centers; bottom: (nx,) or scalar. Returns (verts, colors): the (nx*nl, 4,
    2) quad vertices (cell-major) and the matching (nx*nl,) color values.
    """
    x_f, zf = layer_interfaces(x, h, bottom)
    zbl, zbr = zf[:-1, :-1], zf[:-1, 1:]  # lower interface, left/right faces
    ztl, ztr = zf[1:, :-1], zf[1:, 1:]  # upper interface, left/right faces
    xl, xr = x_f[:-1], x_f[1:]
    nl, nx = zbl.shape  # zbl: (nl, nx) interfaces x cells
    verts = np.empty((nx * nl, 4, 2))
    verts[:, 0, 0] = np.repeat(xl, nl)
    verts[:, 1, 0] = np.repeat(xr, nl)
    verts[:, 2, 0] = np.repeat(xr, nl)
    verts[:, 3, 0] = np.repeat(xl, nl)
    verts[:, 0, 1] = zbl.T.ravel()
    verts[:, 1, 1] = zbr.T.ravel()
    verts[:, 2, 1] = ztr.T.ravel()
    verts[:, 3, 1] = ztl.T.ravel()
    colors = np.asarray(values, dtype=float).T.ravel()  # (nl,nx) -> cell-major
    return verts, colors


def shade_ylim(ds, var, shade_top, baseline, margin=0.05):
    """
    Auto y-limits covering the plotted variable, the shading top edge and the
    (moving) baseline, so nothing of the shaded region is clipped.
    """
    lo, hi = float(ds[var].min()), float(ds[var].max())
    for da in (shade_top, baseline):
        if da is None or isinstance(da, float):
            continue
        lo = min(lo, float(da.min()))
        hi = max(hi, float(da.max()))
    if lo == hi:
        lo, hi = lo - 1.0, hi + 1.0
    pad = margin * (hi - lo)
    return lo - pad, hi + pad


def make_title(t, T0=None):
    return f"t/T0 = {t / T0:.1f}" if T0 else f"t = {t:.1f} s"


# --------------------------------------------------------------------------
# Plot: one figure created once, then only the line + title are updated
# --------------------------------------------------------------------------
class ProfilePlot:
    def __init__(
        self,
        x,
        xlim,
        ylim,
        xlabel="x (m)",
        ylabel="z (m)",
        figsize=(6, 6),
        dpi=100,
        color="k",
        linewidth=1.0,
        equal_aspect=True,
        shade=False,
        shade_cmap="viridis",
        shade_norm=None,
        shade_alpha=1.0,
        shade_label="",
    ):
        self.fig, self.ax = plt.subplots(
            figsize=tuple(figsize), constrained_layout=True, dpi=dpi
        )
        self.x = np.asarray(x)

        # Color shading of the water column, added *before* the line so it is
        # drawn underneath. Vertices and colors are rebuilt at every update():
        # the layered mesh (h(x,y,t)) moves in time, so nothing is static.
        self.shade = None
        if shade:
            self.shade = PolyCollection(
                [],
                cmap=shade_cmap,
                norm=shade_norm if shade_norm is not None else Normalize(),
                alpha=shade_alpha,
                edgecolor="face",
                linewidth=0,
                zorder=1,
            )
            self.ax.add_collection(self.shade)
            cbar = self.fig.colorbar(self.shade, ax=self.ax, pad=0.02, shrink=0.8)
            cbar.set_label(shade_label)

        (self.line,) = self.ax.plot(
            self.x, np.full_like(self.x, np.nan, dtype=float), color=color, lw=linewidth
        )
        self.ax.set_xlabel(xlabel)
        self.ax.set_ylabel(ylabel)
        self.ax.set_xlim(xlim)
        self.ax.set_ylim(ylim)
        if equal_aspect:
            self.ax.set_aspect(1)
        self.title = self.ax.set_title("")

    def update(self, values, title, x=None, field=None):
        """
        Update the profile (and optional shading) for a new frame.

        x: horizontal positions of the profile (default: the positions given
           at construction — pass it explicitly if the mesh moves in time).
        field: (verts, colors) as returned by shade_field() — the quads of
           the moving layered mesh and the per-quad color values.
        """
        x = self.x if x is None else np.asarray(x)
        y = np.asarray(values)
        self.line.set_data(x, y)
        self.title.set_text(title)
        if self.shade is not None and field is not None:
            verts, colors = field
            self.shade.set_verts(verts)
            self.shade.set_array(np.asarray(colors, dtype=float))

    def save(self, path, **kwargs):
        self.fig.savefig(path, **kwargs)

    def close(self):
        plt.close(self.fig)
