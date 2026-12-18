#!/usr/bin/env python3
"""
visu_profile_snap — render a 1D profile snapshot (matplotlib) from an xarray
NetCDF output.

Usage:
    visu_profile_snap stokes/out.nc snap 2.5
    visu_profile_snap stokes/out.nc snap 2.5 --method interp --out svg
    visu_profile_snap stokes/out.nc snap 2.5 --var eta --L0 2 --T0 1.5
    visu_profile_snap stokes/out.nc snap 2.5 --shade-var T
    visu_profile_snap stokes/out.nc snap 2.5 --shade-var T --shade-file other/out.nc

Run `visu_profile_snap --help` for the full list of options.

You might need to
    chmod +x visu_profile_snap.py
and add it to your PATH.
"""

import argparse
import sys
from pathlib import Path

import numpy as np

from tools_1Dplots import (
    Normalize,
    ProfilePlot,
    add_plot_arguments,
    make_title,
    open_profile_dataset,
    resolve_limits,
    resolve_shade_baseline,
    resolve_shade_var,
    select_time,
    shade_field,
    shade_ylim,
)


def parse_args(argv=None):
    p = argparse.ArgumentParser(
        prog="visu_profile_snap",
        description="Render a 1D profile snapshot from a NetCDF simulation output.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )

    # Positional args
    p.add_argument("input", type=str, help="Path to the input NetCDF file (.nc)")
    p.add_argument(
        "output",
        type=str,
        help="Output snapshot filename. Added is the time and format",
    )
    p.add_argument("ttime", type=float, help="Time at which to plot the snapshot")
    p.add_argument(
        "--out",
        choices=["pdf", "svg", "png"],
        default="pdf",
        help="Output format",
    )

    # Variable, limits, style (shared with visu_profile_movie)
    add_plot_arguments(p)
    return p.parse_args(argv)


def render_snapshot1D(
    input,
    output,
    ttime=0.0,
    method="nearest",
    var="eta",
    y_index=0,
    L0=None,
    T0=None,
    xlim=None,
    ylim=None,
    xlabel="x (m)",
    ylabel="z (m)",
    color="k",
    linewidth=1.5,
    equal_aspect=False,
    figsize=(6, 3),
    dpi=100,
    out="pdf",
    shade=False,
    shade_var=None,
    shade_file=None,
    shade_to="zb",
    shade_cmap="Greys",
    shade_vmin=None,
    shade_vmax=None,
    shade_alpha=1.0,
    verbose=True,
):
    """
    Render a 1D profile snapshot from a NetCDF simulation output.

    Same logic as the `visu_profile_snap` command-line tool, exposed as a
    plain function. Returns the path to the written file (str).
    """
    output_path = f"{Path(output)}_t{ttime}.{out}"

    # --- Open dataset ---
    ds = open_profile_dataset(input, y_index=y_index)

    # --shade-var alone turns shading on; the shaded variable and its mesh
    # (h, shade-to) can live in another NetCDF file (--shade-file).
    if shade_var is not None:
        shade = True
    shade_da = baseline_da = shade_norm = None
    shade_ds = ds
    if shade:
        if shade_file is not None:
            shade_ds = open_profile_dataset(shade_file, y_index=y_index)
            if shade_ds.x.size != ds.x.size or not np.allclose(
                shade_ds.x.values, ds.x.values, atol=1e-4
            ):
                print(
                    "Warning: x coordinates of the shade file differ from the "
                    "input file — the shaded mesh may not match the profile.",
                    file=sys.stderr,
                )
        shade_da = resolve_shade_var(shade_ds, shade_var)
        baseline_da = resolve_shade_baseline(shade_ds, shade_to)
        if "h" not in shade_ds:
            raise ValueError(
                "the color shading needs the layered thicknesses 'h' in the "
                f"shade file. Available variables: {list(shade_ds.data_vars)}"
            )
        vmin = shade_vmin if shade_vmin is not None else float(shade_da.min())
        vmax = shade_vmax if shade_vmax is not None else float(shade_da.max())
        shade_norm = Normalize(vmin, vmax)

    ylim_auto = ylim is None
    xlim, ylim = resolve_limits(ds, var, xlim=xlim, ylim=ylim, L0=L0)
    if shade and ylim_auto:
        top_da = shade_ds["h"].sum(dim="level")
        top_da = top_da + (
            baseline_da if not isinstance(baseline_da, float) else baseline_da
        )
        ylim = shade_ylim(ds, var, top_da, baseline_da)

    # --- Select a timestamp ---
    da = select_time(ds[var], ttime, method)
    t_used = float(da.time.values) if "time" in da.coords else ttime
    field = None
    if shade:
        h_t = select_time(shade_ds["h"], ttime, method).values
        bottom_t = (
            select_time(baseline_da, ttime, method).values
            if not isinstance(baseline_da, float)
            else baseline_da
        )
        val_t = select_time(shade_da, ttime, method).values
        field = shade_field(shade_ds.x.values, h_t, bottom_t, val_t)

    if verbose:
        print(f"Input: {input}")
        print(f"Output: {output_path}")
        print(f"Variable: {var}")
        print(f"Time: {t_used}")
        print(f"Method: {method}")
        print(f"x-limits: {xlim}  y-limits: {ylim}")

    # --- Plot ---
    plot = ProfilePlot(
        ds.x.values,
        xlim,
        ylim,
        xlabel=xlabel,
        ylabel=ylabel,
        figsize=figsize,
        dpi=dpi,
        color=color,
        linewidth=linewidth,
        equal_aspect=equal_aspect,
        shade=shade,
        shade_cmap=shade_cmap,
        shade_norm=shade_norm,
        shade_alpha=shade_alpha,
        shade_label=shade_var or "",
    )
    plot.update(da.values, make_title(t_used, T0), field=field)
    plot.save(output_path)
    plot.close()

    if verbose:
        print(f"Done. Image written to {output_path}")
    return output_path


def main(argv=None):
    args = parse_args(argv)
    try:
        render_snapshot1D(
            input=args.input,
            output=args.output,
            ttime=args.ttime,
            method=args.method,
            var=args.var,
            y_index=args.y_index,
            L0=args.L0,
            T0=args.T0,
            xlim=args.xlim,
            ylim=args.ylim,
            xlabel=args.xlabel,
            ylabel=args.ylabel,
            color=args.color,
            linewidth=args.linewidth,
            equal_aspect=args.equal_aspect,
            figsize=args.figsize,
            dpi=args.dpi,
            out=args.out,
            shade=args.shade,
            shade_var=args.shade_var,
            shade_file=args.shade_file,
            shade_to=args.shade_to,
            shade_cmap=args.shade_cmap,
            shade_vmin=args.shade_vmin,
            shade_vmax=args.shade_vmax,
            shade_alpha=args.shade_alpha,
        )
    except (FileNotFoundError, ValueError) as e:
        print(f"Error: {e}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
