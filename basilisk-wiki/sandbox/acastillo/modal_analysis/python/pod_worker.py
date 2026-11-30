#!/usr/bin/env python3
"""Streaming POD (Incremental PCA) worker for Basilisk modal_pipe.h (BSKMODL1).

Backends:
  - --backend numpy (default): pure-NumPy Ross-Lim-Lin-Yang (2008) incremental SVD
    (zero scikit-learn dependency; runs on the Basilisk server).
  - --backend sklearn:         sklearn.decomposition.IncrementalPCA (lazy import).
"""

from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

import numpy as np

from pipe_io import (
    expand_orbit,
    iter_frames,
    parse_reflect,
    read_header,
    velocity_streamfunction,
    write_vti,
)


class NumpyStreamingPOD:
    """Pure-NumPy Ross-Lim-Lin-Yang (2008) incremental SVD."""

    def __init__(self, n_components: int) -> None:
        self.n_components = n_components
        self.n_samples_seen_: int = 0
        self.mean_: np.ndarray | None = None
        self.components_: np.ndarray | None = None
        self.singular_values_: np.ndarray | None = None
        self.explained_variance_: np.ndarray | None = None
        self.explained_variance_ratio_: np.ndarray | None = None
        self._total_ss: float = 0.0

    def partial_fit(self, X: np.ndarray) -> "NumpyStreamingPOD":
        X = np.asarray(X, dtype=np.float64)
        n_b = X.shape[0]
        if n_b == 0:
            return self

        batch_mean = X.mean(axis=0)
        X_centered = X - batch_mean
        batch_ss = float(np.sum(X_centered * X_centered))

        if self.n_samples_seen_ == 0:
            n_total = n_b
            self.mean_ = batch_mean
            self._total_ss = batch_ss
            M = X_centered
        else:
            assert self.mean_ is not None
            assert self.singular_values_ is not None
            assert self.components_ is not None
            n_a = self.n_samples_seen_
            n_total = n_a + n_b
            delta = batch_mean - self.mean_
            self.mean_ = self.mean_ + (n_b / n_total) * delta
            corr_scale = np.sqrt((n_a * n_b) / n_total)
            self._total_ss += batch_ss + (n_a * n_b / n_total) * float(np.dot(delta, delta))
            M = np.vstack((
                self.singular_values_[:, None] * self.components_,
                X_centered,
                (corr_scale * delta)[None, :],
            ))

        _, S, Vt = np.linalg.svd(M, full_matrices=False)
        max_abs_cols = np.argmax(np.abs(Vt), axis=1)
        signs = np.sign(Vt[np.arange(Vt.shape[0]), max_abs_cols])
        signs[signs == 0.0] = 1.0
        Vt *= signs[:, None]

        k = min(self.n_components, len(S))
        self.n_samples_seen_ = n_total
        self.singular_values_ = S[:k].copy()
        self.components_ = Vt[:k].copy()
        self.explained_variance_ = (
            (self.singular_values_ ** 2) / (n_total - 1) if n_total > 1 else np.zeros(k)
        )
        self.explained_variance_ratio_ = (
            (self.singular_values_ ** 2) / self._total_ss if self._total_ss > 0.0 else np.zeros(k)
        )
        return self


def plot_pod_summary(
    out_png: Path,
    mean: np.ndarray,
    comps: np.ndarray,
    ev: np.ndarray,
    evr: np.ndarray,
    box_min: np.ndarray,
    box_max: np.ndarray,
    field_names: list[str],
    proj_times: list[float],
    proj_coeffs: list[np.ndarray],
    proj_rel_err: list[float],
) -> None:
    """Save a summary figure: mode streamfunctions, POD spectrum, and online coefficients."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    nfields, nx, ny, nz = mean.shape
    iz = nz // 2
    extent = [box_min[0], box_max[0], box_min[1], box_max[1]]
    dx = (box_max[0] - box_min[0]) / max(nx, 1)
    dy = (box_max[1] - box_min[1]) / max(ny, 1)
    is_2d_vel = (nfields >= 2 and nz == 1)

    def mode_field(arr4d: np.ndarray) -> np.ndarray:
        if is_2d_vel:
            psi = velocity_streamfunction(arr4d[0, :, :, 0], arr4d[1, :, :, 0], dx, dy)
            return psi.T
        return arr4d[0, :, :, iz].T

    label = r"$\psi$" if is_2d_vel else field_names[0]
    has_proj = len(proj_times) > 0
    nrows = 3 if has_proj else 2
    fig = plt.figure(figsize=(11, 2.75 * nrows), constrained_layout=True)
    gs = fig.add_gridspec(nrows, 4)

    def add_contours(ax, field, vm):
        levels = np.linspace(-0.9 * vm, 0.9 * vm, 11)
        levels = levels[np.abs(levels) > 0.1 * vm]
        ax.contour(field, levels=levels, origin="lower", extent=extent, colors="k", linewidths=0.45, alpha=0.55)

    ax0 = fig.add_subplot(gs[0, 0])
    m0 = mode_field(mean)
    vmax_m = float(np.max(np.abs(m0))) or 1.0
    ax0.imshow(m0, origin="lower", extent=extent, cmap="RdBu_r",
               vmin=-vmax_m, vmax=vmax_m, aspect="equal")
    add_contours(ax0, m0, vmax_m)
    ax0.set_title(f"Mean ({label})", fontsize=9)
    ax0.set_xlabel("x", fontsize=8)
    ax0.set_ylabel("y", fontsize=8)

    for j in range(min(3, comps.shape[0])):
        ax = fig.add_subplot(gs[0, j + 1])
        sl = mode_field(comps[j])
        vmax = float(np.max(np.abs(sl))) or 1.0
        ax.imshow(sl, origin="lower", extent=extent, cmap="RdBu_r",
                  vmin=-vmax, vmax=vmax, aspect="equal")
        add_contours(ax, sl, vmax)
        ax.set_title(f"Mode {j + 1} ({100.0 * evr[j]:.1f}%)", fontsize=9)
        ax.set_xlabel("x", fontsize=8)
        ax.set_yticks([])

    idx = np.arange(1, len(evr) + 1)
    ax_sp = fig.add_subplot(gs[1, :2])
    ax_sp.semilogy(idx, np.maximum(ev, 1e-30), "o-", color="#2b6cb0", lw=1.6, ms=4)
    ax_sp.set_xlabel("POD mode index", fontsize=8)
    ax_sp.set_ylabel(r"Eigenvalue $\lambda_j$", fontsize=8)
    ax_sp.set_title("POD Eigenvalue Spectrum", fontsize=9)
    ax_sp.set_xticks(idx)
    ax_sp.grid(True, which="both", alpha=0.3)

    ax_cum = fig.add_subplot(gs[1, 2:])
    ax_cum.plot(idx, 100.0 * np.cumsum(evr), "o-", color="#c53030", lw=1.6, ms=4)
    ax_cum.set_xlabel("Number of modes", fontsize=8)
    ax_cum.set_ylabel("Cumulative energy (%)", fontsize=8)
    ax_cum.set_ylim(0, 105)
    ax_cum.set_xticks(idx)
    ax_cum.set_title(f"Cumulative Energy ({100.0 * np.sum(evr):.2f}%)", fontsize=9)
    ax_cum.grid(True, alpha=0.3)

    if has_proj:
        ts = np.asarray(proj_times)
        C = np.stack(proj_coeffs, axis=0)
        errs = np.asarray(proj_rel_err)

        ax_c = fig.add_subplot(gs[2, :3])
        for j in range(min(4, C.shape[1])):
            ax_c.plot(ts, C[:, j], lw=1.2, label=f"$a_{j + 1}$")
        ax_c.set_xlabel("t", fontsize=8)
        ax_c.set_ylabel(r"$a_j(t)$", fontsize=8)
        ax_c.set_title("Online Projected Modal Coefficients", fontsize=9)
        ax_c.legend(fontsize=8, ncol=4, loc="upper right")
        ax_c.grid(True, alpha=0.3)

        ax_e = fig.add_subplot(gs[2, 3])
        ax_e.plot(ts, 100.0 * errs, lw=1.2, color="#2f855a")
        ax_e.set_xlabel("t", fontsize=8)
        ax_e.set_ylabel("Rel. error (%)", fontsize=8)
        ax_e.set_title(f"Proj. Error (mean {100.0 * errs.mean():.2f}%)", fontsize=9)
        ax_e.grid(True, alpha=0.3)

    fig.savefig(out_png, dpi=140)
    plt.close(fig)


def make_backend(name: str, n_components: int):
    if name == "numpy":
        return NumpyStreamingPOD(n_components=n_components)
    from sklearn.decomposition import IncrementalPCA
    return IncrementalPCA(n_components=n_components)


def main() -> int:
    ap = argparse.ArgumentParser(description="Basilisk Streaming POD (iPCA) worker")
    ap.add_argument("-o", "--output", required=True, help="Output .npz path")
    ap.add_argument("-k", "--n-components", type=int, default=8, help="Number of POD modes")
    ap.add_argument("-b", "--batch-size", type=int, default=16, help="Mini-batch size (>= k)")
    ap.add_argument("--backend", choices=("numpy", "sklearn"), default="numpy")
    ap.add_argument("--vti", action="store_true", help="Also export ParaView .vti")
    ap.add_argument("--plot", action="store_true", help="Export Matplotlib summary PNG")
    ap.add_argument("--load", type=str, default=None, help="Load pre-fitted .npz basis")
    ap.add_argument("--reflect", action="append", default=[], help="Reflection '<ax>:<s0,...>'")
    args = ap.parse_args()

    stream = sys.stdin.buffer
    hdr = read_header(stream)
    reflect_ops = parse_reflect(args.reflect, hdr.nfields)
    bsize = max(args.batch_size, args.n_components)

    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    coeffs_path = out.with_name(f"{out.stem}_coeffs.asc")
    spec_path = out.with_name(f"{out.stem}_spectrum.asc")

    model = make_backend(args.backend, args.n_components)
    fitted = frozen = False
    mean_vec = comps_mat = singular_values = explained_var = explained_ratio = None
    n_samples_seen = 0

    buf: list[np.ndarray] = []
    fit_times: list[float] = []
    fit_iters: list[int] = []
    proj_times: list[float] = []
    proj_iters: list[int] = []
    proj_coeffs: list[np.ndarray] = []
    proj_rel_err: list[float] = []
    coeffs_fp = None

    if args.load:
        src = np.load(args.load)
        if tuple(int(v) for v in src["shape"]) != hdr.shape:
            raise ValueError(f"pod_worker: --load shape {tuple(src['shape'])} != {hdr.shape}")
        mean_vec = src["mean"].reshape(-1).astype(np.float64)
        comps_mat = src["components"].reshape(src["components"].shape[0], -1).astype(np.float64)
        singular_values = src["singular_values"].astype(np.float64)
        explained_var = src["explained_variance"].astype(np.float64)
        explained_ratio = src["explained_variance_ratio"].astype(np.float64)
        n_samples_seen = int(src["n_samples_seen"])
        fit_times = src["times"].tolist()
        fit_iters = src["iters"].tolist()
        fitted = frozen = True

    def flush_fit() -> None:
        nonlocal model, fitted, buf
        if not buf:
            return
        if not fitted and len(buf) < model.n_components:
            model = make_backend(args.backend, len(buf))
        model.partial_fit(np.stack(buf, axis=0))
        fitted = True
        buf = []

    def freeze_basis() -> None:
        nonlocal frozen, mean_vec, comps_mat, singular_values, explained_var, explained_ratio, n_samples_seen
        if frozen:
            return
        flush_fit()
        if not fitted:
            raise RuntimeError("pod_worker: received project frame before any fitted basis")
        mean_vec = model.mean_.astype(np.float64)
        comps_mat = model.components_.astype(np.float64)
        singular_values = model.singular_values_.astype(np.float64)
        explained_var = model.explained_variance_.astype(np.float64)
        explained_ratio = model.explained_variance_ratio_.astype(np.float64)
        n_samples_seen = int(model.n_samples_seen_)
        frozen = True

    def save_outputs(final: bool = False) -> None:
        if not fitted:
            return
        if not frozen:
            freeze_basis()
        assert mean_vec is not None and comps_mat is not None
        assert singular_values is not None and explained_var is not None and explained_ratio is not None
        k = comps_mat.shape[0]
        mean = mean_vec.reshape(hdr.shape)
        comps = comps_mat.reshape((k,) + hdr.shape)

        with open(spec_path, "w") as sf:
            sf.write("# mode singular_value eigenvalue energy_ratio cumulative_energy\n")
            cum = 0.0
            for j in range(k):
                cum += float(explained_ratio[j])
                sf.write(
                    f"{j} {singular_values[j]:.12g} {explained_var[j]:.12g} "
                    f"{explained_ratio[j]:.12g} {cum:.12g}\n"
                )

        payload = dict(
            mean=mean,
            components=comps,
            singular_values=singular_values,
            explained_variance=explained_var,
            explained_variance_ratio=explained_ratio,
            n_samples_seen=np.int64(n_samples_seen),
            times=np.asarray(fit_times, dtype=np.float64),
            iters=np.asarray(fit_iters, dtype=np.int32),
            box_min=hdr.box_min,
            box_max=hdr.box_max,
            field_names=np.asarray(hdr.field_names),
            shape=np.asarray(hdr.shape, dtype=np.int32),
        )
        if proj_coeffs:
            payload["proj_times"] = np.asarray(proj_times, dtype=np.float64)
            payload["proj_iters"] = np.asarray(proj_iters, dtype=np.int32)
            payload["proj_coeffs"] = np.stack(proj_coeffs, axis=0)
            payload["proj_rel_err"] = np.asarray(proj_rel_err, dtype=np.float64)

        tmp = out.with_suffix(".tmp.npz")
        np.savez(tmp, **payload)
        os.replace(tmp, out)

        if args.vti:
            vti_arrays = [(f"mean_{fn}", mean[fi]) for fi, fn in enumerate(hdr.field_names)]
            for m in range(k):
                for fi, fn in enumerate(hdr.field_names):
                    vti_arrays.append((f"mode{m:02d}_{fn}", comps[m, fi]))
            write_vti(out.with_suffix(".vti"), vti_arrays, hdr.box_min, hdr.box_max)

        if args.plot and final:
            plot_pod_summary(
                out.with_suffix(".png"), mean, comps, explained_var, explained_ratio,
                hdr.box_min, hdr.box_max, hdr.field_names,
                proj_times, proj_coeffs, proj_rel_err,
            )

    try:
        for t_val, it_val, flags, arr in iter_frames(stream, hdr):
            if flags & 1:
                if not frozen:
                    freeze_basis()
                    save_outputs(final=False)
                assert mean_vec is not None and comps_mat is not None
                diff = arr - mean_vec
                a = comps_mat @ diff
                norm_d = float(np.linalg.norm(diff))
                rel_e = float(np.linalg.norm(diff - a @ comps_mat) / norm_d) if norm_d > 0.0 else 0.0
                proj_times.append(t_val)
                proj_iters.append(it_val)
                proj_coeffs.append(a)
                proj_rel_err.append(rel_e)

                if coeffs_fp is None:
                    coeffs_fp = open(coeffs_path, "w")
                    cols = " ".join(f"a{i}" for i in range(len(a)))
                    coeffs_fp.write(f"# t iter {cols} rel_err\n")
                vals = " ".join(f"{v:.12g}" for v in a)
                coeffs_fp.write(f"{t_val:.12g} {it_val} {vals} {rel_e:.12g}\n")
                coeffs_fp.flush()
            else:
                for fvec in expand_orbit(arr, hdr.shape, reflect_ops):
                    buf.append(fvec)
                fit_times.append(t_val)
                fit_iters.append(it_val)
                if len(buf) >= bsize:
                    flush_fit()
    finally:
        if coeffs_fp is not None:
            coeffs_fp.close()

    flush_fit()
    save_outputs(final=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
