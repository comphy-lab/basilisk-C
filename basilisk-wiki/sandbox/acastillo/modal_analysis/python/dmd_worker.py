#!/usr/bin/env python3
"""Streaming DMD / PyDMD worker for Basilisk modal_pipe.h (BSKMODL1).

Backends:
  - --backend streaming (default): pure-NumPy Hemati-Williams-Rowley (2014) StreamingDMD
  - --backend pydmd:               batch pydmd.DMD (lazy import)
"""

from __future__ import annotations

import argparse
import os
import sys
import warnings
from pathlib import Path

import numpy as np

from dmd_core import StreamingDMD, project_modes
from pipe_io import expand_orbit, iter_frames, parse_reflect, read_header, write_vti


def fit_pydmd_pairs(
    X_list: list[np.ndarray],
    Y_list: list[np.ndarray],
    rank: int,
    dt: float,
    exact: bool,
    x0: np.ndarray,
) -> dict[str, np.ndarray]:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", SyntaxWarning)
        from pydmd import DMD

    dmd = DMD(svd_rank=rank, exact=exact)
    dmd.fit(np.column_stack(X_list), np.column_stack(Y_list))
    eigs = np.asarray(dmd.eigs, dtype=np.complex128)
    modes = np.asarray(dmd.modes, dtype=np.complex128)
    norms = np.linalg.norm(modes, axis=0)
    modes = np.where(norms > 0.0, modes / np.where(norms > 0.0, norms, 1.0), 0.0)
    omega = np.log(np.where(np.abs(eigs) > 1e-30, eigs, 1e-30 + 0j)) / dt
    amps = project_modes(modes, x0)
    order = np.argsort(np.abs(amps))[::-1]
    return dict(eigs=eigs[order], omega=omega[order], modes=modes[:, order], amps=amps[order])


def main() -> int:
    ap = argparse.ArgumentParser(description="Basilisk Streaming DMD / PyDMD worker")
    ap.add_argument("-o", "--output", required=True, help="Output .npz path")
    ap.add_argument("-r", "--rank", type=int, default=9, help="Target DMD rank")
    ap.add_argument("--max-rank", type=int, default=0, help="Subspace cap (0 = 2*rank + 6)")
    ap.add_argument("--backend", choices=("streaming", "pydmd"), default="streaming")
    ap.add_argument("--rho", type=float, default=1.0, help="Forgetting factor in (0, 1]")
    ap.add_argument("--projected", action="store_true", help="Projected DMD instead of Exact")
    ap.add_argument("--vti", action="store_true", help="Also export ParaView .vti")
    ap.add_argument("--reflect", action="append", default=[], help="Reflection '<ax>:<s0,...>'")
    args = ap.parse_args()

    stream = sys.stdin.buffer
    hdr = read_header(stream)
    reflect_ops = parse_reflect(args.reflect, hdr.nfields)

    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    spec_path = out.with_name(f"{out.stem}_spectrum.asc")
    coeffs_path = out.with_name(f"{out.stem}_coeffs.asc")

    max_rank = args.max_rank if args.max_rank > 0 else (2 * args.rank + 6)
    sdmd = StreamingDMD(max_rank=max_rank, rho=args.rho)
    X_list: list[np.ndarray] = []
    Y_list: list[np.ndarray] = []
    prev_frames: list[np.ndarray] | None = None
    first_frame: np.ndarray | None = None
    fit_times: list[float] = []
    fit_iters: list[int] = []
    n_pairs = 0

    frozen = False
    res: dict[str, np.ndarray] | None = None
    dt_fit = 1.0
    t0_fit = 0.0
    coeffs_fp = None

    def freeze_model() -> None:
        nonlocal frozen, res, dt_fit, t0_fit
        if frozen:
            return
        if n_pairs == 0 or first_frame is None:
            raise RuntimeError("dmd_worker: need at least 2 fit snapshots to form a pair")
        dt_fit = float(np.median(np.diff(fit_times))) if len(fit_times) >= 2 else 1.0
        t0_fit = float(fit_times[0])
        exact = not args.projected
        if args.backend == "streaming":
            res = sdmd.compute_modes(dt=dt_fit, rank=args.rank, exact=exact, x0=first_frame)
        else:
            res = fit_pydmd_pairs(X_list, Y_list, args.rank, dt_fit, exact, first_frame)
        frozen = True

    def save_outputs() -> None:
        if n_pairs == 0:
            return
        if not frozen:
            freeze_model()
        assert res is not None
        eigs, omega, modes, amps = res["eigs"], res["omega"], res["modes"], res["amps"]

        with open(spec_path, "w") as sf:
            sf.write("# mode mu_re mu_im abs_mu sigma freq amp\n")
            for j in range(len(eigs)):
                sf.write(
                    f"{j} {eigs[j].real:.12g} {eigs[j].imag:.12g} {abs(eigs[j]):.12g} "
                    f"{omega[j].real:.12g} {omega[j].imag / (2.0 * np.pi):.12g} {abs(amps[j]):.12g}\n"
                )

        tmp = out.with_suffix(".tmp.npz")
        np.savez(
            tmp,
            eigs=eigs,
            omega=omega,
            modes=modes.astype(np.complex128),
            amps=amps,
            dt=np.float64(dt_fit),
            t0=np.float64(t0_fit),
            n_pairs=np.int64(n_pairs),
            times=np.asarray(fit_times, dtype=np.float64),
            iters=np.asarray(fit_iters, dtype=np.int32),
            box_min=hdr.box_min,
            box_max=hdr.box_max,
            field_names=np.asarray(hdr.field_names),
            shape=np.asarray(hdr.shape, dtype=np.int32),
        )
        os.replace(tmp, out)

        if args.vti:
            vti_arrays = []
            oi = 0
            for j in range(len(eigs)):
                if eigs[j].imag < -1e-12:
                    continue
                cplx = abs(eigs[j].imag) > 1e-12
                m4d = modes[:, j].reshape(hdr.shape)
                for fi, fn in enumerate(hdr.field_names):
                    if cplx:
                        vti_arrays.append((f"mode_{oi:02d}_re_{fn}", m4d[fi].real))
                        vti_arrays.append((f"mode_{oi:02d}_im_{fn}", m4d[fi].imag))
                    else:
                        vti_arrays.append((f"mode_{oi:02d}_{fn}", m4d[fi].real))
                oi += 1
            write_vti(out.with_suffix(".vti"), vti_arrays, hdr.box_min, hdr.box_max)

    try:
        for t_val, it_val, flags, arr in iter_frames(stream, hdr):
            if flags & 1:
                if not frozen:
                    freeze_model()
                    save_outputs()
                assert res is not None
                eigs, modes, omega, amps = res["eigs"], res["modes"], res["omega"], res["amps"]
                norm_x = float(np.linalg.norm(arr))
                c = project_modes(modes, arr)
                proj_e = float(np.linalg.norm(arr - (modes @ c).real) / norm_x) if norm_x > 0.0 else 0.0
                fcst = (modes @ (amps * np.exp(omega * (t_val - t0_fit)))).real
                fcst_e = float(np.linalg.norm(arr - fcst) / norm_x) if norm_x > 0.0 else 0.0

                if coeffs_fp is None:
                    coeffs_fp = open(coeffs_path, "w")
                    cols = []
                    oi = 0
                    for j in range(len(eigs)):
                        if eigs[j].imag < -1e-12:
                            continue
                        if abs(eigs[j].imag) > 1e-12:
                            cols.extend([f"c{oi}_re", f"c{oi}_im"])
                        else:
                            cols.append(f"c{oi}")
                        oi += 1
                    coeffs_fp.write(f"# t iter {' '.join(cols)} proj_rel_err forecast_rel_err\n")
                vals = []
                for j in range(len(eigs)):
                    if eigs[j].imag < -1e-12:
                        continue
                    if abs(eigs[j].imag) > 1e-12:
                        vals.extend([f"{c[j].real:.12g}", f"{c[j].imag:.12g}"])
                    else:
                        vals.append(f"{c[j].real:.12g}")
                coeffs_fp.write(f"{t_val:.12g} {it_val} {' '.join(vals)} {proj_e:.12g} {fcst_e:.12g}\n")
                coeffs_fp.flush()
            else:
                cur_frames = expand_orbit(arr, hdr.shape, reflect_ops)
                if first_frame is None:
                    first_frame = arr.copy()
                if prev_frames is not None:
                    pairs = list(zip(prev_frames, cur_frames))
                    if args.backend == "streaming":
                        sdmd.update_orbit(pairs)
                    else:
                        for xk, yk in pairs:
                            X_list.append(xk)
                            Y_list.append(yk)
                    n_pairs += len(pairs)
                prev_frames = cur_frames
                fit_times.append(t_val)
                fit_iters.append(it_val)
    finally:
        if coeffs_fp is not None:
            coeffs_fp.close()

    save_outputs()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
