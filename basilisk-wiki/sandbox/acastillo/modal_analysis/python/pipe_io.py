#!/usr/bin/env python3
"""Shared binary-pipe reader, reflection orbit helper, VTI writer, and streamfunction utility.

Dependencies: Python standard library and NumPy only.
"""

from __future__ import annotations

import os
import struct
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Iterator

import numpy as np

MAGIC = b"BSKMODL1"
HEADER_FMT = "=8s6i6di"
FRAME_FMT = "=d2i"


@dataclass
class StreamHeader:
    ndim: int
    nx: int
    ny: int
    nz: int
    nfields: int
    box_min: np.ndarray
    box_max: np.ndarray
    field_names: list[str]

    @property
    def shape(self) -> tuple[int, int, int, int]:
        return (self.nfields, self.nx, self.ny, self.nz)

    @property
    def frame_bytes(self) -> int:
        return self.nfields * self.nx * self.ny * self.nz * 8


def read_exact(stream, n: int) -> bytes:
    buf = stream.read(n)
    if not buf:
        return b""
    while len(buf) < n:
        chunk = stream.read(n - len(buf))
        if not chunk:
            raise EOFError(f"pipe_io: truncated read ({len(buf)}/{n} bytes)")
        buf += chunk
    return buf


def read_header(stream) -> StreamHeader:
    raw = read_exact(stream, struct.calcsize(HEADER_FMT))
    if not raw:
        raise EOFError("pipe_io: empty stream")
    unpacked = struct.unpack(HEADER_FMT, raw)
    if unpacked[0] != MAGIC:
        raise ValueError(f"pipe_io: bad magic {unpacked[0]!r} (expected {MAGIC!r})")

    ndim, nx, ny, nz, nfields, dtype_bytes = unpacked[1:7]
    if dtype_bytes != 8:
        raise ValueError(f"pipe_io: expected Float64 payload (8 bytes), got {dtype_bytes}")
    box_min = np.array(unpacked[7:10], dtype=np.float64)
    box_max = np.array(unpacked[10:13], dtype=np.float64)
    names_raw = read_exact(stream, unpacked[13]) if unpacked[13] > 0 else b""
    field_names = [s for s in names_raw.decode("utf-8").split("\x00") if s]
    if len(field_names) != nfields:
        field_names = [f"s{i}" for i in range(nfields)]
    return StreamHeader(ndim, nx, ny, nz, nfields, box_min, box_max, field_names)


def iter_frames(stream, hdr: StreamHeader) -> Iterator[tuple[float, int, int, np.ndarray]]:
    hdr_size = struct.calcsize(FRAME_FMT)
    while True:
        raw_meta = read_exact(stream, hdr_size)
        if not raw_meta:
            return
        t_val, it_val, flags = struct.unpack(FRAME_FMT, raw_meta)
        raw_data = read_exact(stream, hdr.frame_bytes)
        if not raw_data:
            raise EOFError("pipe_io: EOF mid-frame")
        arr = np.frombuffer(raw_data, dtype=np.float64).copy()
        yield t_val, it_val, flags, arr


def parse_reflect(specs: list[str], nfields: int) -> list[tuple[int, np.ndarray]]:
    axis_map = {"x": 1, "y": 2, "z": 3}
    ops: list[tuple[int, np.ndarray]] = []
    for spec in specs:
        ax_name, signs_str = spec.split(":", 1)
        ax = axis_map[ax_name.strip().lower()]
        parts = [p.strip() for p in signs_str.split(",") if p.strip()]
        if len(parts) != nfields:
            raise ValueError(f"pipe_io: --reflect {spec!r} expects {nfields} signs, got {len(parts)}")
        signs = np.array(
            [1.0 if p in ("+", "+1", "1") else -1.0 for p in parts], dtype=np.float64
        ).reshape(nfields, 1, 1, 1)
        ops.append((ax, signs))
    return ops


def expand_orbit(
    arr: np.ndarray,
    shape: tuple[int, int, int, int],
    reflect_ops: list[tuple[int, np.ndarray]],
) -> list[np.ndarray]:
    if not reflect_ops:
        return [arr]
    frames = [arr.reshape(shape)]
    for ax, signs in reflect_ops:
        frames = frames + [np.flip(f, axis=ax) * signs for f in frames]
    return [f.reshape(-1) for f in frames]


def write_vti(
    path: Path,
    arrays: list[tuple[str, np.ndarray]],
    box_min: np.ndarray,
    box_max: np.ndarray,
) -> None:
    """Write a list of (name, 3D array[nx, ny, nz]) to raw-binary Float64 ParaView .vti."""
    if not arrays:
        return
    nx, ny, nz = arrays[0][1].shape
    dims = np.array([nx, ny, nz], dtype=np.int64)
    spacing = np.where(dims > 1, (box_max - box_min) / np.maximum(dims, 1), 1.0)
    origin = np.where(dims > 1, box_min + 0.5 * spacing, box_min)

    byte_order = "LittleEndian" if sys.byteorder == "little" else "BigEndian"

    blobs: list[bytes] = []
    meta_lines: list[str] = []
    offset = 0
    for name, arr3d in arrays:
        safe = name.replace(".", "_")
        raw = np.ascontiguousarray(arr3d.transpose(2, 1, 0), dtype=np.float64).tobytes()
        blobs.append(struct.pack("=Q", len(raw)) + raw)
        meta_lines.append(
            f'        <DataArray type="Float64" Name="{safe}" '
            f'NumberOfComponents="1" format="appended" offset="{offset}"/>'
        )
        offset += 8 + len(raw)

    header = (
        '<?xml version="1.0"?>\n'
        f'<VTKFile type="ImageData" version="1.0" byte_order="{byte_order}" header_type="UInt64">\n'
        f'  <ImageData WholeExtent="0 {nx - 1} 0 {ny - 1} 0 {nz - 1}" '
        f'Origin="{origin[0]:.16g} {origin[1]:.16g} {origin[2]:.16g}" '
        f'Spacing="{spacing[0]:.16g} {spacing[1]:.16g} {spacing[2]:.16g}">\n'
        f'    <Piece Extent="0 {nx - 1} 0 {ny - 1} 0 {nz - 1}">\n'
        '      <PointData>\n'
        + "\n".join(meta_lines)
        + "\n      </PointData>\n"
        "    </Piece>\n"
        "  </ImageData>\n"
        '  <AppendedData encoding="raw">\n_'
    ).encode("ascii")
    footer = b"\n  </AppendedData>\n</VTKFile>\n"

    tmp = path.with_suffix(".tmp.vti")
    with open(tmp, "wb") as fp:
        fp.write(header)
        for blob in blobs:
            fp.write(blob)
        fp.write(footer)
    os.replace(tmp, path)


def velocity_streamfunction(u: np.ndarray, v: np.ndarray, dx: float, dy: float) -> np.ndarray:
    """Recover 2D streamfunction psi (u = dpsi/dy, v = -dpsi/dx) on uniform (nx, ny) grid.

    Averages bottom-up and top-down path integrations to preserve exact y-reflection symmetry.
    Returns psi with shape (nx, ny), zero-meaned.
    """
    def _cumtrapz(a: np.ndarray, h: float, axis: int) -> np.ndarray:
        out = np.zeros_like(a, dtype=np.float64)
        sl0 = [slice(None)] * a.ndim
        sl1 = [slice(None)] * a.ndim
        sl0[axis] = slice(None, -1)
        sl1[axis] = slice(1, None)
        out[tuple(sl1)] = np.cumsum(0.5 * h * (a[tuple(sl0)] + a[tuple(sl1)]), axis=axis)
        return out

    # Bottom-up path: integrate -v along bottom edge y_0, then +u upward in y
    psi_bot = -_cumtrapz(v[:, :1], dx, axis=0) + _cumtrapz(u, dy, axis=1)
    # Top-down path: integrate -v along top edge y_1, then -u downward in y
    psi_top = -_cumtrapz(v[:, -1:], dx, axis=0) - _cumtrapz(u[:, ::-1], dy, axis=1)[:, ::-1]
    psi = 0.5 * (psi_bot + psi_top)
    return psi - psi.mean()
