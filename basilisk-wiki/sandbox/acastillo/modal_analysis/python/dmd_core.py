#!/usr/bin/env python3
"""Pure-NumPy Hemati-Williams-Rowley (2014) Streaming DMD (O(N*r) memory)."""

from __future__ import annotations

import numpy as np


class StreamingDMD:
    """Hemati, Williams & Rowley (2014) Streaming DMD in O(N * max_rank) memory."""

    def __init__(self, max_rank: int = 16, eps: float = 1e-10, rho: float = 1.0) -> None:
        self.max_rank = int(max_rank)
        self.eps = float(eps)
        self.rho = float(rho)
        self.Qx: np.ndarray | None = None
        self.Qy: np.ndarray | None = None
        self.Gx: np.ndarray | None = None
        self.Gy: np.ndarray | None = None
        self.A: np.ndarray | None = None
        self.n_pairs: int = 0

    @staticmethod
    def _mgs_project(Q: np.ndarray | None, v: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
        if Q is None or Q.shape[1] == 0:
            return np.empty(0, dtype=np.float64), v.copy(), float(np.linalg.norm(v))
        c1 = Q.T @ v
        r = v - Q @ c1
        c2 = Q.T @ r
        r -= Q @ c2
        return c1 + c2, r, float(np.linalg.norm(r))

    def _compress(self) -> None:
        assert self.Qx is not None and self.Qy is not None
        assert self.Gx is not None and self.Gy is not None and self.A is not None
        r = self.max_rank
        if r <= 0:
            return
        if self.Qx.shape[1] > r:
            evals, evecs = np.linalg.eigh(0.5 * (self.Gx + self.Gx.T))
            idx = np.argsort(evals)[::-1][:r]
            Ux = evecs[:, idx]
            self.Qx = self.Qx @ Ux
            self.Gx = np.diag(np.maximum(evals[idx], 0.0))
            self.A = self.A @ Ux
        if self.Qy.shape[1] > r:
            evals, evecs = np.linalg.eigh(0.5 * (self.Gy + self.Gy.T))
            idx = np.argsort(evals)[::-1][:r]
            Uy = evecs[:, idx]
            self.Qy = self.Qy @ Uy
            self.Gy = np.diag(np.maximum(evals[idx], 0.0))
            self.A = Uy.T @ self.A

    def update(self, x: np.ndarray, y: np.ndarray, compress: bool = True) -> None:
        xv = np.asarray(x, dtype=np.float64).reshape(-1)
        yv = np.asarray(y, dtype=np.float64).reshape(-1)
        nx = float(np.linalg.norm(xv))
        ny = float(np.linalg.norm(yv))
        if nx == 0.0 and ny == 0.0:
            return
        if self.n_pairs == 0:
            if nx == 0.0 or ny == 0.0:
                return
            self.Qx = (xv / nx)[:, None]
            self.Qy = (yv / ny)[:, None]
            self.Gx = np.array([[nx * nx]], dtype=np.float64)
            self.Gy = np.array([[ny * ny]], dtype=np.float64)
            self.A = np.array([[ny * nx]], dtype=np.float64)
            self.n_pairs = 1
            return

        assert self.Qx is not None and self.Qy is not None
        assert self.Gx is not None and self.Gy is not None and self.A is not None
        xt, ex, nex = self._mgs_project(self.Qx, xv)
        yt, ey, ney = self._mgs_project(self.Qy, yv)

        if nex > self.eps * nx:
            self.Qx = np.hstack([self.Qx, (ex / nex)[:, None]])
            self.Gx = np.pad(self.Gx, ((0, 1), (0, 1)))
            self.A = np.pad(self.A, ((0, 0), (0, 1)))
            xt = np.append(xt, nex)
        if ney > self.eps * ny:
            self.Qy = np.hstack([self.Qy, (ey / ney)[:, None]])
            self.Gy = np.pad(self.Gy, ((0, 1), (0, 1)))
            self.A = np.pad(self.A, ((0, 1), (0, 0)))
            yt = np.append(yt, ney)

        self.Gx = self.rho * self.Gx + np.outer(xt, xt)
        self.Gy = self.rho * self.Gy + np.outer(yt, yt)
        self.A = self.rho * self.A + np.outer(yt, xt)
        self.n_pairs += 1
        if compress:
            self._compress()

    def update_orbit(self, pairs: list[tuple[np.ndarray, np.ndarray]]) -> None:
        for xk, yk in pairs:
            self.update(xk, yk, compress=False)
        self._compress()

    def compute_modes(
        self,
        dt: float = 1.0,
        rank: int | None = None,
        exact: bool = True,
        rcond: float = 1e-12,
        x0: np.ndarray | None = None,
    ) -> dict[str, np.ndarray]:
        if self.n_pairs == 0 or self.Qx is None or self.Qy is None:
            raise RuntimeError("StreamingDMD: no snapshot pairs ingested")
        assert self.Gx is not None and self.A is not None

        gx_evals, gx_evecs = np.linalg.eigh(0.5 * (self.Gx + self.Gx.T))
        order_g = np.argsort(gx_evals)[::-1]
        gx_evals = gx_evals[order_g]
        gx_evecs = gx_evecs[:, order_g]
        if rank is not None and 0 < rank < len(gx_evals):
            gx_evals = gx_evals[:rank]
            gx_evecs = gx_evecs[:, :rank]

        tol = rcond * max(float(gx_evals[0]), 1e-30)
        keep = gx_evals > tol
        gx_evals = gx_evals[keep]
        Ur = gx_evecs[:, keep]

        Qx_r = self.Qx @ Ur
        AGpinv_r = (self.A @ Ur) / gx_evals[None, :]
        K = (Qx_r.T @ self.Qy) @ AGpinv_r

        eigs, W = np.linalg.eig(K)
        if exact:
            raw_exact = self.Qy @ (AGpinv_r @ W)
            raw_proj = Qx_r @ W
            modes = np.empty_like(raw_proj)
            for j in range(len(eigs)):
                modes[:, j] = raw_exact[:, j] / eigs[j] if abs(eigs[j]) > 1e-12 else raw_proj[:, j]
        else:
            modes = Qx_r @ W

        norms = np.linalg.norm(modes, axis=0)
        modes = np.where(norms > 0.0, modes / np.where(norms > 0.0, norms, 1.0), 0.0)
        safe_eigs = np.where(np.abs(eigs) > 1e-30, eigs, 1e-30 + 0j)
        omega = np.log(safe_eigs) / dt
        amps = project_modes(modes, np.asarray(x0, dtype=np.float64).reshape(-1)) if x0 is not None else np.ones(len(eigs), dtype=np.complex128)

        order = np.argsort(np.abs(amps))[::-1]
        return dict(eigs=eigs[order], omega=omega[order], modes=modes[:, order], amps=amps[order])


def project_modes(modes: np.ndarray, x: np.ndarray, rcond: float = 1e-12) -> np.ndarray:
    G = modes.conj().T @ modes
    rhs = modes.conj().T @ x
    c, *_ = np.linalg.lstsq(G, rhs, rcond=rcond)
    return c
