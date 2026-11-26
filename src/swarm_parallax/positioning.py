"""Single-receiver positioning (per drone, per epoch) and RAIM statistics.

Unknowns per drone and epoch: position (3) and one clock offset per GNSS system. Gauss-Newton from
a starting guess; a few iterations converge to machine precision at these geometries.
"""

from __future__ import annotations

import numpy as np


def _design(s, x, sys_idx, S):
    """s: (..., M, 3), x: (..., 3) -> G (..., M, 3+S), predicted ranges (..., M)."""
    w = s - x[..., None, :]
    rng = np.linalg.norm(w, axis=-1)
    e = w / rng[..., None]
    clk = np.zeros((*rng.shape, S))
    clk[..., np.arange(len(sys_idx)), sys_idx] = 1.0
    return np.concatenate([-e, clk], axis=-1), rng


def solve_fixes(rho, s, x0, sys_idx, S, iters=6):
    """rho: (..., K, N, M); s: (K, M, 3); x0: (..., K, N, 3) initial guess.
    Returns x (..., K, N, 3), clocks (..., K, N, S), residuals (..., K, N, M)."""
    x = np.array(x0, dtype=float, copy=True)
    sb = np.broadcast_to(s[:, None, :, :], (*x.shape[:-1], s.shape[1], 3))
    clk = np.zeros((*x.shape[:-1], S))
    for _ in range(iters):
        G, rng = _design(sb, x, sys_idx, S)
        pred = rng + np.take_along_axis(clk, np.broadcast_to(sys_idx, rng.shape), axis=-1)
        dz = rho - pred
        GtG = np.einsum("...mi,...mj->...ij", G, G)
        Gtz = np.einsum("...mi,...m->...i", G, dz)
        dp = np.linalg.solve(GtG, Gtz[..., None])[..., 0]
        x += dp[..., :3]
        clk += dp[..., 3:]
    G, rng = _design(sb, x, sys_idx, S)
    pred = rng + np.take_along_axis(clk, np.broadcast_to(sys_idx, rng.shape), axis=-1)
    return x, clk, rho - pred


def linear_fix_operator(s, x, sys_idx, S):
    """Per drone and epoch: the LS position map (3 x M) and the residual projector (M x M) about
    the linearization point x (K, N, 3). Used to propagate noise through fixes in bulk."""
    sb = np.broadcast_to(s[:, None, :, :], (*x.shape[:-1], s.shape[1], 3))
    G, _ = _design(sb, x, sys_idx, S)
    GtG_inv = np.linalg.inv(np.einsum("...mi,...mj->...ij", G, G))
    Hpos = np.einsum("...ij,...mj->...im", GtG_inv, G)[..., :3, :]          # (K, N, 3, M)
    Pres = np.eye(G.shape[-2]) - np.einsum("...mi,...ij,...nj->...mn", G, GtG_inv, G)  # (K, N, M, M)
    return Hpos, Pres
