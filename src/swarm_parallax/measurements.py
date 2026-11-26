"""Measurement model, Eqs. (1)-(2) of the paper.

  rho_ij    = |P_j - x_i| + delta_j(t) + b_i(t) + eps_ij
  rhodot_ij = e_ij.(Pdot_j - v_i) + f_j(t) + bdot_i(t) + tau_i z_ij + epsdot_ij

The geometric (noise-free, clock-free) part comes from a Source; clocks, per-satellite offsets,
tracking lags and white noise are added per trial.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .scenario import Geometry
from .sources import Source

H_Z = 0.01  # s, step for the line-of-sight acceleration z = d(rhodot)/dt


@dataclass
class NoiseFree:
    rho: np.ndarray      # (K, N, M)
    rhodot: np.ndarray   # (K, N, M)
    z: np.ndarray        # (K, N, M) LOS acceleration of the signal actually received
    x: np.ndarray        # (K, N, 3) true drone positions
    v: np.ndarray        # (K, N, 3)


def _geo(geom: Geometry, src: Source, tau, q_body=None):
    P, Pd, dl, dld = src.state(tau)
    x = geom.drone_pos(tau, q_body)
    v = geom.drone_vel(tau, q_body)
    w = P[:, None, :, :] - x[:, :, None, :]                   # (T, N, M, 3)
    rng = np.linalg.norm(w, axis=-1)
    e = w / rng[..., None]
    rho = rng + dl[:, None, :]
    rhodot = np.einsum("tnma,tnma->tnm", e, Pd[:, None, :, :] - v[:, :, None, :]) + dld[:, None, :]
    return rho, rhodot, x, v


def noise_free(geom: Geometry, src: Source, tau=None, q_body=None) -> NoiseFree:
    tau = geom.sc.tau if tau is None else np.atleast_1d(tau)
    rho, rhodot, x, v = _geo(geom, src, tau, q_body)
    _, rdp, _, _ = _geo(geom, src, tau + H_Z, q_body)
    _, rdm, _, _ = _geo(geom, src, tau - H_Z, q_body)
    z = (rdp - rdm) / (2 * H_Z)
    return NoiseFree(rho, rhodot, z, x, v)


@dataclass
class Nuisances:
    """Per-trial random nuisance values (deliberately large, to exercise the projections)."""
    b: np.ndarray        # (K, N, S) receiver clock offsets, m
    bdot: np.ndarray     # (K, N, S) receiver clock drifts, m/s
    delta: np.ndarray    # (K, M)    per-satellite delay, m
    f: np.ndarray        # (K, M)    per-satellite frequency offset, m/s
    lag: np.ndarray      # (N,)      tracking lag, s


def draw_nuisances(rng: np.random.Generator, K, N, M, S, lag_max=0.01, scale=1.0) -> Nuisances:
    return Nuisances(
        b=scale * rng.uniform(-3e5, 3e5, (K, N, S)),
        bdot=scale * rng.uniform(-300.0, 300.0, (K, N, S)),
        delta=scale * rng.uniform(-3e3, 3e3, (K, M)),
        f=scale * rng.uniform(-30.0, 30.0, (K, M)),
        lag=rng.uniform(0.0, lag_max, N),
    )


def add_nuisances(nf: NoiseFree, nu: Nuisances, sys_idx: np.ndarray):
    rho = nf.rho + nu.b[:, :, sys_idx] + nu.delta[:, None, :]
    rhodot = nf.rhodot + nu.bdot[:, :, sys_idx] + nu.f[:, None, :] + nu.lag[None, :, None] * nf.z
    return rho, rhodot
