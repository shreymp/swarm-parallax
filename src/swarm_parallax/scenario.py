"""Scenario configuration and swarm/satellite geometry.

Choices the paper leaves open (see REPRODUCTION.md, which also says when they were made):
  * heading: north at window start;
  * height pattern: drone at grid (row r, col c) sits at [-3, 0, +3][(r + c) % 3] m, re-centred;
  * turn: coordinated turn (centre on an arc of radius V/omega, formation yawing with it), left/CCW;
  * epochs: t_k = t0 + k*dt, k = 0..K-1, t0 = start epoch in UTC;
  * satellite selection: elevation at the swarm centre at t0, mask applied, highest first.
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from datetime import datetime
from functools import cached_property
from pathlib import Path

import numpy as np

from .frames import LocalFrame, elevation_azimuth
from .orbits import Ephemeris, utc_to_gps_seconds

# IGS merged broadcast file for 2026-10-01, shipped with the package (credit: data/README.md)
DEFAULT_NAV = Path(__file__).resolve().parent / "data" / "BRDC00IGS_R_20262740000_01D_MN.rnx.gz"

_EPH_CACHE: dict[str, Ephemeris] = {}


def load_ephemeris(path: str | Path = DEFAULT_NAV) -> Ephemeris:
    key = str(path)
    if key not in _EPH_CACHE:
        _EPH_CACHE[key] = Ephemeris.from_file(path)
    return _EPH_CACHE[key]


@dataclass(frozen=True)
class Scenario:
    # time and sky
    t0_utc: datetime = datetime(2026, 10, 1, 3, 0, 0)
    systems: tuple[str, ...] = ("G",)
    max_sats: int | None = 8
    mask_deg: float = 15.0
    lat: float = 37.0
    lon: float = 127.0
    # window
    K: int = 10
    dt: float = 1.0
    # swarm
    n_rows: int = 4
    n_cols: int = 4
    spacing: float = 30.0
    height_levels: tuple[float, ...] = (-3.0, 0.0, 3.0)
    altitude: float = 80.0
    speed: float = 10.0
    heading_deg: float = 0.0           # clockwise from north
    turn_rate_deg: float = 0.0         # >0: left (counter-clockwise seen from above)
    # noise
    sigma_rho: float = 0.3
    sigma_v: float = 0.05
    sigma_X: float = 0.1
    lag_max: float = 0.01
    # explicit satellite list (overrides selection) and shape override
    sv_list: tuple[str, ...] | None = None
    shape_body: tuple | None = None    # tuple of (x, y, z) body offsets, overrides the grid

    def with_(self, **kw) -> "Scenario":
        return replace(self, **kw)

    @property
    def omega(self) -> float:
        return np.radians(self.turn_rate_deg)

    @property
    def t0_gps(self) -> float:
        return utc_to_gps_seconds(self.t0_utc)

    @property
    def tau(self) -> np.ndarray:
        """Epoch times relative to window start (s)."""
        return np.arange(self.K) * self.dt


def grid_shape(n_rows, n_cols, spacing, levels) -> np.ndarray:
    """Body-frame offsets (N, 3): x forward, y left, z up; centroid at zero."""
    q = []
    for r in range(n_rows):
        for c in range(n_cols):
            x = (r - (n_rows - 1) / 2) * spacing
            y = (c - (n_cols - 1) / 2) * spacing
            z = levels[(r + c) % len(levels)] if len(levels) else 0.0
            q.append((x, y, z))
    q = np.array(q, dtype=float)
    return q - q.mean(axis=0)


class Geometry:
    """Satellite and drone geometry for one scenario window (local ENU frame at the site)."""

    def __init__(self, sc: Scenario, eph: Ephemeris | None = None):
        self.sc = sc
        self.eph = eph or load_ephemeris()
        self.frame = LocalFrame(sc.lat, sc.lon, 0.0)
        self.q_body = (np.array(sc.shape_body, dtype=float) if sc.shape_body is not None
                       else grid_shape(sc.n_rows, sc.n_cols, sc.spacing, sc.height_levels))
        self.N = len(self.q_body)
        self.g0 = np.array([0.0, 0.0, sc.altitude])
        # yaw: math angle of the body x-axis, CCW from east
        self.yaw0 = np.radians(90.0 - sc.heading_deg)
        self._select_satellites()

    # ---------- satellites ----------
    def _select_satellites(self):
        sc = self.sc
        if sc.sv_list is not None:
            svs = list(sc.sv_list)
        else:
            cand = [s for s in self.eph.svs(sc.systems) if self.eph.record_at(s, sc.t0_gps) is not None]
            if not cand:
                raise ValueError(f"the ephemeris has no {sc.systems} records near {sc.t0_utc} UTC; for another date "
                                 "use scripts/fetch_data.py --date and Geometry(sc, load_ephemeris(path))")
            orb = self.eph.frozen(cand, sc.t0_gps)
            p = self.frame.ecef_to_enu(orb.ecef(sc.t0_gps)[0]) - self.g0
            el, _ = elevation_azimuth(p)
            order = np.argsort(-el)
            svs = [cand[k] for k in order if el[k] > sc.mask_deg]
            if sc.max_sats is not None:
                svs = svs[: sc.max_sats]
        self.svs = svs
        self.M = len(svs)
        self.orbits = self.eph.frozen(svs, sc.t0_gps)
        sys_list = sorted(set(s[0] for s in svs), key=lambda c: "GERCJI".index(c))
        self.systems = sys_list
        self.sys_idx = np.array([sys_list.index(s[0]) for s in svs])
        self.S = len(sys_list)

    def sat_pos(self, tau) -> np.ndarray:
        """ENU satellite positions (T, M, 3) at window-relative times tau."""
        tau = np.atleast_1d(tau)
        return self.frame.ecef_to_enu(self.orbits.ecef(self.sc.t0_gps + tau))

    def sat_vel(self, tau) -> np.ndarray:
        tau = np.atleast_1d(tau)
        return self.frame.ecef_vec_to_enu(self.orbits.ecef_vel(self.sc.t0_gps + tau))

    def elevations(self, tau=0.0) -> np.ndarray:
        el, _ = elevation_azimuth(self.sat_pos(tau)[0] - self.centre(tau)[0])
        return el

    # ---------- swarm ----------
    def yaw(self, tau) -> np.ndarray:
        return self.yaw0 + self.sc.omega * np.atleast_1d(tau)

    def rot(self, tau) -> np.ndarray:
        """Body-to-ENU rotation (T, 3, 3) (yaw about up)."""
        y = self.yaw(tau)
        c, s = np.cos(y), np.sin(y)
        R = np.zeros((len(y), 3, 3))
        R[:, 0, 0], R[:, 0, 1], R[:, 1, 0], R[:, 1, 1], R[:, 2, 2] = c, -s, s, c, 1.0
        return R

    def centre(self, tau) -> np.ndarray:
        tau = np.atleast_1d(tau).astype(float)
        V, w, y0 = self.sc.speed, self.sc.omega, self.yaw0
        if abs(w) < 1e-12:
            d = V * tau
            off = np.stack([d * np.cos(y0), d * np.sin(y0), 0 * d], axis=-1)
        else:
            y = y0 + w * tau
            off = np.stack([(V / w) * (np.sin(y) - np.sin(y0)), (V / w) * (np.cos(y0) - np.cos(y)), 0 * tau], -1)
        return self.g0 + off

    def centre_vel(self, tau) -> np.ndarray:
        tau = np.atleast_1d(tau).astype(float)
        y = self.yaw(tau)
        V = self.sc.speed
        return np.stack([V * np.cos(y), V * np.sin(y), 0 * tau], axis=-1)

    def drone_pos(self, tau, q_body=None) -> np.ndarray:
        """(T, N, 3)."""
        q = self.q_body if q_body is None else q_body
        return self.centre(tau)[:, None, :] + np.einsum("tab,nb->tna", self.rot(tau), q)

    def drone_vel(self, tau, q_body=None) -> np.ndarray:
        q = self.q_body if q_body is None else q_body
        rq = np.einsum("tab,nb->tna", self.rot(tau), q)
        wz = np.array([0.0, 0.0, self.sc.omega])
        return self.centre_vel(tau)[:, None, :] + np.cross(wz, rq)

    @cached_property
    def width(self) -> float:
        q = self.q_body[:, :2]
        return float(np.max(q[:, 0]) - np.min(q[:, 0]))
