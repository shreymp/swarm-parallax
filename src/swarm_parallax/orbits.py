"""Broadcast-ephemeris satellite positions for GPS and Galileo (IS-GPS-200 / Galileo OS-SIS-ICD).

Positions are earth-fixed (ECEF at the evaluation epoch). Light time and Sagnac are not modelled:
the data generator and the defender use the same orbit function, so the omission cannot create or
hide a parallax trace, and it shifts satellite positions by tens of metres at most, which is
irrelevant at satellite range (the trace from a real satellite is below 1 mm either way).
"""

from __future__ import annotations

from datetime import datetime, timedelta
from pathlib import Path

import numpy as np

from .rinex import NavRecord, read_nav

GPS_EPOCH = datetime(1980, 1, 6)
LEAP_SECONDS_2026 = 18          # GPS - UTC since 2017-01-01; unchanged through 2026
OMEGA_E = 7.2921151467e-5       # rad/s, both systems
MU = {"G": 3.986005e14, "E": 3.986004418e14}
WEEK = 604800.0


def utc_to_gps_seconds(t_utc: datetime) -> float:
    return (t_utc + timedelta(seconds=LEAP_SECONDS_2026) - GPS_EPOCH).total_seconds()


def _abs_time(dt: datetime) -> float:
    return (dt - GPS_EPOCH).total_seconds()


def _toe_abs(rec: NavRecord) -> float:
    """Absolute Toe (GPS seconds). Week numbering is checked against Toc, which is unambiguous."""
    toc = _abs_time(rec.toc)
    toe = rec.p["Week"] * WEEK + rec.p["Toe"]
    # Resolve week-number conventions (1024-week rollovers, GST vs GPS week offset).
    k = np.round((toc - toe) / (1024 * WEEK))
    toe += k * 1024 * WEEK
    if abs(toe - toc) > 7200:  # fall back to Toc week if still inconsistent
        week = np.floor(toc / WEEK)
        toe = week * WEEK + rec.p["Toe"]
        toe += WEEK * np.round((toc - toe) / WEEK)
    return float(toe)


def _usable(rec: NavRecord) -> bool:
    if rec.p["health"] != 0:
        return False
    if rec.system == "E":
        src = int(rec.p["DataSrc"])
        if not (src & 0b101):   # keep I/NAV (E1-B or E5b) records only; drop F/NAV duplicates
            return False
    return True


def kepler_ecef(p: dict, system: str, toe_abs: float, t_abs: np.ndarray) -> np.ndarray:
    """IS-GPS-200 Table 20-IV user algorithm; returns ECEF positions (len(t), 3)."""
    t = np.asarray(t_abs, dtype=float)
    mu = MU[system]
    A = p["sqrtA"] ** 2
    n = np.sqrt(mu / A ** 3) + p["DeltaN"]
    tk = t - toe_abs
    M = p["M0"] + n * tk
    e = p["e"]
    E = M.copy()
    for _ in range(30):
        dE = (M - E + e * np.sin(E)) / (1.0 - e * np.cos(E))
        E += dE
        if np.max(np.abs(dE)) < 1e-15:
            break
    nu = np.arctan2(np.sqrt(1.0 - e * e) * np.sin(E), np.cos(E) - e)
    phi = nu + p["omega"]
    s2, c2 = np.sin(2 * phi), np.cos(2 * phi)
    u = phi + p["Cus"] * s2 + p["Cuc"] * c2
    r = A * (1.0 - e * np.cos(E)) + p["Crs"] * s2 + p["Crc"] * c2
    inc = p["i0"] + p["Cis"] * s2 + p["Cic"] * c2 + p["IDOT"] * tk
    xp, yp = r * np.cos(u), r * np.sin(u)
    toe_sow = p["Toe"]
    Om = p["Omega0"] + (p["OmegaDot"] - OMEGA_E) * tk - OMEGA_E * toe_sow
    cO, sO, ci = np.cos(Om), np.sin(Om), np.cos(inc)
    return np.stack([xp * cO - yp * ci * sO, xp * sO + yp * ci * cO, yp * np.sin(inc)], axis=-1)


class Ephemeris:
    """Holds usable broadcast records; freezes one record per SV for a window and propagates."""

    def __init__(self, records: list[NavRecord]):
        self.by_sv: dict[str, list[tuple[float, NavRecord]]] = {}
        for rec in records:
            if _usable(rec):
                self.by_sv.setdefault(rec.sv, []).append((_toe_abs(rec), rec))
        for v in self.by_sv.values():
            v.sort(key=lambda x: x[0])

    @classmethod
    def from_file(cls, path: str | Path, systems=("G", "E")) -> "Ephemeris":
        return cls(read_nav(path, systems))

    def svs(self, systems=("G", "E")) -> list[str]:
        return sorted(s for s in self.by_sv if s[0] in systems)

    def record_at(self, sv: str, t_abs: float, max_age: float = 4 * 3600.0):
        """Most recent record with Toe <= t (else nearest), within max_age."""
        recs = self.by_sv.get(sv, [])
        past = [r for r in recs if r[0] <= t_abs + 1e-6]
        cand = past[-1] if past else (min(recs, key=lambda r: abs(r[0] - t_abs)) if recs else None)
        if cand is None or abs(cand[0] - t_abs) > max_age:
            return None
        return cand

    def frozen(self, svs: list[str], t_ref: float) -> "FrozenOrbits":
        recs = []
        for sv in svs:
            r = self.record_at(sv, t_ref)
            if r is None:
                raise ValueError(f"no usable record for {sv} near t={t_ref}")
            recs.append(r)
        return FrozenOrbits(svs, recs)


class FrozenOrbits:
    """Satellite state functions with one ephemeris record per SV (no record switch mid-window)."""

    H = 0.5  # s, step for numerical velocity

    def __init__(self, svs, recs):
        self.svs = list(svs)
        self.recs = recs

    def ecef(self, t_abs) -> np.ndarray:
        """(len(t), M, 3)."""
        t = np.atleast_1d(np.asarray(t_abs, dtype=float))
        return np.stack([kepler_ecef(r.p, sv[0], toe, t) for sv, (toe, r) in zip(self.svs, self.recs)], axis=1)

    def ecef_vel(self, t_abs) -> np.ndarray:
        t = np.atleast_1d(np.asarray(t_abs, dtype=float))
        return (self.ecef(t + self.H) - self.ecef(t - self.H)) / (2 * self.H)
