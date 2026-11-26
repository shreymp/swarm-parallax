"""WGS-84 geodetic/ECEF conversions and a local east-north-up (ENU) frame."""

from __future__ import annotations

import numpy as np

WGS84_A = 6378137.0
WGS84_F = 1.0 / 298.257223563
WGS84_E2 = WGS84_F * (2.0 - WGS84_F)


def geodetic_to_ecef(lat_deg: float, lon_deg: float, h: float) -> np.ndarray:
    lat, lon = np.radians(lat_deg), np.radians(lon_deg)
    n = WGS84_A / np.sqrt(1.0 - WGS84_E2 * np.sin(lat) ** 2)
    return np.array([
        (n + h) * np.cos(lat) * np.cos(lon),
        (n + h) * np.cos(lat) * np.sin(lon),
        (n * (1.0 - WGS84_E2) + h) * np.sin(lat),
    ])


def enu_rotation(lat_deg: float, lon_deg: float) -> np.ndarray:
    """Rows are the east, north, up unit vectors in ECEF; enu = R @ (ecef - origin)."""
    lat, lon = np.radians(lat_deg), np.radians(lon_deg)
    sl, cl, so, co = np.sin(lat), np.cos(lat), np.sin(lon), np.cos(lon)
    return np.array([
        [-so, co, 0.0],
        [-sl * co, -sl * so, cl],
        [cl * co, cl * so, sl],
    ])


class LocalFrame:
    """Earth-fixed ENU frame anchored at a site (all simulation geometry lives here)."""

    def __init__(self, lat_deg: float, lon_deg: float, h: float = 0.0):
        self.lat, self.lon, self.h = lat_deg, lon_deg, h
        self.origin = geodetic_to_ecef(lat_deg, lon_deg, h)
        self.R = enu_rotation(lat_deg, lon_deg)

    def ecef_to_enu(self, xyz: np.ndarray) -> np.ndarray:
        return (np.asarray(xyz) - self.origin) @ self.R.T

    def ecef_vec_to_enu(self, v: np.ndarray) -> np.ndarray:
        return np.asarray(v) @ self.R.T


def elevation_azimuth(los_enu: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Elevation and azimuth (degrees) of ENU line-of-sight vectors (..., 3)."""
    los = np.asarray(los_enu)
    horiz = np.hypot(los[..., 0], los[..., 1])
    el = np.degrees(np.arctan2(los[..., 2], horiz))
    az = np.degrees(np.arctan2(los[..., 0], los[..., 1])) % 360.0
    return el, az
