"""A made-up constellation, so the maths can be tested without any downloaded orbit file.

Circular-ish orbits at GPS and Galileo radii, 55.5 deg inclination, evenly spread, with one broadcast
record per satellite every 2 h. The records go through the real Ephemeris and Kepler code.
"""

from datetime import datetime, timedelta

import numpy as np

from swarm_parallax.orbits import GPS_EPOCH, MU, WEEK, Ephemeris
from swarm_parallax.rinex import NavRecord

ZERO = ("IDOT", "Crs", "Crc", "Cuc", "Cus", "Cic", "Cis", "DeltaN", "OmegaDot", "omega", "health")
#          system, planes, satellites per plane, semi-major axis (m)
SHELLS = (("G", 6, 5, 26560e3), ("E", 3, 9, 29600e3))


def synthetic_sky(seed: int = 0, day: datetime = datetime(2026, 10, 1)) -> Ephemeris:
    """Deterministic; `seed` turns the constellation to give a different sky."""
    records = []
    for system, planes, per, a in SHELLS:
        n = np.sqrt(MU[system] / a ** 3)
        for pl in range(planes):
            for k in range(per):
                for h in range(0, 24, 2):
                    toc = day + timedelta(hours=h)
                    s = (toc - GPS_EPOCH).total_seconds()
                    week = s // WEEK
                    p = dict.fromkeys(ZERO, 0.0)
                    p.update(sqrtA=np.sqrt(a), e=0.005, i0=np.radians(55.5), Week=week, Toe=s - week * WEEK, DataSrc=517.0,
                             Omega0=2 * np.pi * pl / planes + 0.07 * seed,
                             M0=2 * np.pi * (k / per + pl / (planes * per)) + 0.08 * seed + n * h * 3600)
                    records.append(NavRecord(f"{system}{pl * per + k + 1:02d}", toc, (0.0, 0.0, 0.0), p))
    return Ephemeris(records)
