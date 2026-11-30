"""The paper's numbers, on the bundled orbit file. Monte Carlo comparisons are in REPRODUCTION.md."""

import hashlib
from datetime import datetime

import numpy as np
import pytest

from swarm_parallax.detector import Detector
from swarm_parallax.experiment import analytic
from swarm_parallax.frames import elevation_azimuth
from swarm_parallax.orbits import utc_to_gps_seconds
from swarm_parallax.scenario import DEFAULT_NAV, Geometry, Scenario, load_ephemeris
from swarm_parallax.sources import P1Source

pytestmark = pytest.mark.paper
EPOCHS = (datetime(2026, 10, 1, 3), datetime(2026, 10, 1, 15))


def test_bundled_orbit_file_is_unmodified():
    assert hashlib.sha256(DEFAULT_NAV.read_bytes()).hexdigest() == \
        "34d4e2edab82ef80d2fc044ffe464b97376a74c835ece0d799db6bc2c6ee1fc9"


def test_visibility_counts_match_paper():
    eph = load_ephemeris()
    g = Geometry(Scenario())
    counts = []
    for k in range(48):
        t = utc_to_gps_seconds(datetime(2026, 10, 1)) + 1800 * k
        svs = [s for s in eph.svs(("G",)) if eph.record_at(s, t) is not None]
        p = g.frame.ecef_to_enu(eph.frozen(svs, t).ecef(t)[0])
        counts.append(int((elevation_azimuth(p)[0] > 15).sum()))
    assert min(counts) == 6 and max(counts) == 10       # paper: "6-10 satellites above 15 deg"


def test_degrees_of_freedom():
    det = Detector(Geometry(Scenario()))
    assert det.dof == det.dof_c == 64


@pytest.mark.parametrize("turn, sv, paper", [
    (0.0, 0.05, (25.2, 45.9)),        # paper Table 6: moving swarm, UWB shape
    (5.0, 0.05, (44.3, 66.9)),        # turn, ordinary Doppler
    (5.0, 0.005, (1281.0, 3253.0)),   # turn, precise Doppler
])
def test_noncentrality_matches_ablation_table(turn, sv, paper):
    for t0, want in zip(EPOCHS, paper):
        g = Geometry(Scenario(t0_utc=t0, turn_rate_deg=turn, sigma_v=sv))
        assert analytic(Detector(g), g, P1Source(g, 5000.0))["lam"] == pytest.approx(want, rel=0.025)


def test_distance_law():
    g = Geometry(Scenario())
    det = Detector(g)
    lam = [analytic(det, g, P1Source(g, d))["lam"] for d in (2e3, 1e5)]
    assert np.log(lam[1] / lam[0]) / np.log(50) == pytest.approx(-2.0, abs=0.003)
