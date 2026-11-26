"""Gate checks for M2 (null distribution) and the Monte Carlo shortcuts."""

import numpy as np
import pytest
from scipy import stats

from swarm_parallax.detector import Detector
from swarm_parallax.montecarlo import Simulator
from swarm_parallax.scenario import Geometry, Scenario
from swarm_parallax.sources import P1Source, SatelliteSource


@pytest.fixture(scope="module")
def setup():
    g = Geometry(Scenario(turn_rate_deg=5.0, sigma_v=0.005))
    return g, Detector(g)


def test_null_is_chi2(setup):
    g, det = setup
    null = Simulator(g, det, SatelliteSource(g), baselines=False, sat_offsets=True).run(4000, np.random.default_rng(7))
    assert stats.kstest(null.T, stats.chi2(det.dof).cdf).pvalue > 1e-3
    assert stats.kstest(null.Tc, stats.chi2(det.dof_c).cdf).pvalue > 1e-3
    assert null.alarm.sum() <= 20          # nominal 7.8 alarms in 4000; P(>=20) ~ 1e-4


def test_noisy_fixes_do_not_matter(setup):
    g, det = setup
    sim = Simulator(g, det, P1Source(g, 5000.0), baselines=False)
    a = sim.run(200, np.random.default_rng(3))
    b = sim.run(200, np.random.default_rng(3), noisy_fixes=True)
    assert np.max(np.abs(a.T - b.T) / a.T) < 1e-3
    assert np.max(np.abs(a.Tc - b.Tc) / a.Tc) < 1e-3


def test_moving_ref_null_and_rank():
    g = Geometry(Scenario(turn_rate_deg=5.0, sigma_v=0.05, K=30))
    det = Detector(g, moving_ref=True)
    assert det.dof == 64 and det.dof_c == 64
    null = Simulator(g, det, SatelliteSource(g), baselines=False, sat_offsets=True).run(4000, np.random.default_rng(9))
    assert stats.kstest(null.T, stats.chi2(det.dof).cdf).pvalue > 1e-3
    assert stats.kstest(null.Tc, stats.chi2(det.dof_c).cdf).pvalue > 1e-3
    assert null.alarm.sum() <= 20
