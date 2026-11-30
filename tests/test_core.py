"""Gate checks for M1 (geometry, magnitudes) and the detector's construction."""

from datetime import datetime

import numpy as np
import pytest

from swarm_parallax.detector import Detector, NuisanceConfig, defender_view, lambda_required, with_view, STEPS
from swarm_parallax.experiment import analytic, signal_residual
from swarm_parallax.measurements import add_nuisances, draw_nuisances, noise_free
from swarm_parallax.scenario import Geometry, Scenario
from swarm_parallax.sources import P1Source, P3Source, SatelliteSource
from synthetic_sky import synthetic_sky


@pytest.fixture(scope="module")
def geom():
    return Geometry(Scenario())


@pytest.fixture(scope="module")
def det(geom):
    return Detector(geom)


def test_orbit_radii(geom):
    r = np.linalg.norm(geom.orbits.ecef(geom.sc.t0_gps)[0], axis=1)
    assert np.all(np.abs(r / 1e3 - 26560) < 700)      # e <= 0.02


def test_bowl_magnitudes():
    d = 5000.0
    q = Geometry(Scenario()).q_body * [1, 1, 0]
    P = np.array([0, 0, d])
    bowl = np.linalg.norm(P - q, axis=1) - d
    assert abs(bowl.max() - 0.405) < 1e-3                # corners: 0.40 m
    assert abs(45 ** 2 / (2 * d) - 0.2025) < 1e-9        # edge: 0.20 m


def test_lambda_required():
    assert abs(lambda_required(64, 0.5, 2 ** -9, 1) - 38.4) < 0.05    # paper's value (full FRR)
    assert abs(lambda_required(64, 0.5, 2 ** -9, 2) - 41.68) < 0.05   # with the Bonferroni split


def test_rank(geom, det):
    assert det.dof == det.dof_c == 8 * geom.M             # 8 source parameters per satellite


def test_null_residual_zero(geom, det):
    nf = noise_free(geom, SatelliteSource(geom))
    r = det.residual(nf.rho, nf.rhodot)
    assert np.max(np.abs(r)) < 1e-9


def test_exact_shift_leaves_nothing(geom, det):
    r, *_ = signal_residual(det, geom, P3Source(geom))
    assert np.max(np.abs(r[: det.n_c])) * geom.sc.sigma_rho < 1e-6
    assert np.max(np.abs(r[det.n_c:])) * geom.sc.sigma_v < 4e-6


def test_projection_exact_under_huge_nuisances(geom, det):
    rng = np.random.default_rng(1)
    nf = noise_free(geom, P1Source(geom, 5000.0))
    r_clean = det.residual(nf.rho, nf.rhodot)
    nu = draw_nuisances(rng, geom.sc.K, geom.N, geom.M, geom.S, scale=1.0)
    rho, rhodot = add_nuisances(nf, nu, geom.sys_idx)
    r_dirty = det.residual(rho, rhodot)
    # lags are absorbed only to the extent the defender's z matches the received signal's z
    nu0 = nu.__class__(nu.b, nu.bdot, nu.delta, nu.f, np.zeros_like(nu.lag))
    rho0, rhodot0 = add_nuisances(nf, nu0, geom.sys_idx)
    assert np.max(np.abs(det.residual(rho0, rhodot0) - r_clean)) < 1e-6
    assert np.max(np.abs(r_dirty - r_clean)) < 1e-3


def test_doppler_trace_vanishes_straight_A1(geom, det):
    r, *_ = signal_residual(det, geom, P1Source(geom, 5000.0, mode="A1"))
    # paper: "below 1e-5 m/s"; ours ~3e-5 m/s (orbital part of the transmitters' sideways motion),
    # under 1% of even the precise Doppler noise (see REPRODUCTION.md)
    assert np.max(np.abs(r[det.n_c:])) * geom.sc.sigma_v < 1e-4


def test_step_sensitivity(geom):
    a = analytic(Detector(geom), geom, P1Source(geom, 5000.0))
    b = analytic(Detector(geom, steps=STEPS / 2), geom, P1Source(geom, 5000.0))
    assert abs(a["lam"] / b["lam"] - 1) < 1e-3 and abs(a["lam_c"] / b["lam_c"] - 1) < 1e-3


def test_noise_free_fix_centroid_shift(geom, det):
    _, d2, nf, view = signal_residual(det, geom, P1Source(geom, 5000.0))
    shift = (view.xhat - nf.x).mean(axis=(0, 1))
    assert np.allclose(shift, [1000.0, 0.0, 0.0], atol=0.5)


def test_two_constellations():
    g = Geometry(Scenario(systems=("G", "E"), max_sats=None))
    det = Detector(g)
    assert g.S == 2 and det.dof == det.dof_c == 8 * g.M


def test_other_dates_and_missing_dates():
    day = datetime(2027, 3, 14)
    g = Geometry(Scenario(t0_utc=datetime(2027, 3, 14, 9)), synthetic_sky(3, day))
    assert g.M >= 6 and Detector(g).dof == 8 * g.M
    with pytest.raises(ValueError, match="2031"):
        Geometry(Scenario(t0_utc=datetime(2031, 1, 1)))
