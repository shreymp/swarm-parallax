"""M6 gate checks: adaptive attacker plumbing, slow takeover source, ground array (mirror law),
and the whitened test under correlated noise."""

import numpy as np
from scipy import stats

from swarm_parallax.adaptive import Attacker
from swarm_parallax.detector import Detector
from swarm_parallax.experiment import analytic, fixes_noise_free
from swarm_parallax.measurements import noise_free
from swarm_parallax.montecarlo import Simulator
from swarm_parallax.scenario import Geometry, Scenario
from swarm_parallax.sources import P1Source, P2Source, SatelliteSource, TakeoverSource


def _g(**kw):
    return Geometry(Scenario(**kw))


def test_attacker_origin_is_gnss_wasp():
    g = _g()
    det = Detector(g)
    A = Attacker(g, det, range_from_centre=True)
    lam, lam_c = A.lams(np.zeros(len(A.bound)))
    ref = analytic(det, g, P1Source(g, 5000.0))
    assert np.isclose(lam, ref["lam"], rtol=1e-9) and np.isclose(lam_c, ref["lam_c"], rtol=1e-9)


def test_range_from_centre_keeps_range():
    g = _g()
    rng = np.random.default_rng(0)
    src = P1Source(g, 5000.0, extra_dir=rng.uniform(-0.2, 0.2, (g.M, 2)), ref_offset=(200.0, -200.0, 200.0),
                   range_from_centre=True)
    tau = np.array([0.0, 4.5, 9.0])
    T = src._tx(tau)
    r = np.linalg.norm(T - g.centre(tau)[:, None, :], axis=-1)
    assert np.allclose(r, 5000.0, atol=1e-6)


def test_takeover_source_switches_and_grows():
    g = _g()
    src = TakeoverSource(g, 5000.0, t_start=4.5, rate=1.0)
    P, Pd, dl, dld = src.state(g.sc.tau)
    Ps = g.sat_pos(g.sc.tau)
    assert np.allclose(P[:5], Ps[:5]) and np.allclose(dl[:5], 0.0)
    assert np.all(np.linalg.norm(P[5:] - Ps[5:], axis=-1) > 1e6)   # transmitters, not satellites
    assert np.allclose(src.p1._D(np.array([9.0]))[0], [4.5, 0.0, 0.0])


def test_ground_array_mirror_law():
    for h, lam_min in ((1.0, 50.0), (0.0, None)):
        g = _g(height_levels=(-h, 0.0, h))
        src = P2Source(g)
        nf = noise_free(g, src)
        x, _ = fixes_noise_free(g, nf, guess_offset=src.D)
        i, j = np.triu_indices(g.N, 1)
        dd = np.linalg.norm(x[:, i] - x[:, j], axis=-1) - np.linalg.norm(nf.x[:, i] - nf.x[:, j], axis=-1)
        assert np.abs(dd).max() < 1e-6                                    # distances preserved exactly
        dz = x[..., 2] - x[..., 2].mean(1, keepdims=True)
        assert np.allclose(dz, -(nf.x[..., 2] - nf.x[..., 2].mean(1, keepdims=True)), atol=1e-6)  # heights mirrored
        lam = analytic(Detector(g), g, src)["lam"]
        assert (lam > lam_min) if lam_min else (lam < 1e-6)


def test_whitened_null_is_chi2():
    g = _g()
    det = Detector(g, tau_c=5.0)
    ts = Simulator(g, det, SatelliteSource(g), baselines=False, tau_c=5.0).run(3000, np.random.default_rng(3))
    assert stats.kstest(ts.T, stats.chi2(det.dof).cdf).pvalue > 1e-3
    white = Detector(g)
    tw = Simulator(g, white, SatelliteSource(g), baselines=False, tau_c=5.0).run(500, np.random.default_rng(4))
    assert tw.alarm.mean() > 0.5                                          # white threshold no longer holds
