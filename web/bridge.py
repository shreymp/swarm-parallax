"""What the browser demo calls (through Pyodide). Plain JSON in and out; numpy and scipy only."""

import json
from functools import lru_cache

import numpy as np
from scipy import stats
from scipy.interpolate import PchipInterpolator

from swarm_parallax.demo import CONSTELLATIONS, EPOCHS, setup
from swarm_parallax.experiment import analytic, signal_residual
from swarm_parallax.montecarlo import Simulator
from swarm_parallax.sources import P1Source

BINS = np.geomspace(20, 20000, 49)
CURVE_KM = np.geomspace(1, 100, 81)
NODES_KM = np.geomspace(1, 100, 6)


def options():
    return json.dumps(dict(epochs=list(EPOCHS), constellations=list(CONSTELLATIONS)))


def _azimuth(v):
    return np.arctan2(v[:, 0], v[:, 1]).tolist()         # clockwise from north (ENU)


def _key(p):
    return (p["epoch"], p["gnss"], float(p["turn"]), float(p["sv"]), float(p["east"]), float(p["north"]))


@lru_cache(maxsize=512)
def _node(key, k):
    g, det = setup(*key[:4])
    a = analytic(det, g, P1Source(g, NODES_KM[k] * 1e3, ref_offset=(key[4], key[5], 0.0)))
    return a["lam"], a["lam_c"]


def node(params, k):
    """Compute (and cache) one exact point of the distance curve."""
    _node(_key(json.loads(params)), int(k))
    return "{}"


def curve(params):
    """P_D against distance. lambda is so smooth in log-log that a few exact points are enough: the
    interpolated P_D agrees with the exact one to 0.001 (tests/test_web.py)."""
    key = _key(json.loads(params))
    lam = np.array([_node(key, k) for k in range(len(NODES_KM))])
    _, det = setup(*key[:4])
    li = np.exp(PchipInterpolator(np.log(NODES_KM), np.log(lam))(np.log(CURVE_KM)))
    return json.dumps(dict(km=CURVE_KM.tolist(), pd=det.pd(li[:, 0], li[:, 1])[2].tolist(), lam=li[:, 0].tolist()))


def evaluate(params, full=True):
    """full=False skips the Monte Carlo windows, for use while dragging."""
    p = json.loads(params)
    *scene, east, north = _key(p)
    g, det = setup(*scene)
    src = P1Source(g, float(p["d"]) * 1e3, ref_offset=(east, north, 0.0))
    r, d2, nf, view = signal_residual(det, g, src)
    lam, lam_c = det.scores(r)
    rc = r[: det.n_obs].reshape(g.sc.K, g.N, g.M) * g.sc.sigma_rho
    j = int(np.argmax(np.sum(rc ** 2, axis=(0, 1))))     # the satellite with the largest trace
    c = g.centre(0.0)[0]
    out = dict(lam=float(lam), lam_c=float(lam_c), pd=float(det.pd(lam, lam_c)[2]), dof=det.dof, thr=float(det.thr),
               svs=g.svs, sat_az=_azimuth(g.sat_pos(0.0)[0] - c), tx_az=_azimuth(src._tx(np.array([0.0]))[0] - c),
               q=g.q_body[:, :2].tolist(), bowl=(rc[0, :, j] * 100).tolist(), bowl_sat=g.svs[j],
               noise_cm=g.sc.sigma_rho * 100)
    if full:
        mc = Simulator(g, det, src, baselines=False).run(300, np.random.default_rng(0))
        hist = np.histogram(np.clip(mc.T, BINS[0], BINS[-1] * 0.999), BINS)[0] / len(mc.T)
        out.update(pd_mc=float(mc.alarm.mean()), bins=BINS.tolist(), hist=hist.tolist(),
                   null=np.diff(stats.chi2(det.dof).cdf(BINS)).tolist())
    return json.dumps(out)
