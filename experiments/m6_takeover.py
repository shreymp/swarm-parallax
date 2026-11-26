"""M6: slow takeover (paper Sec. 7.6 and Table "takeover").

The attacker captures the swarm at t_to and grows the offset at 1 m/s from zero; the swarm tests a
sliding 10 s window every second, at a per-window FRR of 1/3600 (about one false alarm per hour).

Conventions (stated, not taken from the paper):
  * one continuous stream per run, 69 epochs at 1 s; white noise, tracking lags and the UWB shape
    error belong to the stream, so overlapping windows share them (clocks are drawn per window;
    they are projected out exactly);
  * takeover at t_to = 9.5 s, between epochs, so the first tested window (epochs 1-10) holds one
    spoofed epoch; the detection delay is the last epoch of the first alarming window minus t_to
    (0.5, 1.5, ... s; the paper's delays are half-integers too), and the offset at alarm is 1 m/s
    times that delay. 59 windows are tested ("detected within 59 s");
  * each window's geometry is built at its own start time with the heading the turn has reached,
    and the swarm restarted at the site: the relative geometry is right, the absolute drift of a
    few hundred metres over the minute is ignored;
  * the paper's table used the joint test alone at FRR 1/3600 (its caption says so); we report that
    and, as an extension, the combined test (each part at 1/7200).
"""

import sys
import time
import zlib
from datetime import timedelta

import numpy as np
from scipy import stats

from common import save_json, scenario
from swarm_parallax.detector import Detector
from swarm_parallax.montecarlo import Simulator
from swarm_parallax.scenario import Geometry
from swarm_parallax.sources import TakeoverSource

N_RUNS = 1000
N_WIN = 59
K = 10
T_TO = 9.5
FRR_WIN = 1.0 / 3600
CONDITIONS = [  # label, manoeuvre, sigma_v, d (km); paper Table "takeover" rows
    ("straight, 0.05, 2 km", "straight", 0.05, 2.0),
    ("straight, 0.05, 5 km", "straight", 0.05, 5.0),
    ("straight, 0.005, 5 km", "straight", 0.005, 5.0),
    ("turn 5°/s, 0.05, 5 km", "turn5", 0.05, 5.0),
    ("turn 5°/s, 0.005, 5 km", "turn5", 0.005, 5.0),
]
PAPER = {  # detected in 59 s, median delay, 90th pct delay
    "straight, 0.05, 2 km": (1.00, 4.5, 5.5),
    "straight, 0.05, 5 km": (0.99, 11.5, 24.9),
    "straight, 0.005, 5 km": (0.96, 20.5, 39.5),
    "turn 5°/s, 0.05, 5 km": (1.00, 8.5, 10.5),
    "turn 5°/s, 0.005, 5 km": (1.00, 1.5, 1.5),
}


def run_condition(label, man, sv, d_km, config="gps8", epoch="15:00", n=N_RUNS):
    base = scenario(config, epoch, man, sigma_v=sv, K=K)
    rng = np.random.default_rng(zlib.crc32(f"takeover {label} {config} {epoch}".encode()))
    probe = Geometry(base)
    N, M = probe.N, probe.M
    n_ep = N_WIN + K
    noise = dict(eps=rng.standard_normal((n, n_ep, N, M)) * base.sigma_rho,
                 epsd=rng.standard_normal((n, n_ep, N, M)) * sv,
                 lag=rng.uniform(0, base.lag_max, (n, N)),
                 X=rng.standard_normal((n, N, 3)) * base.sigma_X)
    T = np.zeros((n, N_WIN + 1))
    Tc = np.zeros((n, N_WIN + 1))
    for e in range(N_WIN + 1):           # window e covers stream epochs e .. e+K-1
        sc = scenario(config, epoch, man, sigma_v=sv, K=K,
                      t0_utc=base.t0_utc + timedelta(seconds=e),
                      heading_deg=base.heading_deg - base.turn_rate_deg * e)
        g = Geometry(sc)
        assert g.svs == probe.svs, "satellite set changed inside the stream"
        det = Detector(g)
        src = TakeoverSource(g, d_km * 1e3, t_start=T_TO - e)
        sl = dict(eps=noise["eps"][:, e:e + K], epsd=noise["epsd"][:, e:e + K], lag=noise["lag"], X=noise["X"])
        ts = Simulator(g, det, src, baselines=False).run_with_noise(sl, rng)
        T[:, e], Tc[:, e] = ts.T, ts.Tc
        if e == 0:
            dof, dof_c = det.dof, det.dof_c
    thr1 = stats.chi2.isf(FRR_WIN, dof)
    thr_j, thr_c = stats.chi2.isf(FRR_WIN / 2, dof), stats.chi2.isf(FRR_WIN / 2, dof_c)
    delays = (np.arange(N_WIN + 1) + K - 1) - T_TO          # last epoch of window e minus t_to
    out = {}
    for name, al in (("joint", T > thr1), ("combined", (T > thr_j) | (Tc > thr_c))):
        pre = al[:, 0]                                      # window 0 is entirely legitimate
        post = al[:, 1:]
        hit = post.any(axis=1)
        first = np.where(hit, post.argmax(axis=1) + 1, -1)
        dl = delays[first[hit]]
        out[name] = dict(detected=float(hit.mean()),
                         median_delay=float(np.median(dl)) if hit.any() else None,
                         p90_delay=float(np.percentile(dl, 90)) if hit.any() else None,
                         offset_at_alarm_median=float(np.median(dl) * 1.0) if hit.any() else None,
                         false_alarm_window0=float(pre.mean()))
    return out


def main():
    t0 = time.time()
    res = {}
    for label, man, sv, d_km in CONDITIONS:
        r = run_condition(label, man, sv, d_km)
        r["paper"] = dict(zip(("detected", "median_delay", "p90_delay"), PAPER[label]))
        res[label] = r
        j, c, p = r["joint"], r["combined"], PAPER[label]
        print(f"{label:24s} joint det {j['detected']:.3f} med/p90 {j['median_delay']}/{j['p90_delay']:.1f} s | "
              f"combined det {c['detected']:.3f} med/p90 {c['median_delay']}/{c['p90_delay']:.1f} s | "
              f"paper {p[0]:.2f} {p[1]}/{p[2]} s   ({time.time() - t0:.0f}s)", flush=True)
    save_json("m6_takeover", dict(n_runs=N_RUNS, frr_window=FRR_WIN, t_takeover=T_TO, results=res))


if __name__ == "__main__":
    main()
