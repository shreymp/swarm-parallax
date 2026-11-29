"""M6: time-correlated noise and the whitened test (paper Sec. 5.4, 7.4, Figs. "corr" and "frr").

True noise: first-order Gauss-Markov on every pseudorange and range-rate series, correlation time
tau_c, same marginal sigma. Defender: the GLS (whitened) test with an assumed tau_c
(Detector(tau_c=...)), or the white test.

  * FRR of the white test under correlated noise, and of the whitened test with tau_c right
    (2000 legitimate windows per cell);
  * P_D of the whitened test (tau_c right) at 5 km, A1, 16 drones, 10 s and 30 s windows
    (Monte Carlo, 1000 / 500 windows, combined test; analytic next to it);
  * FRR when the assumed tau_c is half or twice the truth, pooled over conditions and epochs.
"""

import time
import zlib

import numpy as np

from common import FIGS, save_json, scenario
from swarm_parallax.detector import Detector
from swarm_parallax.experiment import analytic
from swarm_parallax.montecarlo import Simulator
from swarm_parallax.scenario import Geometry
from swarm_parallax.sources import P1Source, SatelliteSource

TAUS = [0.0, 2.0, 5.0, 10.0, 30.0]
WINDOWS = {10: 1000, 30: 500}          # K -> attack trials
N_NULL = 2000
CONDS = [("straight", 0.05), ("straight", 0.005), ("turn5", 0.05), ("turn5", 0.005)]
EPOCHS = ("03:00", "15:00")


def seed(*a):
    return np.random.default_rng(zlib.crc32(" ".join(map(str, a)).encode()))


def detection():
    rows = []
    for K, n_att in WINDOWS.items():
        for ep in EPOCHS:
            for man, sv in CONDS:
                g = Geometry(scenario("gps8", ep, man, sigma_v=sv, K=K))
                white = Detector(g)
                for tc in TAUS:
                    det = white if tc == 0 else Detector(g, tau_c=tc)
                    src = P1Source(g, 5000.0)
                    a = analytic(det, g, src)
                    att = Simulator(g, det, src, baselines=False, tau_c=tc).run(n_att, seed("att", K, ep, man, sv, tc))
                    null_w = Simulator(g, det, SatelliteSource(g), baselines=False, tau_c=tc).run(
                        N_NULL, seed("null", K, ep, man, sv, tc))
                    row = dict(K=K, epoch=ep, manoeuvre=man, sigma_v=sv, tau_c=tc, lam=a["lam"], lam_c=a["lam_c"],
                               pd_analytic=a["pd_comb"], pd_mc=float(att.alarm.mean()), frr_whitened=float(null_w.alarm.mean()))
                    if tc > 0:
                        nw = Simulator(g, white, SatelliteSource(g), baselines=False, tau_c=tc).run(
                            N_NULL, seed("nullwhite", K, ep, man, sv, tc))
                        row["frr_white_test"] = float(nw.alarm.mean())
                    rows.append(row)
                    print(f"K={K} {ep} {man:8s} σv {sv:<5} τc {tc:>4}: P_D MC {row['pd_mc']:.3f} (analytic "
                          f"{row['pd_analytic']:.3f}, λ {row['lam']:.1f}/{row['lam_c']:.1f})  FRR whitened "
                          f"{row['frr_whitened']:.4f}  white test {row.get('frr_white_test', float('nan')):.3f}", flush=True)
    return rows


def mismatch():
    out = []
    for tc in TAUS[1:]:
        for fac in (0.5, 1.0, 2.0):
            alarms = []
            for ep in EPOCHS:
                for man, sv in CONDS:
                    g = Geometry(scenario("gps8", ep, man, sigma_v=sv, K=10))
                    det = Detector(g, tau_c=tc * fac)
                    ts = Simulator(g, det, SatelliteSource(g), baselines=False, tau_c=tc).run(
                        N_NULL, seed("mismatch", ep, man, sv, tc, fac))
                    alarms.append(ts.alarm.mean())
            out.append(dict(tau_c=tc, assumed_factor=fac, frr_min=float(min(alarms)), frr_max=float(max(alarms)),
                            frr_pooled=float(np.mean(alarms))))
            print(f"mismatch τc {tc:>4} assumed x{fac}: FRR {min(alarms):.4f}-{max(alarms):.4f}", flush=True)
    return out


def figure(rows):
    from swarm_parallax.plotting import SERIES, plt, style
    style()
    fig, axes = plt.subplots(2, 2, figsize=(9.0, 6.0), sharex=True, sharey=True)
    labels = {("straight", 0.05): "straight, σv 0.05", ("straight", 0.005): "straight, σv 0.005",
              ("turn5", 0.05): "turn 5°/s, σv 0.05", ("turn5", 0.005): "turn 5°/s, σv 0.005"}
    for a, ep in enumerate(EPOCHS):
        for b, K in enumerate(WINDOWS):
            ax = axes[a, b]
            for c, cond in enumerate(CONDS):
                sel = [r for r in rows if r["K"] == K and r["epoch"] == ep and (r["manoeuvre"], r["sigma_v"]) == cond]
                x = [r["tau_c"] for r in sel]
                ax.plot(x, [r["pd_mc"] for r in sel], color=SERIES[c], lw=2, marker="o", ms=4, label=labels[cond])
            ax.set_title(f"{K} s window, {ep} UTC", loc="left")
            ax.set_ylim(-0.02, 1.02)
            ax.set_xticks(TAUS)
            if a == 1:
                ax.set_xlabel("noise correlation time τc (s), known to the defender")
            if b == 0:
                ax.set_ylabel("P_D, whitened test, 5 km")
    axes[0, 0].legend(frameon=False, loc="center right", fontsize=8)
    fig.tight_layout()
    fig.savefig(FIGS / "m6_corr.png", dpi=200)
    print("wrote results/figures/m6_corr.png")


def main():
    t0 = time.time()
    rows = detection()
    mm = mismatch()
    save_json("m6_corr", dict(rows=rows, mismatch=mm))
    figure(rows)
    print(f"done in {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
