"""M6: the other ways to spoof a whole swarm (paper Sec. 7.7, Table "p3", Fig. "p3").

P0 single transmitter at 5 km, P2 ideal ground array (mirror law) at height spreads +-1, +-0.3 m and
flat, P3 exact common shift. 16 drones, 10 s, lowest P_D over manoeuvres (straight, 5, 10 deg/s)
and sigma_v (0.05, 0.005), at 03:00 and 15:00 UTC. Monte Carlo (2000 windows, combined test) next to
the analytic value. Also: P2 against height spread (analytic, worst case), and the largest change of
any inter-drone distance between the drones' own fixes and the truth (distance-based checks).
"""

import json
import sys
import time
import zlib

import numpy as np

from common import FIGS, RESULTS, save_json, scenario
from swarm_parallax.detector import Detector
from swarm_parallax.experiment import analytic, fixes_noise_free
from swarm_parallax.measurements import noise_free
from swarm_parallax.montecarlo import Simulator
from swarm_parallax.scenario import Geometry
from swarm_parallax.sources import P0Source, P1Source, P2Source, P3Source

N_MC = 2000
MANS = ("straight", "turn5", "turn10")
SVS = (0.05, 0.005)
EPOCHS = ("03:00", "15:00")
ROWS = [  # label, source factory, height levels
    ("P0 single transmitter, 5 km", lambda g: P0Source(g, 5000.0), (-3.0, 0.0, 3.0)),
    ("P1 GNSS-WASP, 5 km", lambda g: P1Source(g, 5000.0), (-3.0, 0.0, 3.0)),
    ("P2 ground array, heights ±1 m", lambda g: P2Source(g), (-1.0, 0.0, 1.0)),
    ("P2 ground array, heights ±0.3 m", lambda g: P2Source(g), (-0.3, 0.0, 0.3)),
    ("P2 ground array, flat", lambda g: P2Source(g), (0.0, 0.0, 0.0)),
    ("P3 exact shift", lambda g: P3Source(g), (-3.0, 0.0, 3.0)),
]
PAPER = {"P0 single transmitter, 5 km": "1.00 / 1.00", "P2 ground array, heights ±1 m": "1.00 / 1.00",
         "P2 ground array, heights ±0.3 m": "0.08 / 0.02", "P2 ground array, flat": "0.00",
         "P3 exact shift": "0.00", "P1 GNSS-WASP, 5 km": "(Table S2)"}
SPREADS = np.array([0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 1.0, 1.25, 1.5])


def max_distance_change(g, src):
    nf = noise_free(g, src)
    x, _ = fixes_noise_free(g, nf, guess_offset=getattr(src, "D", np.zeros(3)))
    i, j = np.triu_indices(g.N, 1)
    return float(np.abs(np.linalg.norm(x[:, i] - x[:, j], axis=-1) - np.linalg.norm(nf.x[:, i] - nf.x[:, j], axis=-1)).max())


def table():
    res = {}
    for label, make, hl in ROWS:
        row = {}
        for ep in EPOCHS:
            cells = []
            for man in MANS:
                for sv in SVS:
                    g = Geometry(scenario("gps8", ep, man, sigma_v=sv, height_levels=hl))
                    det = Detector(g)
                    src = make(g)
                    a = analytic(det, g, src, guess_offset=getattr(src, "D", np.zeros(3)))
                    rng = np.random.default_rng(zlib.crc32(f"family {label} {ep} {man} {sv}".encode()))
                    mc = Simulator(g, det, src, baselines=False).run(N_MC, rng)
                    cells.append(dict(manoeuvre=man, sigma_v=sv, lam=a["lam"], lam_c=a["lam_c"], pd_analytic=a["pd_comb"],
                                      pd_mc=float(mc.alarm.mean()), max_dist_change=max_distance_change(g, src)))
            worst = min(cells, key=lambda c: c["pd_mc"])
            row[ep] = dict(cells=cells, pd_mc_min=worst["pd_mc"], pd_analytic_min=min(c["pd_analytic"] for c in cells),
                           worst=f"{worst['manoeuvre']}, {worst['sigma_v']}",
                           lam_min=min(c["lam"] for c in cells),
                           max_dist_change=max(c["max_dist_change"] for c in cells))
        row["paper"] = PAPER[label]
        res[label] = row
        print(f"{label:34s} P_D MC min {row['03:00']['pd_mc_min']:.3f} / {row['15:00']['pd_mc_min']:.3f} "
              f"(analytic {row['03:00']['pd_analytic_min']:.3f} / {row['15:00']['pd_analytic_min']:.3f}; "
              f"lam_min {row['03:00']['lam_min']:.3g})  max dist change {row['03:00']['max_dist_change']:.2e} m   "
              f"paper {PAPER[label]}", flush=True)
    return res


def spread_sweep():
    out = {}
    for ep in EPOCHS:
        dets = {}
        pd = np.zeros(len(SPREADS))
        for k, h in enumerate(SPREADS):
            vals = []
            for man in MANS:
                for sv in SVS:
                    g = Geometry(scenario("gps8", ep, man, sigma_v=sv, height_levels=(-h, 0.0, h)))
                    det = Detector(g)
                    vals.append(analytic(det, g, P2Source(g), guess_offset=(1000.0, 0.0, 0.0))["pd_comb"])
            pd[k] = min(vals)
        out[ep] = pd
        print(ep, "P2 worst-case P_D vs spread", dict(zip(SPREADS.round(2).tolist(), pd.round(3).tolist())), flush=True)
    return out


def figure(sweep):
    from swarm_parallax.plotting import MUTED, SERIES, plt, style
    style()
    fig, ax = plt.subplots(figsize=(5.2, 3.4))
    for k, ep in enumerate(EPOCHS):
        ax.plot(SPREADS, sweep[ep], color=SERIES[k], lw=2, marker="o", ms=4, label=f"{ep} UTC")
    ax.axvspan(0.3, 1.0, color=MUTED, alpha=0.12, lw=0)
    ax.text(1.25, 0.55, "shaded: the paper's\ntransition, ±0.3 to ±1 m", ha="center", va="center", fontsize=8, color=MUTED)
    ax.set_xlabel("height spread of the swarm, ± (m)")
    ax.set_ylabel("P_D, worst case over manoeuvre and σv")
    ax.set_title("Ideal ground array (P2): the mirror law at work", loc="left")
    ax.set_ylim(-0.02, 1.02)
    ax.legend(frameon=False, loc="lower right")
    fig.tight_layout()
    fig.savefig(FIGS / "m6_p2_spread.png", dpi=200)
    print("wrote results/figures/m6_p2_spread.png")


def main():
    t0 = time.time()
    res = dict(table=table())
    sweep = spread_sweep()
    res["spread"] = dict(spreads=SPREADS, pd_min=sweep)
    save_json("m6_family", res)
    figure(sweep)
    print(f"done in {time.time() - t0:.0f}s")


if __name__ == "__main__":
    if "--fig" in sys.argv:          # redraw from the saved JSON
        d = json.loads((RESULTS / "m6_family.json").read_text())["spread"]["pd_min"]
        figure({k: np.array(v) for k, v in d.items()})
    else:
        main()
