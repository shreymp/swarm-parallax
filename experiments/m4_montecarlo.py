"""M4: Monte Carlo reproduction.

  table4  paper Table 4: P_D of our combined test and the baselines (B1/B1w/B1c, B2) on the same noisy
          windows, A1 attacker, 16 drones, 10 s; plus the GNSS-WASP 2x2 grid rows (100 m, 1 s at 10 Hz).
          Baseline thresholds: empirical quantiles of 20,000 legitimate windows per condition.
  tableS2 paper Table S2: P_D vs distance (2, 5, 10, 20 km), six manoeuvre/Doppler conditions.
  size    MC check of the swarm-size sweep at 5 km.
  day     paper Sec. 7.5: every 30 min over 2026-10-01, GPS alone and GPS+Galileo (analytic P_D,
          with an MC spot check), straight / turn ordinary / turn precise.
Each condition runs both constellation configs (gps8 = paper baseline, gps_gal = all GPS+Galileo).
"""

import sys
import time
from datetime import datetime, timedelta

import numpy as np

from common import FIGS, save_json, scenario
from swarm_parallax.detector import Detector
from swarm_parallax.experiment import analytic
from swarm_parallax.montecarlo import Simulator, detection_rates, empirical_thresholds
from swarm_parallax.plotting import INK2, MUTED, SERIES, plt, style
from swarm_parallax.scenario import Geometry, Scenario
from swarm_parallax.sources import P1Source, SatelliteSource

FRR = 2.0 ** -9
N_NULL = 20000
N_ATT = 2000
GRID = dict(shape_body=((50.0, 50.0, 0.0), (50.0, -50.0, 0.0), (-50.0, 50.0, 0.0), (-50.0, -50.0, 0.0)),
            speed=0.0, K=10, dt=0.1)


def _rng(*key):
    """Reproducible per-condition seed (crc32 of the key; Python's hash() is salted per process)."""
    import zlib
    return np.random.default_rng(zlib.crc32(repr(key).encode()))


def table4():
    rows = [("straight, σv 0.05", "straight", 0.05, 5e3, {}),
            ("straight, σv 0.005", "straight", 0.005, 5e3, {}),
            ("turn 5°/s, σv 0.05", "turn5", 0.05, 5e3, {}),
            ("turn 5°/s, σv 0.005", "turn5", 0.005, 5e3, {}),
            ("turn 5°/s, σv 0.005, 10 km", "turn5", 0.005, 10e3, {}),
            ("GNSS-WASP grid, static", "straight", 0.05, 5e3, GRID),
            ("GNSS-WASP grid, turn 10°/s", "turn10", 0.05, 5e3, GRID)]
    paper = {"straight, σv 0.05": ("≤0.03", "0.01/0.06", "0.18/0.59"),
             "straight, σv 0.005": ("≤0.05", "0.00/0.07", "0.14/0.61"),
             "turn 5°/s, σv 0.05": ("≤0.01", "0.00/0.02", "0.48/0.88"),
             "turn 5°/s, σv 0.005": ("≤0.01", "0.01/0.02", "1.00/1.00"),
             "turn 5°/s, σv 0.005, 10 km": ("<0.01", "0.00/0.01", "1.00/1.00"),
             "GNSS-WASP grid, static": ("≤0.15", "0.01/0.36", "0.09/0.69"),
             "GNSS-WASP grid, turn 10°/s": ("≤0.07", "0.02/0.34", "0.88/1.00")}
    out = []
    for config in ("gps8", "gps_gal"):
        for label, man, sv, d, extra in rows:
            r = dict(config=config, condition=label, d_km=d / 1e3, paper=paper[label])
            for epoch in ("03:00", "15:00"):
                t = time.time()
                g = Geometry(scenario(config, epoch, man, sigma_v=sv, **extra))
                det = Detector(g)
                null = Simulator(g, det, SatelliteSource(g)).run(N_NULL, _rng(config, label, epoch, "null"))
                thr = empirical_thresholds(null, FRR)
                att = Simulator(g, det, P1Source(g, d)).run(N_ATT, _rng(config, label, epoch, "att"))
                rates = detection_rates(att, thr)
                rates["B1max"] = max(rates["B1"], rates["B1w"], rates["B1c"])
                rates["frr_ours"] = float(null.alarm.mean())
                rates["analytic"] = analytic(det, g, P1Source(g, d))
                rates["dof"] = det.dof
                r[epoch] = rates
                print(f"{config:7s} {label:28s} {epoch}: ours {rates['ours']:.3f}  B1/B1w/B1c {rates['B1']:.3f}/"
                      f"{rates['B1w']:.3f}/{rates['B1c']:.3f}  B2 {rates['B2']:.3f}  (FRR {rates['frr_ours']:.4f},"
                      f" analytic {rates['analytic']['pd_comb']:.2f}, dof {det.dof}, {time.time() - t:.0f}s)")
            print(f"        paper: B1max {r['paper'][0]}, B2 {r['paper'][1]}, ours {r['paper'][2]}")
            out.append(r)
    return out


def tableS2():
    conds = [("straight, σv 0.05", "straight", 0.05), ("straight, σv 0.005", "straight", 0.005),
             ("turn 5°/s, σv 0.05", "turn5", 0.05), ("turn 5°/s, σv 0.005", "turn5", 0.005),
             ("turn 10°/s, σv 0.05", "turn10", 0.05), ("turn 10°/s, σv 0.005", "turn10", 0.005)]
    paper = {"straight, σv 0.05": ["1.00/1.00", "0.17/0.60", "0.01/0.03", "0.00/0.00"],
             "straight, σv 0.005": ["1.00/1.00", "0.13/0.53", "0.00/0.01", "0.00/0.00"],
             "turn 5°/s, σv 0.05": ["1.00/1.00", "0.47/0.86", "0.00/0.04", "0.00/0.00"],
             "turn 5°/s, σv 0.005": ["1.00/1.00", "1.00/1.00", "1.00/1.00", "0.95/1.00"],
             "turn 10°/s, σv 0.05": ["1.00/1.00", "0.98/1.00", "0.08/0.36", "0.00/0.01"],
             "turn 10°/s, σv 0.005": ["1.00/1.00", "1.00/1.00", "1.00/1.00", "1.00/1.00"]}
    out = []
    for config in ("gps8", "gps_gal"):
        for label, man, sv in conds:
            r = dict(config=config, condition=label, paper=paper[label])
            for epoch in ("03:00", "15:00"):
                g = Geometry(scenario(config, epoch, man, sigma_v=sv))
                det = Detector(g)
                pds = []
                for d in (2e3, 5e3, 10e3, 20e3):
                    att = Simulator(g, det, P1Source(g, d), baselines=False).run(N_ATT, _rng(config, label, epoch, d))
                    pds.append(float(att.alarm.mean()))
                r[epoch] = pds
            print(f"{config:7s} {label:22s} P_D @2/5/10/20 km: "
                  + "  ".join(f"{a:.2f}/{b:.2f}" for a, b in zip(r["03:00"], r["15:00"]))
                  + "   paper: " + "  ".join(paper[label]))
            out.append(r)
    return out


def size_mc():
    out = {}
    for config in ("gps8", "gps_gal"):
        for n in (2, 3, 4, 5, 6):
            for epoch in ("03:00", "15:00"):
                g = Geometry(scenario(config, epoch, "straight", n_rows=n, n_cols=n, spacing=90.0 / (n - 1)))
                det = Detector(g)
                att = Simulator(g, det, P1Source(g, 5e3), baselines=False).run(N_ATT, _rng(config, n, epoch))
                out[f"{config} {n}x{n} {epoch}"] = dict(mc=float(att.alarm.mean()),
                                                        analytic=analytic(det, g, P1Source(g, 5e3))["pd_comb"],
                                                        dof=det.dof)
                v = out[f"{config} {n}x{n} {epoch}"]
                print(f"size {config:7s} {n}x{n} {epoch}: MC {v['mc']:.3f}  analytic {v['analytic']:.3f}  dof {v['dof']}")
    return out


def day():
    conds = [("straight, σv 0.05", "straight", 0.05, 5e3), ("turn 5°/s, σv 0.05", "turn5", 0.05, 5e3),
             ("turn 5°/s, σv 0.005", "turn5", 0.005, 5e3), ("turn 5°/s, σv 0.005, 10 km", "turn5", 0.005, 10e3)]
    configs = {"GPS": dict(systems=("G",), max_sats=None), "GPS+Galileo": dict(systems=("G", "E"), max_sats=None)}
    out = {}
    for cname, ckw in configs.items():
        for label, man, sv, d in conds:
            pds, ms, mc = [], [], []
            for k in range(48):
                t0 = datetime(2026, 10, 1) + timedelta(minutes=30 * k)
                tr = {"straight": 0.0, "turn5": 5.0}[man]
                g = Geometry(Scenario(t0_utc=t0, turn_rate_deg=tr, sigma_v=sv, **ckw))
                det = Detector(g)
                a = analytic(det, g, P1Source(g, d))
                pds.append(a["pd_comb"])
                ms.append(g.M)
                if k % 6 == 0:   # MC spot check every 3 h
                    att = Simulator(g, det, P1Source(g, d), baselines=False).run(500, _rng(cname, label, k))
                    mc.append((k, float(att.alarm.mean()), a["pd_comb"]))
            pds = np.array(pds)
            out[f"{cname}|{label}"] = dict(pd=pds, n_sats=ms, median=float(np.median(pds)), min=float(pds.min()),
                                           mc_spot=mc)
            print(f"day {cname:12s} {label:28s} P_D median {np.median(pds):.2f} min {pds.min():.2f}  "
                  f"(sats {min(ms)}-{max(ms)}); MC spot |MC-analytic| max "
                  f"{max(abs(a - b) for _, a, b in mc):.2f}")
    return out


def plot_day(res):
    style()
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.8), sharey=True)
    hours = np.arange(48) / 2
    labs = ["straight, σv 0.05", "turn 5°/s, σv 0.05", "turn 5°/s, σv 0.005"]
    for ax, cname in zip(axes, ("GPS", "GPS+Galileo")):
        for lab, col in zip(labs, SERIES):
            ax.plot(hours, res[f"{cname}|{lab}"]["pd"], color=col, label=lab)
        ax.set_title(cname)
        ax.set_xlabel("hour of 2026-10-01 (UTC)")
        ax.set_xlim(0, 23.5)
    axes[0].set_ylabel("P_D per 10 s window (analytic)")
    axes[0].legend(loc="lower left")
    fig.suptitle("Satellite geometry over a day: GNSS-WASP A1 at 5 km, 16 drones, 90 m", color=INK2, fontsize=10)
    fig.savefig(FIGS / "m4_day.png")


if __name__ == "__main__":
    parts = sys.argv[1:] or ["table4", "tableS2", "size", "day"]
    res = {}
    for p in parts:
        t = time.time()
        res[p] = {"table4": table4, "tableS2": tableS2, "size": size_mc, "day": day}[p]()
        print(f"[{p} done in {time.time() - t:.0f}s]")
        save_json(f"m4_{p}", res[p])
    if "day" in res:
        plot_day(res["day"])
