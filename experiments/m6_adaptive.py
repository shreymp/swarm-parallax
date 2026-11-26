"""M6: the adaptive attacker (paper Sec. 7.6 "Adaptive placement", Table "adaptive").

At d = 5 km the attacker optimises every transmitter's direction (+-0.2 rad), extra velocity
(+-20 m/s) and the reference offset (+-200 m) against both tests, from the GNSS-WASP placement and
four random starts, keeping the spoof exact at R (see swarm_parallax.adaptive).

Two readings of "fixed d":
  * range-fixed (primary): every transmitter stays 5 km from the swarm centre;
  * literal: 5 km from R, so a 200 m reference offset can move transmitters out to ~5.35 km.
    Reported once from the GNSS-WASP start, to show how much of any gain is just range.

Also: d* factor (combined-P_D crossing with lambda scaled as d^-2) and a Monte Carlo check of the
optimised 4-drone placements against GNSS-WASP (2000 windows each).
"""

import sys
import time
import zlib

import numpy as np
from scipy.optimize import brentq

from common import save_json, scenario
from swarm_parallax.adaptive import Attacker, unpack
from swarm_parallax.detector import Detector
from swarm_parallax.montecarlo import Simulator
from swarm_parallax.scenario import Geometry
from swarm_parallax.sources import P1Source

SWARMS = {"16 drones": dict(), "4 drones": dict(n_rows=2, n_cols=2, spacing=90.0)}
CONDITIONS = {"straight, 0.05": ("straight", 0.05), "turn 5°/s, 0.005": ("turn5", 0.005)}
EPOCHS = ("03:00", "15:00")
N_RANDOM = 4
N_MC = 2000
PAPER = {  # (joint, pseudorange) ratios at 03:00 / 15:00
    ("16 drones", "straight, 0.05"): ((0.993, 0.992), (0.986, 0.982)),
    ("16 drones", "turn 5°/s, 0.005"): ((0.992, 1.002), (0.998, 1.000)),
    ("4 drones", "straight, 0.05"): ((0.739, 0.739), (0.872, 0.872)),
    ("4 drones", "turn 5°/s, 0.005"): ((0.581, 0.835), (0.793, 1.013)),
}


def dstar(det, lam5, lamc5, d0=5000.0):
    """Combined-P_D = 0.5 crossing with lambda ~ d^-2 from its value at d0."""
    f = lambda ld: det.pd(lam5 * (d0 / np.exp(ld)) ** 2, lamc5 * (d0 / np.exp(ld)) ** 2)[2] - 0.5
    lo, hi = np.log(100.0), np.log(1e6)
    if f(lo) < 0:
        return 0.0
    return float(np.exp(brentq(f, lo, hi)))


def one(swarm, cond, epoch):
    man, sv = CONDITIONS[cond]
    g = Geometry(scenario("gps8", epoch, man, sigma_v=sv, **SWARMS[swarm]))
    det = Detector(g)
    A = Attacker(g, det, range_from_centre=True)
    n = len(A.bound)
    base = A.lams(np.zeros(n))
    rng = np.random.default_rng(zlib.crc32(f"adaptive {swarm} {cond} {epoch}".encode()))
    lin = A.linear_step()
    runs = [("GNSS-WASP start", A.optimise())]
    for k in range(N_RANDOM):
        runs.append((f"random start {k}", A.optimise(A.random_start(rng))))
    best = min(runs, key=lambda kv: kv[1].f)[1]
    starts = [dict(start=name, f=r.f, lam_ratio=r.lam / base[0], lam_c_ratio=r.lam_c / base[1], nfev=r.iters,
                   f_initial=r.history[0]) for name, r in runs]
    lit = Attacker(g, det, range_from_centre=False).optimise()
    p = unpack(best.x, g.M)
    out = dict(
        base_lam=base[0], base_lam_c=base[1],
        lam_ratio=best.lam / base[0], lam_c_ratio=best.lam_c / base[1],
        f_ratio=best.f / runs[0][1].history[0],
        linear_step=lin, starts=starts,
        literal=dict(lam_ratio=lit.lam / base[0], lam_c_ratio=lit.lam_c / base[1]),
        dstar_base=dstar(det, *base), dstar_opt=dstar(det, best.lam, best.lam_c),
        params=dict(dir_max=float(np.abs(p["extra_dir"]).max()), vel_max=float(np.abs(p["extra_vel"]).max()),
                    ref=p["ref_offset"], x=best.x),
    )
    out["dstar_factor"] = out["dstar_opt"] / out["dstar_base"] if out["dstar_base"] > 0 else None
    out["pd_analytic_base"] = det.pd(*base)[2]
    out["pd_analytic_opt"] = det.pd(best.lam, best.lam_c)[2]
    if swarm == "4 drones":
        mc_rng = np.random.default_rng(zlib.crc32(f"adaptive mc {swarm} {cond} {epoch}".encode()))
        mb = Simulator(g, det, P1Source(g, 5000.0), baselines=False).run(N_MC, mc_rng)
        mo = Simulator(g, det, A.source(best.x), baselines=False).run(N_MC, mc_rng)
        out["pd_mc_base"], out["pd_mc_opt"] = float(mb.alarm.mean()), float(mo.alarm.mean())
    return out


def main():
    t0 = time.time()
    res = {}
    for swarm in SWARMS:
        for cond in CONDITIONS:
            for i, ep in enumerate(EPOCHS):
                r = one(swarm, cond, ep)
                pj, pc = PAPER[(swarm, cond)][i]
                r["paper"] = dict(lam_ratio=pj, lam_c_ratio=pc)
                res[f"{swarm} | {cond} | {ep}"] = r
                mc = f" MC P_D {r['pd_mc_base']:.3f}->{r['pd_mc_opt']:.3f}" if "pd_mc_base" in r else ""
                print(f"{swarm:9s} {cond:17s} {ep}  ratio {r['lam_ratio']:.3f}/{r['lam_c_ratio']:.3f} "
                      f"(paper {pj:.3f}/{pc:.3f})  literal {r['literal']['lam_ratio']:.3f}  "
                      f"starts {[round(s['lam_ratio'], 3) for s in r['starts']]}  "
                      f"d* x{r['dstar_factor']:.3f}  lin {r['linear_step']['f_pred']:.3f}/{r['linear_step']['f_true']:.3f}"
                      f"{mc}  ({time.time() - t0:.0f}s)", flush=True)
    save_json("m6_adaptive", res)


if __name__ == "__main__" and "--literal4" not in sys.argv:
    main()


def literal_4():
    """4-drone cells under the literal box (d from R), all five starts: does the box reading
    explain the gap to the paper's 4-drone numbers?"""
    res = {}
    for cond in CONDITIONS:
        for i, ep in enumerate(EPOCHS):
            man, sv = CONDITIONS[cond]
            g = Geometry(scenario("gps8", ep, man, sigma_v=sv, **SWARMS["4 drones"]))
            det = Detector(g)
            A = Attacker(g, det, range_from_centre=False)
            base = A.lams(np.zeros(len(A.bound)))
            rng = np.random.default_rng(zlib.crc32(f"adaptive literal 4 {cond} {ep}".encode()))
            runs = [A.optimise()] + [A.optimise(A.random_start(rng)) for _ in range(N_RANDOM)]
            best = min(runs, key=lambda r: r.f)
            pj, pc = PAPER[("4 drones", cond)][i]
            res[f"4 drones | {cond} | {ep}"] = dict(
                lam_ratio=best.lam / base[0], lam_c_ratio=best.lam_c / base[1],
                starts=[r.lam / base[0] for r in runs], dstar_factor=dstar(det, best.lam, best.lam_c) / dstar(det, *base),
                paper=dict(lam_ratio=pj, lam_c_ratio=pc))
            print(f"literal 4 drones {cond:17s} {ep}  ratio {best.lam / base[0]:.3f}/{best.lam_c / base[1]:.3f} "
                  f"(paper {pj:.3f}/{pc:.3f})  starts {[round(r.lam / base[0], 3) for r in runs]}", flush=True)
    save_json("m6_adaptive_literal4", res)


if __name__ == "__main__" and "--literal4" in sys.argv:
    literal_4()
