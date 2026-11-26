"""M3: deterministic (noise-free) checks and analytic detection curves.

  * scaling: lambda vs d (slope), 90 -> 300 m width (ratio vs (300/90)^4 = 123.5)
  * ablation table (paper Table 6)
  * P_D vs transmitter distance (paper Fig. 5 / Table S2, analytic), both constellation configs
  * evasion distance d* (paper Table 3): 10/30/60 s windows; interpolated and closed form
  * sweeps for the MVP: swarm size, swarm width, turn rate, window length
P_D here is the paper's analytic combined value, max(P_D joint, P_D pseudorange-only), each test
at FRR/2 (a lower bound on the combined test's P_D).
"""

import sys
import time

import numpy as np
from scipy.optimize import brentq

from common import FIGS, save_json, scenario
from swarm_parallax.detector import Detector, NuisanceConfig, lambda_required
from swarm_parallax.experiment import analytic
from swarm_parallax.plotting import INK2, MUTED, SERIES, plt, style
from swarm_parallax.scenario import Geometry
from swarm_parallax.sources import P1Source

D_GRID = np.array([1.0, 1.5, 2, 3, 5, 7, 10, 15, 20, 30, 50, 70, 100, 150, 200]) * 1e3
FRR = 2.0 ** -9
CONDITIONS = [  # (label, manoeuvre, sigma_v)
    ("straight, σv 0.05", "straight", 0.05),
    ("straight, σv 0.005", "straight", 0.005),
    ("turn 5°/s, σv 0.05", "turn5", 0.05),
    ("turn 5°/s, σv 0.005", "turn5", 0.005),
    ("turn 10°/s, σv 0.05", "turn10", 0.05),
    ("turn 10°/s, σv 0.005", "turn10", 0.005),
]


def lam_curve(g, det, dists=D_GRID, mode="A1"):
    rows = [analytic(det, g, P1Source(g, d, mode=mode)) for d in dists]
    return {k: np.array([r[k] for r in rows]) for k in rows[0]}


def dstar_from_curve(det, dists, lam, lam_c):
    """Distance where the analytic combined P_D crosses 0.5 (log-log interpolation of lambda)."""
    ld, lj, lc = np.log(dists), np.log(np.maximum(lam, 1e-30)), np.log(np.maximum(lam_c, 1e-30))

    def pd(logd):
        a = np.exp(np.interp(logd, ld, lj))
        b = np.exp(np.interp(logd, ld, lc))
        return det.pd(a, b)[2] - 0.5

    if pd(ld[-1]) > 0:
        return float("inf")
    if pd(ld[0]) < 0:
        return float(dists[0])
    return float(np.exp(brentq(pd, ld[0], ld[-1])))


def closed_form_dstar(lam0, d0, lam_req):
    return d0 * np.sqrt(lam0 / lam_req)


# ------------------------------------------------------------------
def scaling():
    out = {}
    for epoch in ("03:00", "15:00"):
        for man, sv in (("straight", 0.05), ("turn5", 0.005)):
            g = Geometry(scenario("gps8", epoch, man, sigma_v=sv))
            det = Detector(g)
            c = lam_curve(g, det, D_GRID[(D_GRID >= 2e3) & (D_GRID <= 100e3)])
            dd = D_GRID[(D_GRID >= 2e3) & (D_GRID <= 100e3)]
            sl_j = np.polyfit(np.log(dd), np.log(c["lam"]), 1)[0]
            sl_c = np.polyfit(np.log(dd), np.log(c["lam_c"]), 1)[0]
            out[f"{epoch} {man}"] = dict(d_km=dd / 1e3, lam=c["lam"], lam_c=c["lam_c"], slope_joint=sl_j, slope_code=sl_c)
            print(f"slope {epoch} {man}: joint {sl_j:.4f}  pseudorange {sl_c:.4f}")
        # width 90 -> 300 m (spacing 100 m), pseudorange test, straight
        lam = {}
        for spacing in (30.0, 100.0):
            g = Geometry(scenario("gps8", epoch, "straight", spacing=spacing))
            lam[spacing] = analytic(Detector(g), g, P1Source(g, 5000.0))["lam_c"]
        out[f"{epoch} width_ratio"] = lam[100.0] / lam[30.0]
        print(f"width ratio {epoch}: {lam[100.0] / lam[30.0]:.2f}  (predicted 123.46)")
    return out


def ablation():
    stages = [
        ("static, clocks known", dict(speed=0.0), NuisanceConfig(rx_clock=False, shape=False, doppler=False), "straight", 0.05),
        ("+ unknown receiver clocks", dict(speed=0.0), NuisanceConfig(shape=False, doppler=False), "straight", 0.05),
        ("+ moving swarm, UWB shape", dict(), NuisanceConfig(doppler=False), "straight", 0.05),
        ("+ Doppler σv 0.005 (combined)", dict(), NuisanceConfig(), "straight", 0.005),
        ("+ turn 5°/s, σv 0.05", dict(), NuisanceConfig(), "turn5", 0.05),
        ("+ turn 5°/s, σv 0.005", dict(), NuisanceConfig(), "turn5", 0.005),
    ]
    paper = [("170 / 173", "1.00 / 1.00"), ("35.5 / 48.4", "0.41 / 0.76"), ("25.2 / 45.9", "0.20 / 0.66"),
             ("--", "0.15 / 0.59"), ("44.3 / 66.9", "0.47 / 0.90"), ("1281 / 3253", "1.00 / 1.00")]
    rows = []
    for (name, kw, cfg, man, sv), (pl, pp) in zip(stages, paper):
        r = dict(stage=name, paper_lambda=pl, paper_pd=pp)
        for epoch in ("03:00", "15:00"):
            g = Geometry(scenario("gps8", epoch, man, sigma_v=sv, **kw))
            det = Detector(g, cfg)
            a = analytic(det, g, P1Source(g, 5000.0))
            # single-test P_D at full FRR (no split) for the pseudorange-only stages, as the paper does
            from scipy import stats
            thr_full = stats.chi2.isf(FRR, det.dof_c)
            pd_single = stats.ncx2.sf(thr_full, det.dof_c, a["lam_c"])
            r[epoch] = dict(lam=a["lam"], lam_c=a["lam_c"], pd_comb=a["pd_comb"], pd_single_fullfrr=pd_single)
        rows.append(r)
        print(f"{name:32s} λ {r['03:00']['lam']:.1f}/{r['15:00']['lam']:.1f}  "
              f"λc {r['03:00']['lam_c']:.1f}/{r['15:00']['lam_c']:.1f}  Pd {r['03:00']['pd_comb']:.2f}/{r['15:00']['pd_comb']:.2f}"
              f"  (single test, full FRR: {r['03:00']['pd_single_fullfrr']:.2f}/{r['15:00']['pd_single_fullfrr']:.2f})"
              f"   paper λ {pl}, Pd {pp}")
    return rows


def pd_vs_distance(config):
    out = {}
    for epoch in ("03:00", "15:00"):
        for label, man, sv in CONDITIONS:
            g = Geometry(scenario(config, epoch, man, sigma_v=sv))
            det = Detector(g)
            c = lam_curve(g, det)
            out[f"{epoch}|{label}"] = dict(d_km=D_GRID / 1e3, lam=c["lam"], lam_c=c["lam_c"], pd=c["pd_comb"],
                                           pd_joint=c["pd_joint"], pd_code=c["pd_code"],
                                           dstar_km=dstar_from_curve(det, D_GRID, c["lam"], c["lam_c"]) / 1e3,
                                           dof=det.dof)
            sel = [np.argmin(np.abs(D_GRID - d)) for d in (2e3, 5e3, 10e3, 20e3)]
            print(f"{config} {epoch} {label:22s} Pd@2/5/10/20km: " + " ".join(f"{c['pd_comb'][k]:.2f}" for k in sel)
                  + f"   d* {out[f'{epoch}|{label}']['dstar_km']:.1f} km")
    return out


def dstar_table():
    """Paper Table 3: widths 90 m (all manoeuvres) and 300 m (straight); windows 10/30/60 s."""
    rows = [("90 m", "straight", 0.05, 30.0), ("90 m", "turn5", 0.05, 30.0), ("90 m", "turn5", 0.005, 30.0),
            ("90 m", "turn10", 0.005, 30.0), ("300 m", "straight", 0.05, 100.0)]
    paper = {("90 m", "straight", 0.05): ["3.4/5.6", "6.8/8.2", "7.6/13.8"],
             ("90 m", "turn5", 0.05): ["5.4/7.0", "9.1/12.3", "14.2/15.0"],
             ("90 m", "turn5", 0.005): ["27.3/42.9", "59.0/74.8", "74.1/>100"],
             ("90 m", "turn10", 0.005): ["67.4/78.9", ">100/>100", ">100/>100"],
             ("300 m", "straight", 0.05): ["42.2/65.3", "71.5/97.4", "82.2/>100"]}
    out = []
    for width, man, sv, spacing in rows:
        r = dict(width=width, manoeuvre=man, sigma_v=sv, paper=paper[(width, man, sv)])
        for K in (10, 30, 60):
            for epoch in ("03:00", "15:00"):
                t = time.time()
                g = Geometry(scenario("gps8", epoch, man, sigma_v=sv, spacing=spacing, K=K))
                det = Detector(g)
                c = lam_curve(g, det)
                ds = dstar_from_curve(det, D_GRID, c["lam"], c["lam_c"])
                i5 = int(np.argmin(np.abs(D_GRID - 5e3)))
                lj, lc = c["lam"][i5], c["lam_c"][i5]
                cf = {lr: max(closed_form_dstar(lj, 5e3, lr), closed_form_dstar(lc, 5e3, lr))
                      for lr in (lambda_required(det.dof, 0.5, FRR, 2), lambda_required(det.dof, 0.5, FRR, 1))}
                r[f"{K}s {epoch}"] = dict(dstar_km=ds / 1e3, closed_form_km_frr2=list(cf.values())[0] / 1e3,
                                          closed_form_km_frr=list(cf.values())[1] / 1e3, seconds=time.time() - t)
            a, b = r[f"{K}s 03:00"], r[f"{K}s 15:00"]
            print(f"d* {width} {man:8s} σv {sv:<5} {K:2d}s: {a['dstar_km']:6.1f}/{b['dstar_km']:6.1f} km"
                  f"  (closed form, λreq@FRR/2 {a['closed_form_km_frr2']:.1f}/{b['closed_form_km_frr2']:.1f};"
                  f" @FRR {a['closed_form_km_frr']:.1f}/{b['closed_form_km_frr']:.1f})"
                  f"   paper {paper[(width, man, sv)][[10, 30, 60].index(K)]}")
        out.append(r)
    return out


def sweeps():
    """MVP sweeps (analytic): d* against swarm size, width, turn rate, window, for both configs."""
    out = {}
    for config in ("gps8", "gps_gal"):
        res = {}
        # swarm size at fixed 90 m width
        for n in (2, 3, 4, 5, 6):
            sp = 90.0 / (n - 1)
            res[f"size {n}x{n}"] = _dstar_point(config, n_rows=n, n_cols=n, spacing=sp)
        for w in (45.0, 90.0, 150.0, 300.0):
            res[f"width {w:.0f} m"] = _dstar_point(config, spacing=w / 3)
        for tr in (0.0, 2.0, 5.0, 10.0):
            res[f"turn {tr:.0f}°/s"] = _dstar_point(config, turn_rate_deg=tr, sigma_v=0.005)
        for K in (10, 30, 60):
            res[f"window {K} s"] = _dstar_point(config, K=K)
        out[config] = res
        for k, v in res.items():
            print(f"sweep {config:7s} {k:14s} d* {v['03:00']:.1f}/{v['15:00']:.1f} km  P_D@5km {v['pd5_03:00']:.2f}/{v['pd5_15:00']:.2f}")
    return out


def _dstar_point(config, **kw):
    r = {}
    for epoch in ("03:00", "15:00"):
        base = dict(kw)
        man = "straight"
        g = Geometry(scenario(config, epoch, man, **base))
        det = Detector(g)
        c = lam_curve(g, det)
        r[epoch] = dstar_from_curve(det, D_GRID, c["lam"], c["lam_c"]) / 1e3
        r[f"pd5_{epoch}"] = float(c["pd_comb"][int(np.argmin(np.abs(D_GRID - 5e3)))])
    return r


# ------------------------------------------------------------------
def plots(sc_out, pdd):
    style()
    # scaling
    fig, ax = plt.subplots(figsize=(6.2, 4.2))
    for (key, v), col in zip([(k, v) for k, v in sc_out.items() if "ratio" not in k], SERIES):
        ax.loglog(v["d_km"], v["lam_c"], color=col, label=f"{key} (pseudorange, slope {v['slope_code']:.3f})")
    ax.axhline(lambda_required(64, 0.5, FRR, 2), color=MUTED, ls="--", lw=1)
    ax.text(2.1, lambda_required(64, 0.5, FRR, 2) * 1.15, "λ_req, P_D = 0.5 (FRR/2)", color=INK2, fontsize=8)
    ax.set_xlabel("transmitter distance d (km)")
    ax.set_ylabel("noncentrality λ")
    ax.set_title("Parallax evidence falls as d⁻² (16 drones, 90 m, 10 s)")
    ax.legend(fontsize=8)
    fig.savefig(FIGS / "m3_scaling.png")
    # P_D vs d: per config, two epochs side by side, four conditions
    show = ["straight, σv 0.05", "turn 5°/s, σv 0.05", "turn 5°/s, σv 0.005", "turn 10°/s, σv 0.005"]
    for config, d in pdd.items():
        fig, axes = plt.subplots(1, 2, figsize=(10, 4), sharey=True)
        for ax, epoch in zip(axes, ("03:00", "15:00")):
            for lab, col in zip(show, SERIES):
                v = d[f"{epoch}|{lab}"]
                ax.semilogx(v["d_km"], v["pd"], color=col, label=lab, marker="o", ms=3)
            ax.axhline(0.5, color=MUTED, ls=":", lw=1)
            ax.set_xlabel("transmitter distance d (km)")
            ax.set_title(f"{epoch} UTC")
            ax.set_xlim(1, 200)
        axes[0].set_ylabel("P_D per 10 s window (analytic)")
        axes[0].legend(loc="lower left")
        name = {"gps8": "GPS, 8 satellites", "gps_gal": "GPS + Galileo"}[config]
        fig.suptitle(f"Detection against distance, GNSS-WASP A1, 16 drones, 90 m — {name}", color=INK2, fontsize=10)
        fig.savefig(FIGS / f"m3_pd_vs_d_{config}.png")
    print("wrote figures")


if __name__ == "__main__":
    parts = sys.argv[1:] or ["scaling", "ablation", "pd", "dstar", "sweeps"]
    res = {}
    if "scaling" in parts:
        res["scaling"] = scaling()
    if "ablation" in parts:
        res["ablation"] = ablation()
    if "pd" in parts:
        res["pd_vs_d"] = {c: pd_vs_distance(c) for c in ("gps8", "gps_gal")}
    if "dstar" in parts:
        res["dstar"] = dstar_table()
    if "sweeps" in parts:
        res["sweeps"] = sweeps()
    save_json("m3_analytic" + ("" if not sys.argv[1:] else "_" + "_".join(parts)), res)
    if "scaling" in res and "pd_vs_d" in res:
        plots(res["scaling"], res["pd_vs_d"])
