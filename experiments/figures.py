"""Redraw every figure from the saved results/*.json (no recomputation)."""

import json

import numpy as np

from common import FIGS, RESULTS
from swarm_parallax.detector import lambda_required
from swarm_parallax.plotting import INK2, MUTED, SERIES, plt, style

FRR = 2.0 ** -9
NAMES = {"gps8": "GPS, 8 satellites", "gps_gal": "GPS + Galileo"}


def load(name):
    p = RESULTS / f"{name}.json"
    return json.loads(p.read_text()) if p.exists() else None


def bottom_legend(fig, ax, ncol=4):
    h, l = ax.get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=ncol, bbox_to_anchor=(0.5, -0.04))
    fig.subplots_adjust(bottom=0.2)


def scaling(res):
    fig, ax = plt.subplots(figsize=(6.4, 4.6))
    keys = [k for k in res if "ratio" not in k]
    for k, col in zip(keys, SERIES):
        v = res[k]
        ax.loglog(v["d_km"], v["lam_c"], color=col, label=f"{k}  (slope {v['slope_code']:.3f})")
    lr = lambda_required(64, 0.5, FRR, 2)
    ax.axhline(lr, color=MUTED, ls="--", lw=1)
    ax.text(2.1, lr * 1.2, "λ for P_D = 0.5 (FRR/2)", color=INK2, fontsize=8)
    ax.set_xlabel("transmitter distance d (km)")
    ax.set_ylabel("noncentrality λ (pseudorange test)")
    ax.set_title("Parallax evidence falls as d⁻²")
    bottom_legend(fig, ax, ncol=2)
    fig.subplots_adjust(bottom=0.27)
    fig.savefig(FIGS / "m3_scaling.png")


def pd_vs_d(res):
    show = ["straight, σv 0.05", "turn 5°/s, σv 0.05", "turn 5°/s, σv 0.005", "turn 10°/s, σv 0.005"]
    for config, d in res.items():
        fig, axes = plt.subplots(1, 2, figsize=(10, 4.3), sharey=True)
        for ax, epoch in zip(axes, ("03:00", "15:00")):
            for lab, col in zip(show, SERIES):
                v = d[f"{epoch}|{lab}"]
                ax.semilogx(v["d_km"], v["pd"], color=col, label=lab, marker="o", ms=3)
            ax.axhline(0.5, color=MUTED, ls=":", lw=1)
            ax.set_xlabel("transmitter distance d (km)")
            ax.set_title(f"{epoch} UTC")
            ax.set_xlim(1, 200)
        axes[0].set_ylabel("P_D per 10 s window (analytic)")
        fig.suptitle(f"Detection against distance: GNSS-WASP A1, 16 drones, 90 m, {NAMES[config]}",
                     color=INK2, fontsize=10)
        bottom_legend(fig, axes[0])
        fig.savefig(FIGS / f"m3_pd_vs_d_{config}.png")


def day(res):
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.2), sharey=True)
    hours = np.arange(48) / 2
    labs = ["straight, σv 0.05", "turn 5°/s, σv 0.05", "turn 5°/s, σv 0.005"]
    for ax, cname in zip(axes, ("GPS", "GPS+Galileo")):
        for lab, col in zip(labs, SERIES):
            v = res[f"{cname}|{lab}"]
            ax.plot(hours, v["pd"], color=col, label=lab)
        s = res[f"{cname}|straight, σv 0.05"]
        ax.set_title(f"{cname}  (straight: median {s['median']:.2f}, min {s['min']:.2f})")
        ax.set_xlabel("hour of 2026-10-01 (UTC)")
        ax.set_xlim(0, 23.5)
    axes[0].set_ylabel("P_D per 10 s window (analytic)")
    fig.suptitle("Satellite geometry over a day: GNSS-WASP A1 at 5 km, 16 drones, 90 m", color=INK2, fontsize=10)
    bottom_legend(fig, axes[0], ncol=3)
    fig.savefig(FIGS / "m4_day.png")


def table4(rows):
    """Dot plot: P_D of ours vs the best GNSS-WASP variant vs RAIM, per condition (GPS 8 sats)."""
    rows = [r for r in rows if r["config"] == "gps8"]
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.4), sharey=True)
    ylab = [r["condition"] for r in rows]
    y = np.arange(len(rows))[::-1]
    for ax, epoch in zip(axes, ("03:00", "15:00")):
        series = [("ours", "swarm test (ours)"), ("B1max", "GNSS-WASP check (best of B1/B1w/B1c)"),
                  ("B2w", "per-drone RAIM (window)")]
        for (key, lab), col, off in zip(series, SERIES, (0.0, -0.18, 0.18)):
            ax.scatter([r[epoch][key] for r in rows], y + off, color=col, s=55, label=lab, zorder=3,
                       edgecolor="#fcfcfb", linewidth=1.5)
        paper = [float(r["paper"][2].split("/")[0 if epoch == "03:00" else 1]) for r in rows]
        ax.scatter(paper, y, marker="|", s=260, color=INK2, label="paper (ours column)", zorder=2)
        ax.set_xlim(-0.03, 1.03)
        ax.set_xlabel("P_D per window (Monte Carlo, 2000 attacked windows)")
        ax.set_title(f"{epoch} UTC")
    axes[0].set_yticks(y, ylab)
    fig.suptitle("Same noisy data, GNSS-WASP A1 at 5 km (10 km where marked), GPS 8 satellites", color=INK2, fontsize=10)
    bottom_legend(fig, axes[0])
    fig.subplots_adjust(bottom=0.25)
    fig.savefig(FIGS / "m4_table4.png")


def sweeps(res):
    if not res:
        return
    fig, axes = plt.subplots(1, 4, figsize=(14, 3.8))
    groups = [("size", "drones (fixed 90 m width)", lambda k: int(k.split()[1].split("x")[0]) ** 2),
              ("width", "swarm width (m)", lambda k: float(k.split()[1])),
              ("turn", "turn rate (°/s), precise Doppler", lambda k: float(k.split()[1].rstrip("°/s"))),
              ("window", "window (s)", lambda k: float(k.split()[1]))]
    for ax, (pref, xl, fx) in zip(axes, groups):
        for config, col in zip(("gps8", "gps_gal"), SERIES):
            ks = [k for k in res[config] if k.startswith(pref)]
            xs = [fx(k) for k in ks]
            for epoch, ls in (("03:00", "-"), ("15:00", "--")):
                ax.plot(xs, [min(res[config][k][epoch], 200) for k in ks], color=col, ls=ls, marker="o", ms=4,
                        label=f"{NAMES[config]}, {epoch}")
        ax.set_xlabel(xl)
        ax.set_yscale("log")
        from matplotlib.ticker import FuncFormatter, NullFormatter, LogLocator
        ax.yaxis.set_major_locator(LogLocator(base=10, subs=(1.0, 2.0, 5.0)))
        ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
        ax.yaxis.set_minor_formatter(NullFormatter())
    axes[0].set_ylabel("evasion distance d* (km)")
    fig.suptitle("How far the attacker must stay (d*, P_D < 0.5 beyond it; straight flight unless noted)",
                 color=INK2, fontsize=10)
    bottom_legend(fig, axes[0])
    fig.subplots_adjust(bottom=0.27, wspace=0.3)
    fig.savefig(FIGS / "m3_sweeps.png")


def mvp(size, s2):
    """The pitch's MVP plot: P_D against swarm size and manoeuvre (Monte Carlo, 5 km)."""
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    ax = axes[0]
    ns = [2, 3, 4, 5, 6]
    for config, col in zip(("gps8", "gps_gal"), SERIES):
        for epoch, ls in (("15:00", "-"), ("03:00", "--")):
            ax.plot([n * n for n in ns], [size[f"{config} {n}x{n} {epoch}"]["mc"] for n in ns], color=col, ls=ls,
                    marker="o", ms=4, label=f"{NAMES[config]}, {epoch}")
    ax.set_xlabel("drones (fixed 90 m width)")
    ax.set_ylabel("P_D per 10 s window (Monte Carlo)")
    ax.set_title("Swarm size (straight, 5 km)")
    ax.set_ylim(-0.03, 1.03)
    ax.legend(fontsize=8, loc="lower right")
    ax = axes[1]
    conds = ["straight, σv 0.05", "turn 5°/s, σv 0.05", "turn 10°/s, σv 0.05", "turn 5°/s, σv 0.005"]
    dk = [2, 5, 10, 20]
    for lab, col in zip(conds, SERIES):
        r = next(x for x in s2 if x["config"] == "gps8" and x["condition"] == lab)
        ax.plot(dk, r["15:00"], color=col, marker="o", ms=4, label=lab)
        ax.plot(dk, r["03:00"], color=col, ls="--", lw=1.2, marker="o", ms=3)
    ax.set_xscale("log")
    ax.set_xticks(dk, [str(x) for x in dk])
    from matplotlib.ticker import NullFormatter
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel("transmitter distance d (km)")
    ax.set_title("Manoeuvre and Doppler σ (GPS, 8 sats)")
    ax.set_ylim(-0.03, 1.03)
    ax.legend(fontsize=8, loc="lower left")
    fig.suptitle("Detection of GNSS-WASP A1: 2000 Monte Carlo windows per point; solid 15:00 UTC, dashed 03:00 UTC",
                 color=INK2, fontsize=10)
    fig.subplots_adjust(top=0.84, wspace=0.25)
    fig.savefig(FIGS / "m4_mvp_pd.png")


if __name__ == "__main__":
    style()
    a = load("m3_analytic_scaling_ablation_pd") or {}
    if "scaling" in a:
        scaling(a["scaling"])
    if "pd_vs_d" in a:
        pd_vs_d(a["pd_vs_d"])
    d = load("m4_day")
    if d:
        day(d)
    t = load("m4_table4")
    if t:
        table4(t)
    sz, s2 = load("m4_size"), load("m4_tableS2")
    if sz and s2:
        mvp(sz, s2)
    s = load("m3_analytic_sweeps")
    if s and "sweeps" in s:
        sweeps(s["sweeps"])
    print("figures written to", FIGS)
