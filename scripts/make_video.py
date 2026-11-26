"""Render the demo video (results/video/swarm_parallax_demo.mp4).

Two passes: `precompute` evaluates every frame's scenario (analytic lambda/P_D, 300 Monte Carlo
windows with one fixed seed so the histogram slides instead of flickering, the residual bowl, the
transmitter positions) into results/video/frames.npz; `render` draws from that file. Every number
on screen comes from the code or from results/m6_*.json.

    python scripts/make_video.py            # both passes
    python scripts/make_video.py --render   # redraw from the saved npz
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "video"
NPZ = OUT / "frames.npz"
MP4 = OUT / "swarm_parallax_demo.mp4"
FPS = 30
EPOCH, CONST = "15:00 UTC", "GPS (8 sats)"
STRAIGHT, TURN = (0.0, 0.05), (5.0, 0.005)        # (turn rate deg/s, sigma_v m/s)
N_MC = 300

# timeline (seconds)
T_INTRO, T_SWEEP, T_HOLD1, T_BACK, T_HOLD5, T_TURN = 3.0, 14.0, 2.0, 1.5, 2.0, 5.0
D_FAR, D_NEAR, D_MID = 100.0, 1.0, 5.0


def n(sec):
    return int(round(sec * FPS))


def timeline():
    """Per-frame (d_km, condition) for the dashboard part."""
    seg = [("intro", np.full(n(T_INTRO), D_FAR), STRAIGHT),
           ("sweep", np.geomspace(D_FAR, D_NEAR, n(T_SWEEP)), STRAIGHT),
           ("hold1", np.full(n(T_HOLD1), D_NEAR), STRAIGHT),
           ("back", np.geomspace(D_NEAR, D_MID, n(T_BACK)), STRAIGHT),
           ("hold5", np.full(n(T_HOLD5), D_MID), STRAIGHT),
           ("turn", np.full(n(T_TURN), D_MID), TURN)]
    d, cond, name = [], [], []
    for nm, ds, c in seg:
        d += list(ds)
        cond += [c] * len(ds)
        name += [nm] * len(ds)
    return np.array(d), cond, np.array(name)


def precompute():
    sys.path.insert(0, str(ROOT / "src"))
    from swarm_parallax.demo import evaluate, setup
    from swarm_parallax.experiment import analytic
    from swarm_parallax.sources import P1Source

    d, cond, name = timeline()
    cache = {}
    rows = dict(lam=[], lam_c=[], pd=[], pd_mc=[], T=[], bowl=[], tx_az=[], tx_el=[])
    for k, (dk, c) in enumerate(zip(d, cond)):
        key = (round(float(dk), 6), c)
        if key not in cache:
            g, det = setup(EPOCH, CONST, *c)
            r = evaluate(g, det, float(dk), 0.0, 0.0, n_mc=N_MC, seed=0)
            v = r["tx"] - r["centre"]                       # ENU
            cache[key] = (r["lam"], r["lam_c"], r["pd_comb"], r["pd_mc"], np.sort(r["T"]), r["bowl"],
                          np.arctan2(v[:, 0], v[:, 1]), np.arctan2(v[:, 2], np.hypot(v[:, 0], v[:, 1])))
        for kk, val in zip(rows, cache[key]):
            rows[kk].append(val)
        if k % 60 == 0:
            print(f"frame {k}/{len(d)}  d {dk:.2f} km  P_D {cache[key][2]:.3f}", flush=True)
    g, det = setup(EPOCH, CONST, *STRAIGHT)
    s = g.sat_pos(0.0)[0] - g.centre(0.0)[0]
    curve_d = np.geomspace(0.8, 120.0, 90)
    curves = {}
    for lab, c in (("straight", STRAIGHT), ("turn", TURN)):
        gg, dd = setup(EPOCH, CONST, *c)
        curves[lab] = np.array([analytic(dd, gg, P1Source(gg, x * 1e3))["pd_comb"] for x in curve_d])
    np.savez_compressed(
        NPZ, d=d, name=name, turn=np.array([c == TURN for c in cond]),
        **{k: np.array(v) for k, v in rows.items()},
        sat_az=np.arctan2(s[:, 0], s[:, 1]), sat_el=np.arctan2(s[:, 2], np.hypot(s[:, 0], s[:, 1])),
        svs=np.array(g.svs), q=g.q_body, thr=det.thr, dof=det.dof, sigma_rho=g.sc.sigma_rho,
        curve_d=curve_d, curve_straight=curves["straight"], curve_turn=curves["turn"])
    print("wrote", NPZ)


def summary_numbers():
    R = ROOT / "results"
    ad = json.loads((R / "m6_adaptive.json").read_text())
    to = json.loads((R / "m6_takeover.json").read_text())
    co = json.loads((R / "m6_corr.json").read_text())
    worst = min(v["dstar_factor"] for v in ad.values())
    t5 = to["results"]["straight, 0.05, 5 km"]["joint"]
    det_all = min(v["joint"]["detected"] for v in to["results"].values())
    straight = [r["pd_mc"] for r in co["rows"] if r["K"] == 10 and r["manoeuvre"] == "straight" and r["tau_c"] >= 2]
    turnp = [r["pd_mc"] for r in co["rows"] if r["manoeuvre"] == "turn5" and r["sigma_v"] == 0.005 and r["tau_c"] > 0]
    return dict(adaptive_pct=100 * (1 - worst), n_runs=to["n_runs"], detected=det_all,
                med5=t5["median_delay"], p90_5=t5["p90_delay"], corr_straight_max=max(straight),
                corr_turn_min=min(turnp))


def render():
    import imageio_ffmpeg
    import matplotlib
    sys.path.insert(0, str(ROOT / "src"))
    from swarm_parallax.plotting import AXIS, GRID, INK, INK2, MUTED, SERIES, SURFACE, plt, style
    from matplotlib.colors import LinearSegmentedColormap

    style()
    plt.rcParams.update({"savefig.bbox": None, "font.size": 15, "axes.titlesize": 17, "axes.labelsize": 14,
                         "xtick.labelsize": 12, "ytick.labelsize": 12, "legend.fontsize": 13})
    Z = np.load(NPZ)
    d, name, turn = Z["d"], Z["name"], Z["turn"]
    thr, dof, q = float(Z["thr"]), int(Z["dof"]), Z["q"]
    S = summary_numbers()
    BLUE, ORANGE, GREEN = SERIES[0], SERIES[1], SERIES[2]
    div = LinearSegmentedColormap.from_list("div", [BLUE, "#e9e8e2", SERIES[4]])
    W, H = 1920, 1080

    # ---- captions, triggered by computed P_D -------------------------------------------------
    sweep = np.where(name == "sweep")[0]
    pd = Z["pd"]
    i10 = sweep[np.argmax(pd[sweep] >= 0.1)]
    i50 = sweep[np.argmax(pd[sweep] >= 0.5)]
    i99 = sweep[np.argmax(pd[sweep] >= 0.99)]
    k5 = np.where(name == "hold5")[0][0]
    kt = np.where(name == "turn")[0][0]

    def caption(k):
        nm = name[k]
        if nm == "intro":
            return ("A 16-drone swarm flies straight. The attacker puts up 8 transmitters, one per GPS satellite,",
                    f"each in its satellite's direction but only {D_FAR:.0f} km away, and fakes every signal.")
        if nm in ("sweep", "hold1") and k < i10:
            return ("Far away, the fake signals look almost exactly like the satellites':",
                    "the drones' residuals stay at the noise level and the test rarely alarms.")
        if nm in ("sweep", "hold1") and k < i99:
            return ("Closer in, parallax shows: each drone sees each transmitter from a slightly different angle.",
                    f"At {d[i50]:.1f} km the swarm catches half of all 10-second windows." if k >= i50
                    else "The misfit grows and the alarm rate starts to climb.")
        if nm in ("sweep", "hold1"):
            return (f"By {d[i99]:.1f} km every window alarms. The leftover misfit is a 'bowl' across the swarm,",
                    f"tens of cm, far above the {Z['sigma_rho'] * 100:.0f} cm noise once 10 s × 8 satellites × 16 drones add up.")
        if nm in ("back", "hold5"):
            return ("Back at 5 km, flying straight with ordinary Doppler:",
                    f"P_D = {pd[k5]:.2f}. Roughly a coin flip per window.")
        return ("Now the swarm turns at 5°/s and uses precise Doppler (0.005 m/s).",
                f"The changing geometry exposes the transmitters: P_D at 5 km = {pd[kt]:.2f}.")

    # ---- dashboard figure ---------------------------------------------------------------------
    fig = plt.figure(figsize=(W / 100, H / 100), dpi=100)
    gs = fig.add_gridspec(2, 3, left=0.05, right=0.97, top=0.78, bottom=0.08, height_ratios=[1.55, 1],
                          hspace=0.42, wspace=0.42)
    fig.text(0.05, 0.955, "swarm-parallax: catching a GNSS spoofer by its parallax", fontsize=26,
             weight="bold", color=INK)
    cap1 = fig.text(0.05, 0.905, "", fontsize=17, color=INK2)
    cap2 = fig.text(0.05, 0.870, "", fontsize=17, color=INK2)

    # sky map (radius = log10 distance in km; satellites on the outer ring)
    axs = fig.add_subplot(gs[0, 0], projection="polar")
    axs.set_theta_zero_location("N")
    axs.set_theta_direction(-1)
    R_SAT = 2.75
    axs.set_rlim(-0.25, 3.0)
    axs.set_rticks([0, 1, 2])
    axs.set_yticklabels(["", "10 km", "100 km"], color=MUTED, fontsize=11)
    axs.set_rlabel_position(112)
    axs.set_xticks(np.radians([0, 90, 180, 270]))
    axs.set_xticklabels(["N", "E", "S", "W"], color=INK2)
    axs.grid(color=GRID, lw=0.8)
    axs.spines["polar"].set_color(AXIS)
    axs.set_title("Where the signals come from (top view)", loc="left", pad=18)
    sat_az = Z["sat_az"]
    for a in sat_az:
        axs.plot([a, a], [-0.25, R_SAT], color=GRID, lw=1, zorder=1)
    axs.scatter(sat_az, np.full(len(sat_az), R_SAT), s=150, color=MUTED, marker="*", zorder=3,
                label="real satellite (~20,000 km)")
    tx_sc = axs.scatter(sat_az, np.zeros(len(sat_az)), s=110, color=ORANGE, edgecolor=SURFACE, lw=1.5, zorder=4,
                        label="spoofing transmitter")
    axs.scatter([0], [-0.25], s=120, color=BLUE, zorder=5, label="swarm")
    axs.legend(loc="upper left", bbox_to_anchor=(-0.18, -0.02), ncol=1, fontsize=12, handletextpad=0.3)

    # residual bowl
    axb = fig.add_subplot(gs[0, 1])
    axb.set_aspect("equal")
    axb.set_xlim(-70, 70)
    axb.set_ylim(-70, 70)
    axb.set_xlabel("drone position across the swarm (m)")
    axb.grid(False)
    axb.set_title("Leftover pseudorange misfit per drone", loc="left")
    CLIP = 30.0
    bowl_sc = axb.scatter(q[:, 0], q[:, 1], s=1500, c=np.zeros(len(q)), cmap=div, vmin=-CLIP, vmax=CLIP,
                          edgecolor=SURFACE, lw=2)
    bowl_txt = [axb.text(x, y, "", ha="center", va="center", fontsize=12, color=INK) for x, y in q[:, :2]]
    cb = fig.colorbar(bowl_sc, ax=axb, fraction=0.045, pad=0.03)
    cb.set_label(f"cm (colour clipped at ±{CLIP:.0f})", color=INK2, fontsize=12)
    cb.outline.set_visible(False)
    bowl_note = axb.text(0.0, -0.20, "", transform=axb.transAxes, fontsize=13, color=INK2)

    # test statistic histogram (log x, fixed)
    axh = fig.add_subplot(gs[0, 2])
    bins = np.geomspace(25, 6000, 61)
    centres = np.sqrt(bins[1:] * bins[:-1])
    null = np.diff(stats.chi2(dof).cdf(bins))
    axh.set_xscale("log")
    axh.set_xlim(bins[0], bins[-1])
    axh.set_ylim(0, 0.2)
    axh.set_xlabel("swarm test statistic T (joint test)")
    axh.set_ylabel("share of windows")
    axh.set_title(f"{N_MC} simulated 10-second windows", loc="left")
    bars = axh.bar(centres, np.zeros(len(centres)), width=np.diff(bins) * 0.9, color=BLUE, alpha=0.85,
                   label="under attack")
    axh.step(centres, null, where="mid", color=MUTED, lw=2, label="no attack (χ²)")
    axh.axvline(thr, color=ORANGE, lw=2, ls="--")
    axh.text(thr * 1.06, 0.19, "alarm\nthreshold", color=INK2, fontsize=12, va="top")
    off_txt = axh.text(0.98, 0.55, "", transform=axh.transAxes, ha="right", fontsize=12, color=INK2)
    axh.legend(loc="upper right", frameon=True, facecolor=SURFACE, edgecolor=SURFACE, framealpha=0.9)

    # P_D vs distance
    axp = fig.add_subplot(gs[1, :])
    cd = Z["curve_d"]
    axp.set_xscale("log")
    axp.set_xlim(120, 0.8)
    axp.set_ylim(-0.03, 1.05)
    axp.set_xticks([100, 50, 20, 10, 5, 2, 1])
    axp.set_xticklabels(["100", "50", "20", "10", "5", "2", "1"])
    axp.set_xlabel("transmitter distance d (km)  →  attacker moves closer")
    axp.set_ylabel("P_D")
    axp.set_title("Detection probability per 10-second window", loc="left")
    axp.plot(cd, Z["curve_straight"], color=BLUE, lw=2.5, label="straight, ordinary Doppler")
    turn_line, = axp.plot(cd, Z["curve_turn"], color=GREEN, lw=2.5, label="turning 5°/s, precise Doppler")
    turn_line.set_visible(False)
    marker = axp.scatter([D_FAR], [0], s=160, color=ORANGE, edgecolor=SURFACE, lw=2, zorder=5)
    readout = axp.text(0.985, 0.36, "", transform=axp.transAxes, ha="right", fontsize=24, weight="bold", color=INK)
    readout2 = axp.text(0.985, 0.20, "", transform=axp.transAxes, ha="right", fontsize=14, color=INK2)

    def draw_dash(k):
        dk = d[k]
        a, b = caption(k)
        cap1.set_text(a)
        cap2.set_text(b)
        tx_sc.set_offsets(np.c_[sat_az, np.full(len(sat_az), np.log10(dk))])
        bw = Z["bowl"][k] * 100
        bowl_sc.set_array(np.clip(bw, -CLIP, CLIP))
        for t, v in zip(bowl_txt, bw):
            t.set_text(f"{v:+.0f}" if abs(v) >= 0.5 else "0")
        bowl_note.set_text(f"largest {np.abs(bw).max():.1f} cm   ·   noise per measurement "
                           f"{Z['sigma_rho'] * 100:.0f} cm")
        h, _ = np.histogram(np.clip(Z["T"][k], bins[0], bins[-1] * 0.999), bins)
        off = np.mean(Z["T"][k] > bins[-1])
        off_txt.set_text(f"{off:.0%} of windows off scale →" if off > 0 else "")
        for bar, v in zip(bars, h / N_MC):
            bar.set_height(v)
        turn_line.set_visible(bool(turn[k]))
        axp.legend(handles=axp.lines[:2] if turn[k] else axp.lines[:1], loc="upper left")
        curve = Z["curve_turn"] if turn[k] else Z["curve_straight"]
        marker.set_offsets([[dk, np.interp(np.log(dk), np.log(cd), curve)]])
        marker.set_color(GREEN if turn[k] else ORANGE)
        readout.set_text(f"d = {dk:.1f} km    P_D = {Z['pd'][k]:.2f}")
        lam = Z["lam"][k]
        readout2.set_text(f"Monte Carlo: {Z['pd_mc'][k]:.2f} of {N_MC} windows alarm (both tests)   ·   "
                          + (f"λ = {lam:,.0f}" if lam >= 10 else f"λ = {lam:.2f}"))

    def grab(f):
        f.canvas.draw()
        return np.asarray(f.canvas.buffer_rgba())[..., :3].copy()

    # ---- text cards -----------------------------------------------------------------------------
    cfig = plt.figure(figsize=(W / 100, H / 100), dpi=100)
    cfig.patch.set_facecolor(SURFACE)

    def card(title, lines, kicker=None):
        cfig.clf()
        if kicker:
            cfig.text(0.08, 0.74, kicker, fontsize=20, color=ORANGE, weight="bold")
        cfig.text(0.08, 0.64, title, fontsize=44, weight="bold", color=INK, va="center")
        for i, ln in enumerate(lines):
            cfig.text(0.08, 0.50 - i * 0.075, ln, fontsize=24, color=INK2, va="center")
        return grab(cfig)

    title = card("Can you spoof a whole drone swarm?",
                 ["Formation-preserving spoofing moves every drone together, so their relative",
                  "positions look perfect. But the fake transmitters are close, and closeness",
                  "leaves parallax. An independent reproduction of Park & Yoo, arXiv 2611.26023."],
                 kicker="swarm-parallax")
    cards = [
        card("Smarter placement barely helps",
             ["An attacker who knows the detector and optimises all 8 transmitters",
              f"(direction, velocity, aim point) shortens the safe distance by at most {S['adaptive_pct']:.0f}%."],
             kicker="The attacker strikes back · 1/3"),
        card("A slow takeover is still caught",
             [f"Dragging the swarm away at 1 m/s: alarmed in {S['detected'] * S['n_runs']:.0f} of {S['n_runs']} runs.",
              f"Straight flight, 5 km: median delay {S['med5']:.1f} s, 90% within {S['p90_5']:.1f} s."],
             kicker="The attacker strikes back · 2/3"),
        card("The real weakness: correlated noise",
             ["When measurement errors drift slowly (multipath), an honest test must widen its",
              f"tolerance. Straight flight then detects ≤ {S['corr_straight_max'] * 100:.0f}% of windows;",
              f"turning with precise Doppler still detects ≥ {S['corr_turn_min'] * 100:.0f}%."],
             kicker="The attacker strikes back · 3/3"),
    ]
    end = card("Fly turns. Measure Doppler well.",
               ["Parallax gives the spoofer away whenever the swarm's geometry changes.",
                "Code, data and full write-up: swarm-parallax/REPRODUCTION.md"],
               kicker="Takeaway")

    # ---- encode -----------------------------------------------------------------------------------
    OUT.mkdir(parents=True, exist_ok=True)
    w = imageio_ffmpeg.write_frames(str(MP4), (W, H), fps=FPS, codec="libx264", pix_fmt_out="yuv420p", macro_block_size=1,
                                    quality=None, output_params=["-crf", "20", "-preset", "medium",
                                                                 "-movflags", "+faststart"])
    w.send(None)
    FADE = n(0.5)

    def hold(img, sec):
        for _ in range(n(sec)):
            w.send(img)

    def fade(a, b):
        for i in range(1, FADE + 1):
            t = i / (FADE + 1)
            w.send(((1 - t) * a + t * b).astype(np.uint8))

    hold(title, 4.0)
    draw_dash(0)
    first = grab(fig)
    fade(title, first)
    last = first
    for k in range(len(d)):
        draw_dash(k)
        last = grab(fig)
        w.send(last)
        if k % 90 == 0:
            print(f"rendered dashboard frame {k}/{len(d)}", flush=True)
    prev = last
    for c in cards + [end]:
        fade(prev, c)
        hold(c, 4.5)
        prev = c
    w.close()
    # stills for checking
    for k in (0, i50, i99, kt + n(2)):
        draw_dash(k)
        fig.savefig(OUT / f"still_{k:04d}.png", dpi=50)
    print("wrote", MP4, f"{MP4.stat().st_size / 1e6:.1f} MB")


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    if "--render" not in sys.argv:
        precompute()
    render()
