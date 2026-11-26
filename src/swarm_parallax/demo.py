"""Interactive demo: move the spoofer, watch the test statistic respond.

The attacker's controls are the transmitter distance d and the reference point R it aims at
(relative to the swarm centre; R on the swarm centre is the paper's hardest case, A1). The map is
GNSS-WASP's own detection-map idea turned around: analytic P_D of the swarm test against R's offset.
Click a cell to move R there.

Detectors (the expensive part, H1 basis Q) are cached per scenario; moving the spoofer only
recomputes the noise-free residual, the noncentrality, and a few hundred Monte Carlo windows.
"""

from __future__ import annotations

from datetime import datetime
from functools import lru_cache

import numpy as np
from scipy import stats

from .detector import Detector
from .experiment import analytic, signal_residual
from .montecarlo import Simulator
from .scenario import Geometry, Scenario
from .sources import P1Source

EPOCHS = {"03:00 UTC": datetime(2026, 10, 1, 3), "15:00 UTC": datetime(2026, 10, 1, 15)}
CONSTELLATIONS = {"GPS (8 sats)": (("G",), 8), "GPS + Galileo": (("G", "E"), None)}


@lru_cache(maxsize=32)
def setup(epoch: str, constellation: str, turn_rate: float, sigma_v: float, K: int = 10):
    systems, max_sats = CONSTELLATIONS[constellation]
    g = Geometry(Scenario(t0_utc=EPOCHS[epoch], systems=systems, max_sats=max_sats,
                          turn_rate_deg=turn_rate, sigma_v=sigma_v, K=K))
    return g, Detector(g)


def evaluate(g, det, d_km: float, ref_east: float, ref_north: float, n_mc: int = 300, seed: int = 0):
    src = P1Source(g, d_km * 1e3, ref_offset=(ref_east, ref_north, 0.0))
    a = analytic(det, g, src)
    r, d2, nf, view = signal_residual(det, g, src)
    # bowl: pseudorange residual (m) of the satellite with the largest share of the trace, epoch 0
    rc = r[: det.n_obs].reshape(g.sc.K, g.N, g.M) * g.sc.sigma_rho
    j = int(np.argmax(np.sum(rc ** 2, axis=(0, 1))))
    mc = Simulator(g, det, src, baselines=False).run(n_mc, np.random.default_rng(seed))
    return dict(**a, bowl=rc[0, :, j], bowl_sat=g.svs[j], T=mc.T, Tc=mc.Tc, pd_mc=float(mc.alarm.mean()),
                tx=src._tx(np.array([0.0]))[0], centre=g.centre(0.0)[0])


@lru_cache(maxsize=64)
def detection_map(epoch, constellation, turn_rate, sigma_v, d_km, half_km=1.5, cell_m=125.0):
    g, det = setup(epoch, constellation, turn_rate, sigma_v)
    ax = np.arange(-half_km * 1e3, half_km * 1e3 + 1, cell_m)
    pd = np.zeros((len(ax), len(ax)))
    for a_, n in enumerate(ax):
        for b_, e in enumerate(ax):
            pd[a_, b_] = analytic(det, g, P1Source(g, d_km * 1e3, ref_offset=(e, n, 0.0)))["pd_comb"]
    return ax, pd


def ui():
    """Build the ipywidgets + plotly dashboard (run inside Jupyter)."""
    import ipywidgets as W
    import plotly.graph_objects as go

    blue, orange, aqua, muted = "#2a78d6", "#eb6834", "#1baf7a", "#898781"
    w_epoch = W.Dropdown(options=list(EPOCHS), value="15:00 UTC", description="epoch")
    w_const = W.Dropdown(options=list(CONSTELLATIONS), value="GPS (8 sats)", description="GNSS")
    w_turn = W.Dropdown(options=[("straight", 0.0), ("turn 5°/s", 5.0), ("turn 10°/s", 10.0)], value=0.0,
                        description="manoeuvre")
    w_sv = W.Dropdown(options=[("ordinary 0.05 m/s", 0.05), ("precise 0.005 m/s", 0.005)], value=0.05,
                      description="Doppler σ")
    w_d = W.FloatLogSlider(value=5.0, base=10, min=0, max=2, step=0.02, description="d (km)",
                           continuous_update=False, readout_format=".1f")
    w_e = W.FloatSlider(value=0.0, min=-1500, max=1500, step=125, description="R east (m)", continuous_update=False)
    w_n = W.FloatSlider(value=0.0, min=-1500, max=1500, step=125, description="R north (m)", continuous_update=False)
    w_map = W.Checkbox(value=False, description="show P_D map (≈10 s per scenario)")
    status = W.HTML()

    fmap = go.FigureWidget(layout=dict(height=420, width=430, margin=dict(l=50, r=10, t=40, b=40),
                                       title="Attack reference R vs swarm centre (click to move)",
                                       xaxis=dict(title="east (m)", range=[-1600, 1600]),
                                       yaxis=dict(title="north (m)", range=[-1600, 1600], scaleanchor="x"),
                                       plot_bgcolor="#fcfcfb", paper_bgcolor="#fcfcfb"))
    fmap.add_heatmap(z=[[0]], x=[0], y=[0], colorscale=[[0, "#cde2fb"], [1, "#0d366b"]], zmin=0, zmax=1,
                     colorbar=dict(title="P_D"), visible=False, hovertemplate="R=(%{x:.0f}, %{y:.0f}) m<br>P_D %{z:.2f}<extra></extra>")
    fmap.add_scatter(x=[0], y=[0], mode="markers", marker=dict(size=9, color=muted), name="swarm", hoverinfo="skip")
    fmap.add_scatter(x=[0], y=[0], mode="markers", marker=dict(size=14, color=orange, symbol="x"), name="R")
    # clickable grid for when the map is hidden
    gx, gy = np.meshgrid(np.arange(-1500, 1501, 125), np.arange(-1500, 1501, 125))
    # hoverinfo "none" (not "skip"): "skip" also suppresses plotly click events
    fmap.add_scatter(x=gx.ravel(), y=gy.ravel(), mode="markers", marker=dict(size=10, opacity=0.0),
                     hoverinfo="none", showlegend=False)

    fT = go.FigureWidget(layout=dict(height=420, width=480, margin=dict(l=50, r=10, t=40, b=40),
                                     title="Swarm test statistic T (300 windows)", xaxis=dict(title="T"),
                                     yaxis=dict(title="density"), plot_bgcolor="#fcfcfb", paper_bgcolor="#fcfcfb",
                                     barmode="overlay"))
    fT.add_histogram(x=[0], histnorm="probability density", marker=dict(color=blue), opacity=0.75, name="attacked")
    fT.add_scatter(x=[0], y=[0], mode="lines", line=dict(color=muted, width=2), name="legitimate (χ²)")
    fT.add_scatter(x=[0, 0], y=[0, 1], mode="lines", line=dict(color=orange, width=2, dash="dash"), name="threshold")

    fB = go.FigureWidget(layout=dict(height=330, width=430, margin=dict(l=50, r=10, t=40, b=40),
                                     title="Parallax bowl in the residual (cm)", xaxis=dict(title="body x (m)"),
                                     yaxis=dict(title="body y (m)", scaleanchor="x"), plot_bgcolor="#fcfcfb",
                                     paper_bgcolor="#fcfcfb"))
    fB.add_scatter(x=[0], y=[0], mode="markers+text", textposition="top center",
                   marker=dict(size=22, color=[0], colorscale="RdBu_r", cmid=0, colorbar=dict(title="cm")))

    def refresh(*_):
        g, det = setup(w_epoch.value, w_const.value, w_turn.value, w_sv.value)
        res = evaluate(g, det, w_d.value, w_e.value, w_n.value)
        with fmap.batch_update():
            fmap.data[2].x, fmap.data[2].y = [w_e.value], [w_n.value]
            if w_map.value:
                ax, pd = detection_map(w_epoch.value, w_const.value, w_turn.value, w_sv.value, round(w_d.value, 1))
                fmap.data[0].update(z=pd, x=ax, y=ax, visible=True)
            else:
                fmap.data[0].visible = False
        thr = det.thr
        xs = np.linspace(0, max(thr * 1.6, np.percentile(res["T"], 99) * 1.1), 300)
        with fT.batch_update():
            fT.data[0].x = res["T"]
            fT.data[1].x, fT.data[1].y = xs, stats.chi2(det.dof).pdf(xs)
            ymax = float(stats.chi2(det.dof).pdf(det.dof - 2)) * 1.1
            fT.data[2].x, fT.data[2].y = [thr, thr], [0, ymax]
        q = g.q_body
        with fB.batch_update():
            fB.data[0].x, fB.data[0].y = q[:, 0], q[:, 1]
            fB.data[0].marker.color = res["bowl"] * 100
            fB.data[0].text = [f"{v * 100:.0f}" for v in res["bowl"]]
            fB.layout.title = f"Parallax bowl in the residual (cm), {res['bowl_sat']}, epoch 0"
        status.value = (f"<b>λ</b> joint {res['lam']:.1f} · pseudorange {res['lam_c']:.1f} &nbsp;|&nbsp; "
                        f"<b>P_D</b> analytic {res['pd_comb']:.2f} · Monte Carlo {res['pd_mc']:.2f} "
                        f"&nbsp;|&nbsp; dof {det.dof}, threshold {thr:.1f}, satellites {', '.join(g.svs)}")

    def on_click(trace, points, _):
        if points.xs:
            w_e.value, w_n.value = float(points.xs[0]), float(points.ys[0])

    fmap.data[0].on_click(on_click)
    fmap.data[3].on_click(on_click)
    for w in (w_epoch, w_const, w_turn, w_sv, w_d, w_e, w_n, w_map):
        w.observe(refresh, names="value")
    refresh()
    controls = W.VBox([W.HBox([w_epoch, w_const]), W.HBox([w_turn, w_sv]), W.HBox([w_d, w_map]), W.HBox([w_e, w_n])])
    return W.VBox([controls, status, W.HBox([fmap, fT]), fB])
