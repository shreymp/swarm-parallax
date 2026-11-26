"""Generate the notebooks (run, then execute with: jupyter nbconvert --to notebook --execute --inplace)."""

from pathlib import Path

import nbformat as nbf

HERE = Path(__file__).resolve().parent


def md(s):
    return nbf.v4.new_markdown_cell(s.strip())


def code(s):
    return nbf.v4.new_code_cell(s.strip())


SETUP = """
import os, sys
from pathlib import Path
ROOT = Path.cwd().resolve().parent if Path.cwd().name == "notebooks" else Path.cwd().resolve()
os.environ.setdefault("MPLCONFIGDIR", str(ROOT / ".mplcache"))
sys.path.insert(0, str(ROOT / "src"))
import numpy as np
import matplotlib.pyplot as plt
from swarm_parallax.plotting import style, SERIES, MUTED, INK2
style()
%matplotlib inline
"""

# ---------------------------------------------------------------- 01 magnitude check
nb1 = nbf.v4.new_notebook()
nb1.cells = [
    md("""
# 01: Is the parallax as large as the paper says?

M1 of the reproduction plan. A GNSS-WASP transmitter at distance *d* produces a curved wavefront
across the swarm. Expanding the range to drone *i* at offset *q_i* from the swarm centre gives

$$\\lVert P-x_i\\rVert = \\tfrac1\\kappa - e\\cdot q_i + \\kappa h_i + O(\\kappa^2 q^3),\\qquad h_i=\\tfrac12(\\lVert q_i\\rVert^2-(e\\cdot q_i)^2)$$

The paper's values are 0.20 m at the edge and 0.40 m at the corners for *d* = 5 km, and under 1 mm for a real satellite.
"""),
    code(SETUP),
    code("""
from swarm_parallax.scenario import Scenario, Geometry
g = Geometry(Scenario())
q = g.q_body * [1, 1, 0]                     # horizontal shape
def bowl(d):                                 # extra path for a source at zenith, distance d
    P = np.array([0, 0, d])
    return np.linalg.norm(P - q, axis=1) - d
for d in (5e3, 2.2e7):
    b = bowl(d)
    print(f"d = {d/1e3:>8.0f} km: corners {b.max()*100:7.3f} cm, edge (45 m) {45**2/(2*d)*100:7.3f} cm, "
          f"inner drones {b.min()*100:6.3f} cm")
"""),
    code("""
fig, axes = plt.subplots(1, 2, figsize=(9, 3.8))
for ax, d, title in zip(axes, (5e3, 2.2e7), ("transmitter at 5 km", "real satellite (22,000 km)")):
    b = bowl(d) * 100
    sc = ax.scatter(q[:, 0], q[:, 1], c=b, s=420, cmap="Blues", vmin=0, vmax=max(b.max(), 1e-3), edgecolor="#fcfcfb")
    for (x, y), v in zip(q[:, :2], b):
        ax.text(x, y, f"{v:.1f}" if d < 1e6 else f"{v*1e3:.2f}µ", ha="center", va="center", fontsize=8,
                color="#0b0b0b" if v < 0.6 * b.max() else "#ffffff")
    ax.set_aspect("equal"); ax.set_title(title); ax.set_xlabel("x (m)"); ax.set_ylabel("y (m)")
    ax.set_xlim(-65, 65); ax.set_ylim(-65, 65); ax.grid(False)
    fig.colorbar(sc, ax=ax, label="extra path (cm)" if d < 1e6 else "extra path (cm, labels µm·10)")
fig.suptitle("Wavefront curvature across a 90 m, 4×4 swarm (source at zenith)", color=INK2, y=1.02)
plt.show()
"""),
    md("""
## What survives the nuisances

The attacker's per-satellite delay adds the same value to every drone. A receiver clock adds the same value to every satellite. Velocities, Doppler tracking lags and the UWB shape error are also unknown. The detector projects all of these out. What survives in the pseudorange residual for each satellite is the parallax pattern below, for the A1 attacker (transmitters flying with the swarm, delays exact at its centre).
"""),
    code("""
from swarm_parallax.detector import Detector
from swarm_parallax.experiment import signal_residual
from swarm_parallax.sources import P1Source, SatelliteSource, P3Source
det = Detector(g)
r, d2, nf, view = signal_residual(det, g, P1Source(g, 5000.0))
rc = r[: det.n_obs].reshape(g.sc.K, g.N, g.M) * g.sc.sigma_rho * 100   # cm, epoch x drone x sat
fig, axes = plt.subplots(2, 4, figsize=(12, 6))
lim = np.abs(rc[0]).max()
for j, ax in enumerate(axes.ravel()):
    sc = ax.scatter(g.q_body[:, 0], g.q_body[:, 1], c=rc[0, :, j], cmap="RdBu_r", vmin=-lim, vmax=lim, s=200)
    ax.set_title(f"{g.svs[j]}  el {g.elevations()[j]:.0f}°", fontsize=9)
    ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([]); ax.grid(False)
fig.colorbar(sc, ax=axes, label="pseudorange residual (cm)", shrink=0.8)
fig.suptitle("Residual left after removing clocks, delays, velocities, lags and shape error (epoch 0, d = 5 km)", color=INK2, y=1.0)
plt.show()
for name, src in [("legitimate", SatelliteSource(g)), ("exact shift P3", P3Source(g))]:
    rr, *_ = signal_residual(det, g, src)
    print(f"{name:15s}: max |pseudorange residual| {np.abs(rr[:det.n_c]).max()*0.3:.1e} m, "
          f"max |range-rate residual| {np.abs(rr[det.n_c:]).max()*g.sc.sigma_v:.1e} m/s")
lam, lam_c = det.scores(r)
print(f"GNSS-WASP A1 at 5 km: noncentrality λ joint {lam:.1f}, pseudorange-only {lam_c:.1f} (paper: 25.2 / 45.9 at 03:00 / 15:00)")
"""),
]

# ---------------------------------------------------------------- 02 demo
nb2 = nbf.v4.new_notebook()
nb2.cells = [
    md("""
# 02: Move the spoofer, watch the test respond

An interactive demo of the swarm parallax test (M5).

**Run it in JupyterLab** (`.venv/bin/jupyter lab`). Then:

* **d (km)** sets how far the GNSS-WASP transmitters are from the swarm.
* **R east / R north**, or a **click on the map**, moves the point the attack is aimed at, relative to the swarm centre. R on the centre (0, 0) is the paper's hardest case (A1), where every position-level check sees nothing.
* **manoeuvre** and **Doppler σ** show why a formation turn with a precise-Doppler receiver is so strong.
* **GNSS** adds Galileo: every extra constellation costs the attacker one transmitter per satellite and gives the swarm more evidence.

The histogram shows 300 Monte Carlo windows of the test statistic *T* under the current attack. The grey curve is its χ² distribution on legitimate signals, and the dashed line is the alarm threshold (FRR 2⁻⁹ per window, split between the joint and pseudorange-only tests). The bowl panel shows the parallax pattern left in one satellite's residual after all nuisances are removed. Ticking **show P_D map** draws the analytic detection probability for every aim point on a ±1.5 km grid, in the style of GNSS-WASP's detection map. It takes about 10 s per new scenario.
"""),
    code(SETUP),
    code("""
from swarm_parallax.demo import ui
ui()
"""),
    md("""
## Static view (for readers without a live kernel)

The same quantities for a few transmitter distances, computed when the notebook was last executed.
"""),
    code("""
from scipy import stats
from swarm_parallax.demo import setup, evaluate
fig, axes = plt.subplots(1, 3, figsize=(13, 3.6), sharey=False)
cases = [("straight, σv 0.05", 0.0, 0.05), ("turn 5°/s, σv 0.05", 5.0, 0.05), ("turn 5°/s, σv 0.005", 5.0, 0.005)]
for ax, (title, tr, sv) in zip(axes, cases):
    g, det = setup("15:00 UTC", "GPS (8 sats)", tr, sv)
    xs = np.linspace(0, 400, 400)
    ax.plot(xs, stats.chi2(det.dof).pdf(xs), color=MUTED, lw=2, label="legitimate (χ²₆₄)")
    for d, col in zip((20, 10, 5), SERIES):
        res = evaluate(g, det, d, 0.0, 0.0, n_mc=600)
        ax.hist(np.clip(res["T"], 0, 400), bins=60, range=(0, 400), density=True, color=col, alpha=0.55,
                label=f"{d} km: P_D {res['pd_mc']:.2f}")
    ax.axvline(det.thr, color="#eb6834", ls="--", lw=1.5)
    ax.set_title(title); ax.set_xlabel("T"); ax.set_xlim(0, 400)
    ax.legend(fontsize=8)
axes[0].set_ylabel("density")
fig.suptitle("Swarm test statistic under GNSS-WASP A1, 16 drones, 15:00 UTC (T clipped at 400)", color=INK2, y=1.03)
plt.show()
"""),
]

for name, nb in (("01_magnitude_check.ipynb", nb1), ("02_demo_drag_the_spoofer.ipynb", nb2)):
    nb.metadata["kernelspec"] = {"name": "python3", "display_name": "Python 3", "language": "python"}
    nbf.write(nb, HERE / name)
    print("wrote", name)
