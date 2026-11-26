"""M2: null hypothesis. Legitimate windows only: is T ~ chi2(rank Q), Tc ~ chi2(rank Qc), and is the
combined false-alarm rate at most 2^-9?  Both constellation configs, both epochs, both manoeuvres,
both Doppler precisions; 20,000 windows each, random clocks, drifts, satellite offsets and lags."""

import time

import numpy as np
from scipy import stats

from common import FIGS, save_json, scenario
from swarm_parallax.detector import Detector
from swarm_parallax.montecarlo import Simulator
from swarm_parallax.plotting import INK2, MUTED, SERIES, plt, style
from swarm_parallax.scenario import Geometry
from swarm_parallax.sources import SatelliteSource

N_TRIALS = 20000
FRR = 2.0 ** -9


def run():
    out, qq = [], {}
    seed = 100
    for config in ("gps8", "gps_gal"):
        for epoch in ("03:00", "15:00"):
            for man in ("straight", "turn5"):
                for sv in (0.05, 0.005):
                    t = time.time()
                    g = Geometry(scenario(config, epoch, man, sigma_v=sv))
                    det = Detector(g)
                    null = Simulator(g, det, SatelliteSource(g), baselines=False, sat_offsets=True).run(
                        N_TRIALS, np.random.default_rng(seed))
                    seed += 1
                    n_al = int(null.alarm.sum())
                    lo, hi = stats.binomtest(n_al, N_TRIALS).proportion_ci(0.95)
                    row = dict(config=config, epoch=epoch, manoeuvre=man, sigma_v=sv, M=g.M, dof=det.dof,
                               dof_c=det.dof_c, mean_T=null.T.mean(), var_T=null.T.var(),
                               ks_p_T=stats.kstest(null.T, stats.chi2(det.dof).cdf).pvalue,
                               ks_p_Tc=stats.kstest(null.Tc, stats.chi2(det.dof_c).cdf).pvalue,
                               frr_T=float(np.mean(null.T > det.thr)), frr_Tc=float(np.mean(null.Tc > det.thr_c)),
                               frr=n_al / N_TRIALS, frr_ci=(lo, hi), seconds=time.time() - t)
                    out.append(row)
                    print(f"{config:7s} {epoch} {man:8s} sv={sv:<5} M={g.M:2d} dof={det.dof:3d}/{det.dof_c:3d} "
                          f"T mean/var {row['mean_T']:.1f}/{row['var_T']:.1f}  KS p {row['ks_p_T']:.3f}/{row['ks_p_Tc']:.3f}  "
                          f"FRR {row['frr']:.5f} [{lo:.5f},{hi:.5f}]  ({row['seconds']:.0f}s)")
                    if man == "turn5" and sv == 0.005 and epoch == "03:00":
                        qq[config] = (np.sort(null.T), det.dof, np.sort(null.Tc), det.dof_c)
    save_json("m2_null", dict(n_trials=N_TRIALS, frr_nominal=FRR, rows=out))
    plot_qq(qq)


def plot_qq(qq):
    style()
    fig, axes = plt.subplots(1, 2, figsize=(9, 4))
    for ax, (config, (T, dof, Tc, dofc)) in zip(axes, qq.items()):
        p = (np.arange(len(T)) + 0.5) / len(T)
        ax.plot(stats.chi2(dof).ppf(p), T, color=SERIES[0], label=f"joint T (dof {dof})")
        ax.plot(stats.chi2(dofc).ppf(p), Tc, color=SERIES[1], label=f"pseudorange-only Tc (dof {dofc})")
        lim = max(T.max(), Tc.max())
        ax.plot([0, lim], [0, lim], color=MUTED, lw=1, ls=":")
        ax.set_xlabel("chi-square quantile")
        ax.set_ylabel("observed score")
        ax.set_title({"gps8": "GPS, 8 satellites", "gps_gal": "GPS + Galileo"}[config])
        ax.legend(loc="upper left")
    fig.suptitle("Null scores against chi-square: 20,000 legitimate windows, 5°/s turn, precise Doppler",
                 color=INK2, fontsize=10)
    fig.savefig(FIGS / "m2_null_qq.png")
    print("wrote results/figures/m2_null_qq.png")


if __name__ == "__main__":
    run()
