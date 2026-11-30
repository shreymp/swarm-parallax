# Results index

JSON files hold the numbers and logs hold the printed output of the recorded runs. `experiments/figures.py` redraws the M3 sweep and M4 figures from JSON without recomputing.

| Script | Result files | Figures |
|---|---|---|
| `m2_null.py` | `m2_null.json` | `m2_null_qq.png` |
| `m3_analytic.py scaling ablation pd` | `m3_analytic_scaling_ablation_pd.json` | `m3_scaling.png`, `m3_pd_vs_d_gps8.png`, `m3_pd_vs_d_gps_gal.png` |
| `m3_analytic.py sweeps` | `m3_analytic_sweeps.json`, `m3_sweeps.log` | `m3_sweeps.png` (via `figures.py`) |
| `m3_analytic.py dstar` | `m3_dstar_table.json` (see note) | — |
| `m3_dstar_movingref.py` | `m3_dstar_movingref.json` | — |
| `m3_nonlinear.py` | `m3_nonlinear.json` | — |
| `m4_montecarlo.py` | `m4_table4.json`, `m4_tableS2.json`, `m4_size.json`, `m4_day.json`, `m4_table4.log`, `m4_rest.log` | `m4_table4.png`, `m4_day.png`, `m4_mvp_pd.png` (via `figures.py`) |
| `m6_adaptive.py` | `m6_adaptive.json`, `.log` | — |
| `m6_adaptive.py --literal4` | `m6_adaptive_literal4.json`, `.log` | — |
| `m6_takeover.py` | `m6_takeover.json`, `.log` | — |
| `m6_family.py` | `m6_family.json`, `.log` | `m6_p2_spread.png` |
| `m6_corr.py` | `m6_corr.json`, `.log` | `m6_corr.png` |
| `scripts/make_video.py` | `video/swarm_parallax_demo.mp4` | — |

**Note on d\*.** `m3_dstar_sweeps.log` is a run that printed the d* table and then crashed in the sweeps step, so its traceback is real. `m3_dstar_table.json` was parsed from that log (its `source` field says so), so no script writes that name; rerunning `m3_analytic.py dstar` writes `m3_analytic_dstar.json`. The crash was fixed and the sweeps rerun (`m3_sweeps.log`).
