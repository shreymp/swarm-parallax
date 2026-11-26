# swarm-parallax

An independent reproduction of **Park & Yoo, "Detecting Formation-Preserving GNSS Spoofing of UAV Swarms through Transmitter Parallax in Pseudorange and Doppler"** (arXiv 2611.26023, Nov 2026).

GNSS-WASP spoofs a drone swarm with one transmitter per satellite, a few kilometres away. It moves the whole swarm without breaking its formation, so formation checks miss it. The transmitters are close, though, so their wavefronts are curved across the swarm. With a transmitter 5 km away, a 90 m swarm sees a 20–40 cm "bowl" in arrival times, and no choice of delays can flatten it. The detector is a linearized likelihood-ratio test on the pseudoranges and Doppler every drone already measures. It treats every clock, attacker delay, velocity, tracking lag and formation error as unknown.

Everything here is simulation: Python, real broadcast orbits for GPS and Galileo, no hardware and no transmission.

## Status

Milestones M1–M5 of `PLAN.md` are done. `REPRODUCTION.md` has the full comparison and pre-registered choices. Highlights:

| Check | Ours | Paper |
|---|---|---|
| Bowl at the edge and corners, d = 5 km | 0.20 / 0.40 m | 0.20 / 0.40 m |
| Null: T ~ χ²₆₄, combined FRR (20,000 windows × 16 conditions) | KS pass; FRR 0.0013–0.0023 | FRR 0.0006–0.003 (nominal 0.00195) |
| λ ∝ d^k | k = −2.001 | −2.00 |
| Ablation λ: static/known clocks → unknown clocks → moving + UWB → turn → turn + precise Doppler | 170 → 35 → 25 → 45 → 1255 (03:00 UTC) | 170 → 35.5 → 25.2 → 44.3 → 1281 |
| P_D at 5 km, straight flight (MC) | 0.19 / 0.67 | 0.18 / 0.59 |
| P_D at 5 km, 5°/s turn, precise Doppler | 1.00 / 1.00 | 1.00 / 1.00 |
| GNSS-WASP countermeasure, same data | ≤ 0.021 | ≤ 0.05 |
| Nonlinear fit, transmitter range | 4.97–5.04 km | 4.99–5.01 km |
| Evasion distance d*, 90 m, 10 s: straight / 5°/s turn, precise Doppler | 3.9/5.2, 27.4/44.1 km | 3.4/5.6, 27.3/42.9 km |
| Full day, straight, 5 km: GPS / GPS+Galileo, median (min) | 0.52 (0.06) / 0.91 (0.26) | 0.52 (0.06) / 0.91 (0.26) |

Findings about the paper (details in `REPRODUCTION.md` §2):
- Its λ_req = 38.4 is the full-FRR value. For the combined test, which splits the FRR, it's 41.7, so its closed-form evasion distances are about 4% long.
- Its empirical FRR (0.0006–0.0013) runs below nominal. That is consistent with our P_D running 0–0.16 higher in the mid-range, but the text doesn't say why its FRR is low.
- Over 60 s turning windows, the H1 basis needs a swarm-referenced (moving) reference point to keep its evidence. With it, our 60 s evasion distances match the paper's: 13.7/15.8 km against 14.2/15.0 km.

## Layout

```
src/swarm_parallax/   rinex, orbits, frames       broadcast-ephemeris propagation (own RINEX 3 parser)
                      scenario                    swarm geometry and trajectories, satellite selection
                      sources                     satellites, GNSS-WASP P1 (A0/A1/adaptive), P0, P3, H1 family
                      measurements                Eqs. (1)-(2): pseudorange and range rate, clocks, lags, noise
                      detector                    nuisance projection, H1 Jacobian basis, combined GLRT
                      positioning, montecarlo     per-drone fixes, baselines (B1/B1w/B1c, RAIM), MC engine
                      demo                        interactive dashboard
experiments/          m2_null, m3_analytic, m3_nonlinear, m3_dstar_movingref, m4_montecarlo, figures  →  results/
notebooks/            01_magnitude_check, 02_demo_drag_the_spoofer
tests/                gate checks (pytest)
```

## Running

```bash
uv venv --python 3.14 .venv && uv pip install --python .venv/bin/python -e ".[demo,dev]"
.venv/bin/python scripts/fetch_data.py          # ephemeris + paper source, SHA-256 verified
.venv/bin/python -m pytest -q
cd experiments && ../.venv/bin/python m2_null.py && ../.venv/bin/python m3_analytic.py && ../.venv/bin/python m4_montecarlo.py
.venv/bin/jupyter lab notebooks/02_demo_drag_the_spoofer.ipynb
```

## Key figures

- `results/figures/m3_pd_vs_d_gps8.png` and `m3_pd_vs_d_gps_gal.png`: detection against transmitter distance
- `results/figures/m4_mvp_pd.png`: detection against swarm size, manoeuvre and distance (Monte Carlo)
- `results/figures/m4_table4.png`: our test against the GNSS-WASP countermeasure and RAIM on the same data
- `results/figures/m4_day.png`: a day of satellite geometry, GPS alone against GPS+Galileo
- `results/figures/m3_scaling.png`, `m2_null_qq.png`, `m3_sweeps.png`
