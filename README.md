# swarm-parallax

An independent reproduction of **Park & Yoo, "Detecting Formation-Preserving GNSS Spoofing of UAV Swarms through Transmitter Parallax in Pseudorange and Doppler"** (arXiv 2611.26023, Nov 2026).

GNSS-WASP spoofs a drone swarm with one transmitter per satellite, a few kilometres away. It moves the whole swarm without breaking its formation, so formation checks miss it. The transmitters are close, though, so their wavefronts are curved across the swarm. With a transmitter 5 km away, a 90 m swarm sees a 20–40 cm "bowl" in arrival times, and no choice of delays can flatten it. The detector is a linearized likelihood-ratio test on the pseudoranges and Doppler every drone already measures. It treats every clock, attacker delay, velocity, tracking lag and formation error as unknown.

Everything here is simulation: Python, real broadcast orbits for GPS and Galileo, no hardware and no transmission.

## Status

Milestones M1–M6 of `PLAN.md` are done: the reproduction, the interactive demo, and the attacker who strikes back. `REPRODUCTION.md` has the full comparison and pre-registered choices. Highlights:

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
| Adaptive attacker, 16 drones, straight: λ after optimization / GNSS-WASP | 1.000 / 0.999 | 0.993 / 0.986 |
| Adaptive attacker, 4 drones: d* factor | 0.89–1.00 | 0.76–0.96 |
| Slow takeover at 1 m/s, 5 km: detected within 59 s | 1.00 in every condition | 0.96–1.00 |
| Ground array (P2): heights ±1 m / ±0.3 m / flat | 1.00 / 0.10, 0.02 / 0.00 | 1.00 / 0.08, 0.02 / 0.00 |
| Correlated noise, τc ≥ 2 s: FRR, white test / whitened test | 0.96–1.00 / 0.000–0.004 | 0.88–1.00 / 0.0005–0.0035 |

Findings about the paper (details in `REPRODUCTION.md` §2):
- Its λ_req = 38.4 is the full-FRR value. For the combined test, which splits the FRR, it's 41.7, so its closed-form evasion distances are about 4% long.
- Its empirical FRR (0.0006–0.0013) runs below nominal. That is consistent with our P_D running 0–0.16 higher in the mid-range, but the text doesn't say why its FRR is low.
- Over 60 s turning windows, the H1 basis needs a swarm-referenced (moving) reference point to keep its evidence. With it, our 60 s evasion distances match the paper's: 13.7/15.8 km against 14.2/15.0 km.
- Read literally, the adaptive attacker's bounds let a reference offset move transmitters about 350 m farther away, which looks like a 5–7% gain but is just a larger d. With range held fixed, GNSS-WASP's placement is the global optimum of the linearized problem for 16 drones in straight flight. Elsewhere our search finds a little more (16 drones turning) or less (4 drones) than the paper's, and detection barely moves in either case. The paper's 4-drone straight-flight numbers sit closer to the literal reading of its bounds.

## The attacker strikes back (M6)

- **Delays can't hide the parallax.** Each transmitter sends one signal, so any delay or frequency offset the attacker adds reaches every drone alike. That is exactly the per-satellite nuisance the test projects out. Cancelling the bowl would need a separate beam per drone, roughly 40 m of antenna aperture per transmitter at 5 km. That is a different threat model, and the paper puts it out of scope.
- **Moving the transmitters barely helps.** The search optimizes 43 parameters (direction, extra velocity, reference offset) against both tests. Against 16 drones it gains nothing in straight flight. Against 4 drones of the same width it shortens d* by at most 11%.
- **Going slowly doesn't help.** With a 1 m/s takeover, the swarm alarms within a median 0.5–9.5 s, with the swarm moved only 0.5–9.5 m, because the parallax depends on the transmitter distance, not the offset.
- **Ground arrays are seen once heights differ.** P2 keeps every inter-drone distance exactly, so distance checks never see it. The mirror law makes the swarm test see it once heights differ by about ±0.5 m.
- **Correlated noise is the real limit.** With noise correlated over seconds, straight-flight detection at 5 km collapses even with the whitened test, as the paper says. P_D is at most 0.063 for 10 s windows at τc ≥ 2 s, and at most 0.078 for 30 s windows at τc ≥ 5 s. Turning with precise Doppler still detects every window.

## Layout

```
src/swarm_parallax/   rinex, orbits, frames       broadcast-ephemeris propagation (own RINEX 3 parser)
                      scenario                    swarm geometry and trajectories, satellite selection
                      sources                     satellites, GNSS-WASP P1 (A0/A1/adaptive), slow takeover, P0, P2, P3, H1 family
                      measurements                Eqs. (1)-(2): pseudorange and range rate, clocks, lags, noise
                      detector                    nuisance projection, H1 Jacobian basis, combined GLRT
                      positioning, montecarlo     per-drone fixes, baselines (B1/B1w/B1c, RAIM), MC engine, correlated noise
                      adaptive                    the attacker who knows the detector (bounded least squares)
                      demo                        interactive dashboard
experiments/          m2_null, m3_analytic, m3_nonlinear, m3_dstar_movingref, m4_montecarlo, figures,
                      m6_adaptive, m6_takeover, m6_family, m6_corr  →  results/
notebooks/            01_magnitude_check, 02_demo_drag_the_spoofer
tests/                gate checks (pytest)
```

## Running

```bash
uv venv --python 3.14 .venv && uv pip install --python .venv/bin/python -e ".[demo,dev]"
.venv/bin/python scripts/fetch_data.py          # ephemeris + paper source, SHA-256 verified
.venv/bin/python -m pytest -q
cd experiments && ../.venv/bin/python m2_null.py && ../.venv/bin/python m3_analytic.py && ../.venv/bin/python m4_montecarlo.py
../.venv/bin/python m6_family.py && ../.venv/bin/python m6_takeover.py && ../.venv/bin/python m6_corr.py && ../.venv/bin/python m6_adaptive.py   # adaptive: ~20 min
.venv/bin/jupyter lab notebooks/02_demo_drag_the_spoofer.ipynb
```

## Key figures

- `results/figures/m3_pd_vs_d_gps8.png` and `m3_pd_vs_d_gps_gal.png`: detection against transmitter distance
- `results/figures/m4_mvp_pd.png`: detection against swarm size, manoeuvre and distance (Monte Carlo)
- `results/figures/m4_table4.png`: our test against the GNSS-WASP countermeasure and RAIM on the same data
- `results/figures/m4_day.png`: a day of satellite geometry, GPS alone against GPS+Galileo
- `results/figures/m6_corr.png`: the whitened test against noise correlation time; turning beats correlated noise
- `results/figures/m6_p2_spread.png`: the ground array against the swarm's height spread (mirror law)
- `results/figures/m3_scaling.png`, `m2_null_qq.png`, `m3_sweeps.png`
