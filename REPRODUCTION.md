# Reproduction log: arXiv 2611.26023v1

This file compares our numbers with the paper's, condition by condition, and lists every place where we had to choose something the paper leaves open. Paper numbers come from the LaTeX source (`data/paper/src/main.tex`, fetched by `scripts/fetch_data.py`).

## 1. Modelling choices

This was not a pre-registered study, and earlier versions of this file were wrong to use that word. What can be said:
- We had read the paper in full, including its results, before choosing anything.
- The main choices were written into the code (`scenario.py`, `sources.py`, `detector.py`) before the first run that put our numbers next to the paper's. This table was written just after that run.
- Git can't confirm that order. M1–M5 were first committed together, after the comparisons. The published history was also rewritten before and shortly after release, to place it on GitHub's initial commit (dated 29 November, so later than the commits above it), edit commit messages, and remove local paths from logs.

Some choices were made or changed **after** seeing results, and should be read that way:

| Later change | What prompted it |
|---|---|
| Moving-reference basis (M3) | The fixed reference lost evidence over 60 s turns, against the paper's Table 3. Both are reported; the fixed one stays the default |
| Windowed RAIM, B2w (M4) | Per-epoch RAIM was far weaker than the paper's. Both are reported |
| Doppler-trace test limit (M1) | Loosened from the paper's 1e-5 m/s to 1e-4 m/s after we measured 3e-5 m/s |
| Adaptive attacker: objective, search method and range-fixed box (M6) | See M6 |

From here on, choices are committed before the comparison they affect.

| Open point | Our choice |
|---|---|
| Swarm heading | North at window start |
| ±3 m height pattern | Drone at grid (row r, col c) gets [−3, 0, +3][(r + c) mod 3] m, re-centred to zero mean |
| Formation turn | Coordinated left turn. The centre follows an arc of radius V/ω and the formation yaws with it, so v_i − v_0 = ω × q_i as in the paper |
| Epochs | t_k = t0 + k·Δt, k = 0…K−1, with t0 the start time in UTC (GPS = UTC + 18 s) |
| Satellite selection | Elevation at the swarm centre at t0, 15° mask, highest first. Capped at 8 for the GPS-only baseline; all visible satellites for GPS+Galileo |
| Ephemeris record | One record per SV per window: the latest Toe ≤ t0. Healthy records only. Galileo uses I/NAV records (F/NAV duplicates dropped) |
| Light time and Sagnac | Not modelled. Generator and defender share the orbit function, so this can neither create nor hide a trace |
| UWB shape error | Constant per drone over the window, in body axes, σ_X = 0.1 m per axis |
| Tracking lag | τ_i ~ U(0, 10 ms). The lag term τ_i·z_ij uses the received signal's LOS acceleration in the data and the ephemeris and planned trajectory in the defender's model |
| H1 parametrization | About the planned centre at mid-window. Direction offsets along two axes ⟂ LOS (time from mid-window). κ-rate time measured from window start, so forward steps keep κ > 0 |
| Forward-difference steps | Direction 1e-5 rad, rate 1e-5 rad/s, acceleration 1e-6 rad/s², κ 1e-5 m⁻¹, κ-rate 1e-6 m⁻¹ s⁻¹ |
| Defender positions | UWB shape placed at the centroid of the drones' own GNSS fixes. Under attack this centroid is shifted by about L − R |
| Configurations | **Baseline**: GPS only, 8 highest satellites, as in the paper's Tables 3, 4, S2 and 6. **GPS+Galileo**: all satellites above 15°, one receiver clock and drift per system per drone, as in the paper's §7.5 |

## 2. Findings about the paper itself

1. **λ_req.** The paper states λ_req = 38.4 "for P_D = 0.5 at 64 degrees of freedom and FRR/2". We get 38.40 at the full FRR of 2⁻⁹ and **41.68 at FRR/2**. The ablation table's pseudorange-only P_D values also match a single test at the full FRR (see §3, M3). The paper's closed-form examples (e.g. "4.0 vs 3.5 km") therefore used the full-FRR value. For the combined test, which splits the FRR, closed-form d* from 38.4 comes out about 4% longer (√(41.68/38.4) = 1.042). We can't tell which λ_req the interpolated Table 3 values used. We report both.
2. **Satellite count with Galileo.** The paper says "up to 17 satellites" with GPS+Galileo. From the same IGS file, after health filtering, we see 11–20 above 15° over the day (median 15). GPS alone matches the paper exactly: 6–10.
3. **Effective false-alarm rate.** The paper's empirical FRR (0.0006–0.0013 over 20,000 windows) is below its nominal 2⁻⁹. Ours is at nominal. Our joint and pseudorange-only scores correlate at 0.58–0.82 under H0, yet their tail exceedances barely overlap, so each branch alarms at about FRR/2 and the OR at about FRR. A combined FRR near 0.001 would follow if the paper's two branches were nearly identical, or if its implementation were conservative. The text doesn't let us tell which. Either way, an effective FRR of 0.0006–0.001 would account for part of our 0–0.16 higher Monte Carlo P_D in the mid-range (see M4).
4. **Long turning windows depend on the H1 reference.** With a fixed reference point, the linearized basis loses evidence over 60 s turns. Referencing it to the planned swarm-centre trajectory recovers the paper's 60 s numbers (see M3, Table 3). The paper doesn't say which it used.
5. **Joint basis in straight flight.** The paper's joint test lost evidence in straight flight with precise Doppler (20.8 against 25.2). Ours doesn't (24.9 against 24.9). This is a parametrization difference, and the combined test covers both cases. It shows again in the slow-takeover table (M6).
6. **The adaptive attacker's "fixed d".** With d measured from R, as the text reads, a ±200 m reference offset lets transmitters sit up to about 5.35 km from the swarm. That makes λ look 5–7% lower for 16 drones in straight flight when nothing about the attack has improved. We hold transmitters at 5 km from the swarm centre instead (M6).
7. **The adaptive search lands elsewhere.** For 16 drones in straight flight we agree: GNSS-WASP's placement can't be improved, and for us that holds as the global minimum of the linearized problem. Turning with precise Doppler, our search finds 3–8% more reduction than the paper's.
   - **4 drones, straight flight:** our search finds less than the paper's. The literal box halves that gap (0.772 / 0.920 against 0.739 / 0.872), so the paper may have used it there.
   - **4 drones, turning:** the gap stays large under either reading (0.83 / 0.89 against 0.58 / 0.79), and we don't know why.

   None of this changes detection: Monte Carlo P_D at 5 km moves by at most 0.014.
8. **Takeover delays.** Ours run 1 s shorter than the paper's in the cases with a short, sharp alarm. That fits a one-epoch difference in how the delay is counted, and the text doesn't settle it.

## 3. Results against the paper

Filled in as each milestone lands. Ours / paper. Times are 03:00 / 15:00 UTC.

### M1: geometry and magnitude
| Quantity | Ours | Paper |
|---|---|---|
| Bowl at the edge, d = 5 km | 0.2025 m | 0.20 m |
| Bowl at the corners | 0.405 m | 0.40 m |
| Bowl at q = 15 m (1-D) | 0.0225 m | 2 cm |
| Real satellite | < 0.1 mm | < 1 mm |
| Legitimate signals and exact shift (P3): residual | ≤ 3e-13 m/s, 0 m | 0 m, < 4e-6 m/s |
| rank Q, rank Q_c (GPS, M = 8) | 64, 64 | 64 |

The Doppler trace in straight flight with transmitters flying along (A1) is ≤ 3e-5 m/s, against the paper's "below 1e-5 m/s". Earth rotation's share of the transmitters' sideways motion is absorbed exactly by the velocity nuisances. What remains comes from orbital motion and is under 1% of even the precise Doppler noise (0.005 m/s).

### M2: null hypothesis (`experiments/m2_null.py`, `results/m2_null.json`, `results/figures/m2_null_qq.png`)

The test ran on 20,000 legitimate windows in each of 16 conditions: 2 configurations × 2 epochs × {straight, 5°/s turn} × {σ_v 0.05, 0.005}. Each window had random receiver clocks (±300 km), drifts, satellite offsets (±3 km) and tracking lags.

| | Ours | Paper |
|---|---|---|
| rank Q / Q_c, GPS (M = 8) | 64 / 64 | 64 |
| rank, GPS+Galileo (M = 17 / 16) | 136 / 128 | not stated |
| T mean / variance, GPS | 63.8–64.1 / 126–130 | χ²₆₄: 64 / 128 |
| KS p-values, T and T_c (32 tests) | 0.015–0.93 | — |
| Combined FRR, GPS | 0.0013–0.0019 | 0–0.003 (2000 trials); 0.0006–0.0013 (20,000 trials) |
| Combined FRR, GPS+Galileo | 0.0016–0.0023 | — |

Every 95% binomial interval contains the nominal 2⁻⁹ = 0.00195. Our null is χ² by construction: the residual is an exact projection of white noise, including the ridge prior rows. The paper's empirical FRR sits below nominal, which suggests its implementation is slightly conservative. See M4.

### M3: deterministic checks (`experiments/m3_analytic.py`, `m3_nonlinear.py`)

| Check | Ours | Paper |
|---|---|---|
| log-log slope of λ against d (2–100 km) | −2.0013 to −2.0019 | −1.998 to −2.002 |
| Pseudorange λ ratio, 300 m / 90 m swarm | 122.5 / 122.6 | 123.0–123.7 (predicted 123.5) |
| Nonlinear fit: fitted transmitter range | 4.97–5.04 km | 4.99–5.01 km |
| Linear vs nonlinear λ | < 0.01% | ≤ 2% |

The width ratio is 0.8% below (300/90)⁴. The ±3 m height levels don't scale with width, which is the likely cause.

**Ablation (paper Table 6).** λ is for the A1 attacker at 5 km with 16 drones. Pseudorange-only P_D is shown for a single test at the full FRR, which reproduces the paper's P_D column.

| Stage | λ ours (03:00 / 15:00) | λ paper | P_D ours | P_D paper |
|---|---|---|---|---|
| static, clocks known | 170.1 / 173.3 | 170 / 173 | 1.00 / 1.00 | 1.00 / 1.00 |
| + unknown receiver clocks | 34.8 / 48.4 | 35.5 / 48.4 | 0.41 / 0.72 | 0.41 / 0.76 |
| + moving swarm, UWB shape | 24.9 / 45.8 | 25.2 / 45.9 | 0.20 / 0.67 | 0.20 / 0.66 |
| + Doppler σ_v 0.005 (combined, analytic bound) | — | — | 0.15 / 0.59 | 0.15 / 0.59 |
| + turn 5°/s, σ_v 0.05 (joint) | 44.9 / 67.3 | 44.3 / 66.9 | 0.57 / 0.91 | 0.47 / 0.90 |
| + turn 5°/s, σ_v 0.005 (joint) | 1255 / 3256 | 1281 / 3253 | 1.00 / 1.00 | 1.00 / 1.00 |

**Joint basis in straight flight with precise Doppler.** Our joint test keeps the full pseudorange evidence (λ 24.9, the same as pseudorange-only). The paper reports that its joint test captured less (20.8 against 25.2), which is why it introduced the combined test. In our H1 parametrization, the direction-rate terms can cancel the Doppler pattern of a near static source, so the joint basis also contains the "bowl without Doppler" pattern of a transmitter flying along. The paper doesn't specify its parametrization at this level, so this is an implementation difference. The combined test remains valid and costs us nothing.

**Detection against distance (paper Fig. 5 and Table S2, analytic).** GPS 8 satellites, P_D per 10 s window, 03:00 / 15:00 UTC.

| Condition | 2 km | 5 km | 10 km | 20 km | d* |
|---|---|---|---|---|---|
| straight, σ_v 0.05 | 1.00 / 1.00 | 0.15 / 0.59 | 0.01 / 0.02 | 0.00 / 0.00 | 3.9 / 5.2 km |
| turn 5°/s, σ_v 0.05 | 1.00 / 1.00 | 0.57 / 0.91 | 0.02 / 0.05 | 0.00 / 0.00 | 5.2 / 6.4 km |
| turn 5°/s, σ_v 0.005 | 1.00 / 1.00 | 1.00 / 1.00 | 1.00 / 1.00 | 0.97 / 1.00 | 27.4 / 44.1 km |
| turn 10°/s, σ_v 0.005 | 1.00 / 1.00 | 1.00 / 1.00 | 1.00 / 1.00 | 1.00 / 1.00 | 60.4 / 85.1 km |

Paper: "2 km always detected; 5 km straight 0.13–0.60; turn 0.47–0.86 ordinary Doppler, 1.00 precise, P_D ≥ 0.95 out to 20 km."

With **GPS+Galileo** (all satellites above 15°), straight flight at 5 km gives 0.97 / 0.97 and d* is 6.7 / 6.7 km. The 5°/s turn with precise Doppler gives d* of 61 / 58 km, and the 10°/s turn gives 124 / 117 km. The two epochs agree closely by coincidence: they have different satellites (17 vs 16) but almost the same λ (103.4 vs 102.3).

**Evasion distance (paper Table 3).** d* in km, combined test, A1, 03:00 / 15:00. "Interp." means P_D = 0.5 interpolated on a 1–200 km grid. The closed form, Eq. (7) with λ_req at FRR/2, agrees with the interpolation to within 1% everywhere.

| Width | Manoeuvre, σ_v | 10 s ours | 10 s paper | 30 s ours | 30 s paper | 60 s ours | 60 s paper |
|---|---|---|---|---|---|---|---|
| 90 m | straight | 3.9 / 5.2 | 3.4 / 5.6 | 6.0 / 8.9 | 6.8 / 8.2 | 8.0 / 12.5 | 7.6 / 13.8 |
| 90 m | turn 5°/s, 0.05 | 5.2 / 6.4 | 5.4 / 7.0 | 9.5 / 11.1 → **9.7 / 11.2** | 9.1 / 12.3 | 9.8 / 12.2 → **13.7 / 15.8** | 14.2 / 15.0 |
| 90 m | turn 5°/s, 0.005 | 27.4 / 44.1 | 27.3 / 42.9 | 55.6 / 78.2 → 55.7 / 78.4 | 59.0 / 74.8 | 78.2 / 106.8 → 80.1 / 108.5 | 74.1 / >100 |
| 90 m | turn 10°/s, 0.005 | 60.4 / 85.1 | 67.4 / 78.9 | 112 / 151 | >100 / >100 | 157 / >200 | >100 / >100 |
| 300 m | straight | 42.7 / 57.9 | 42.2 / 65.3 | 66.7 / 98.7 | 71.5 / 97.4 | 88.8 / 137.7 | 82.2 / >100 |

Values after an arrow (→) use the **moving-reference H1 basis** (`Detector(..., moving_ref=True)`, `experiments/m3_dstar_movingref.py`).

**Long turning windows.** With the default fixed-point H1 reference, the 60 s, 5°/s, ordinary-Doppler row barely improved on 30 s (9.8 against 9.5 km). λ_code even *fell* from 100 to 87. The basis was losing evidence, not the data. During a 60 s coordinated turn the swarm circles about 300° on a 115 m radius, so a near source fixed in space swings by about 1.3° as seen from the swarm, and the 8-parameter polynomial family can't follow it. A GNSS-WASP A1 transmitter flies along and doesn't swing. Referencing the H1 family to the planned swarm-centre trajectory leaves every 10 s and straight-flight number unchanged, raises 60 s turning λ from 160 to 312 (joint) and from 87 to 207 (pseudorange), and brings the row to 13.7 / 15.8 km against the paper's 14.2 / 15.0. We keep the fixed reference as the default and report both. We'd recommend the moving reference for windows longer than about 20 s in a turn.

Elsewhere the agreement is within 0–15%. The largest gaps (10 s straight, 3.9 against 3.4 km; 10°/s turn, 60.4 against 67.4 km) go in both directions, consistent with the paper interpolating d* from Monte Carlo P_D points carrying ±0.03 standard errors. The paper's own closed form for the first case is 4.0 km, the same as ours at its λ_req.

### M4: Monte Carlo (`experiments/m4_montecarlo.py`, `results/m4_*.json`, `results/figures/m4_*.png`)

Our test and the baselines run on the same noisy windows. Each condition uses 2000 attacked windows (standard error ≤ 0.011; the paper used 300, standard error ≤ 0.03). Baseline thresholds are empirical quantiles of 20,000 legitimate windows per condition.

**Table 4 (GPS, 8 satellites, A1, 16 drones, 10 s).** Values are P_D, 03:00 / 15:00.

| Condition | d | B1/B1w/B1c max, ours | paper | B2 / B2w, ours | B2 paper | Swarm test, ours | Swarm test, paper |
|---|---|---|---|---|---|---|---|
| straight, σ_v 0.05 | 5 km | 0.009 / 0.003 | ≤ 0.03 | 0.001 / 0.006, 0.007 / 0.011 | 0.01 / 0.06 | **0.19 / 0.67** | 0.18 / 0.59 |
| straight, σ_v 0.005 | 5 km | 0.008 / 0.002 | ≤ 0.05 | 0.002 / 0.003, 0.005 / 0.018 | 0.00 / 0.07 | **0.18 / 0.68** | 0.14 / 0.61 |
| turn 5°/s, σ_v 0.05 | 5 km | 0.005 / 0.004 | ≤ 0.01 | 0.001 / 0.004, 0.007 / 0.007 | 0.00 / 0.02 | **0.59 / 0.91** | 0.48 / 0.88 |
| turn 5°/s, σ_v 0.005 | 5 km | 0.007 / 0.002 | ≤ 0.01 | ≤ 0.006 | 0.01 / 0.02 | **1.00 / 1.00** | 1.00 / 1.00 |
| turn 5°/s, σ_v 0.005 | 10 km | 0.004 / 0.002 | < 0.01 | ≤ 0.004 | 0.00 / 0.01 | **1.00 / 1.00** | 1.00 / 1.00 |
| GNSS-WASP grid, static | 5 km | 0.021 / 0.002 | ≤ 0.15 | 0.007 / 0.021, 0.015 / 0.124 | 0.01 / 0.36 | **0.07 / 0.72** | 0.09 / 0.69 |
| GNSS-WASP grid, turn 10°/s | 5 km | 0.011 / 0.004 | ≤ 0.07 | 0.006 / 0.015, 0.007 / 0.094 | 0.02 / 0.34 | **0.98 / 1.00** | 0.88 / 1.00 |

The empirical FRR of our combined test was 0.0008–0.0022 across these runs.

**Table S2 (Monte Carlo, P_D at 2 / 5 / 10 / 20 km, 03:00 / 15:00).**

| Condition | Ours | Paper |
|---|---|---|
| straight, 0.05 | 1.00/1.00, 0.18/0.63, 0.01/0.03, 0.00/0.00 | 1.00/1.00, 0.17/0.60, 0.01/0.03, 0.00/0.00 |
| straight, 0.005 | 1.00/1.00, 0.20/0.69, 0.01/0.04, 0.00/0.00 | 1.00/1.00, 0.13/0.53, 0.00/0.01, 0.00/0.00 |
| turn 5°/s, 0.05 | 1.00/1.00, 0.59/0.92, 0.03/0.05, 0.00/0.00 | 1.00/1.00, 0.47/0.86, 0.00/0.04, 0.00/0.00 |
| turn 5°/s, 0.005 | 1.00/1.00, 1.00/1.00, 1.00/1.00, 0.97/1.00 | 1.00/1.00, 1.00/1.00, 1.00/1.00, 0.95/1.00 |
| turn 10°/s, 0.05 | 1.00/1.00, 1.00/1.00, 0.12/0.46, 0.01/0.02 | 1.00/1.00, 0.98/1.00, 0.08/0.36, 0.00/0.01 |
| turn 10°/s, 0.005 | all 1.00 | all 1.00 |

**Reading the Monte Carlo comparison.**
- Every qualitative claim reproduces. The GNSS-WASP countermeasure stays at ≤ 0.02 wherever our test detects; a turn with precise Doppler detects every window out to 10–20 km; 2 km is always detected.
- In the mid-range (P_D 0.1–0.9), our P_D runs 0–0.16 above the paper's, while λ agrees to about 2%. Two effects contribute:
  - The paper's analytic P_D is max(P_D joint, P_D pseudorange), a lower bound. The real OR-combination gains when the two scores carry partly independent noise, and our Monte Carlo exceeds that bound by 0.02–0.08.
  - The paper's empirical FRR (0.0006–0.0013) sits below nominal (see finding 3 for why we can't attribute it). Run at FRR 0.0006–0.001, our turn-5°/s rows give 0.45–0.51 / 0.86–0.89 against the paper's 0.47–0.48 / 0.86–0.88. Straight flight then comes out 0.03–0.06 *below* the paper. Under H0 our corr(T, T_c) is 0.82 / 0.69 / 0.79 / 0.58 for straight 0.05 / straight 0.005 / turn 0.05 / turn 0.005, with combined FRR 0.0020–0.0021 over 40,000 windows.
- **RAIM.** The paper doesn't define its RAIM statistic. Per-epoch RAIM (B2) is far weaker than the paper's on the grid at 15:00 (0.02 against 0.36). Accumulating it over the window (B2w) closes part of the gap (0.12). We don't tune it further.

**Swarm size (5 km, straight, Monte Carlo against the analytic bound).** GPS 8 satellites, 03:00 / 15:00, fixed 90 m width.

| Grid | 2×2 | 3×3 | 4×4 | 5×5 | 6×6 |
|---|---|---|---|---|---|
| MC | 0.03 / 0.36 | 0.09 / 0.42 | 0.18 / 0.66 | 0.32 / 0.87 | 0.57 / 0.97 |
| Analytic | 0.02 / 0.31 | 0.06 / 0.37 | 0.15 / 0.59 | 0.29 / 0.83 | 0.51 / 0.96 |

With 4 drones the rank of Q drops to 59 (< 8M = 64), consistent with the paper's five-drone threshold. GPS+Galileo goes from 0.78 / 0.86 with 2×2 to 1.00 with 5×5.

**Satellite geometry over a day (paper §7.5).** Every 30 min on 2026-10-01, 5 km, analytic P_D, with a Monte Carlo spot check every 3 h (|MC − analytic| ≤ 0.09).

| | Ours: median (min) | Paper: median (min) |
|---|---|---|
| GPS, straight | **0.52 (0.06)** | 0.52 (0.06) |
| GPS+Galileo, straight | **0.91 (0.26)** | 0.91 (0.26) |
| GPS+Galileo, turn 5°/s, ordinary Doppler | 1.00 (0.63) | 1.00 (0.56) |
| Turn 5°/s, precise Doppler, 5 km, either constellation | 1.00 (1.00) | every window |
| Turn 5°/s, precise Doppler, 10 km, GPS+Galileo | 1.00 (1.00) | every window |
| Turn 5°/s, precise Doppler, 10 km, GPS only | 1.00 (0.59) | not claimed |

We see 6–10 GPS satellites and 11–20 GPS+Galileo satellites above 15° over the day. The paper says up to 17 for GPS+Galileo.

### M5: interactive demo (`notebooks/02_demo_drag_the_spoofer.ipynb`, `src/swarm_parallax/demo.py`)

The dashboard has controls for transmitter distance, the attack reference point R (sliders, or a click on the map), manoeuvre, Doppler precision, constellation and epoch. Each change updates:
- λ (joint and pseudorange-only)
- analytic and Monte Carlo P_D
- a histogram of 300 Monte Carlo windows of T against the χ² null and its threshold
- the parallax pattern left in the residual
- an optional analytic P_D map over R offsets of ±1.5 km, in the style of GNSS-WASP's detection map

Its minimum sits at R on the swarm centre, the A1 case (tested). The notebook executes headless without errors, and a static section renders without a kernel. It was also checked live in JupyterLab: the dashboard renders, and a click on the map moves R (sliders follow, and λ and both P_D values update). An early version used `hoverinfo="skip"` on the clickable grid, which silently disables plotly clicks. That is fixed.

### Sweeps for the MVP (`results/m3_analytic_sweeps.json`, `results/figures/m3_sweeps.png`, `m4_mvp_pd.png`)

Evasion distance d* in km (analytic, combined test, 10 s, straight flight unless noted), 03:00 / 15:00.

| Sweep | GPS 8 satellites | GPS+Galileo |
|---|---|---|
| Drones 4 / 9 / 16 / 25 / 36 (90 m) | 2.7/4.5, 3.3/4.6, 3.9/5.2, 4.4/5.9, 5.0/6.7 | 5.5/5.8, 5.9/6.0, 6.7/6.7, 7.6/7.6, 8.6/8.6 |
| Width 45 / 90 / 150 / 300 m (16 drones) | 1.0/1.3, 3.9/5.2, 10.7/14.5, 42.7/57.9 | 1.7/1.7, 6.7/6.7, 18.6/18.7, 74.2/74.7 |
| Turn 0 / 2 / 5 / 10 °/s (precise Doppler) | 3.9/5.2, 11.4/16.1, 27.4/44.1, 60.4/85.1 | 6.7/6.7, 24.0/21.6, 61.4/58.1, 124/117 |
| Window 10 / 30 / 60 s | 3.9/5.2, 6.0/8.9, 8.0/12.5 | 6.7/6.7, 11.4/11.4, 16.0/16.0 |

These confirm the paper's design rules. d* scales as the swarm width squared (45 → 300 m multiplies it by 43–44, against (300/45)² = 44). Drone count and window length help only as their square root. Turning with precise Doppler is the strongest lever. Adding Galileo multiplies d* by 1.3–1.7 in straight flight.

### M6: the attacker strikes back, and the other threats

#### Adaptive placement (`experiments/m6_adaptive.py`, `src/swarm_parallax/adaptive.py`, `results/m6_adaptive.json`)

The attacker knows the detector. At d = 5 km it chooses every transmitter's direction (±0.2 rad from the GNSS-WASP direction), a constant extra velocity (±20 m/s) and the offset of R (±200 m per axis). The spoof stays exact at R, so the capture is unchanged.

These choices were not blind. The objective was written after reading the paper's table. The first search, a Gauss–Newton one, overshot and was replaced. The range-fixed box became our primary reading after the first run gained mainly by moving the transmitters farther away.
- **Objective:** λ/λ_req + λc/λ_req,c, both tests normalized by what each needs for P_D = 0.5. The paper says "minimize both noncentralities". Its own 4-drone turn row has a pseudorange ratio above 1, so it didn't minimize the two separately either.
- **Search:** bounded nonlinear least squares (trust-region reflective) with a finite-difference Jacobian. Steps are 1e-4 rad, 0.01 m/s and 0.1 m; changing them tenfold moves the Jacobian by 4e-5. It starts from the GNSS-WASP placement and from four random points in the box.
- **Linearity check:** the box minimum of the model linearized at GNSS-WASP. That is a convex bounded least-squares problem, so its solution is the global minimum of the linear model.

**"Fixed d" needs pinning down.** Read literally, d is measured from R. A 200 m reference offset then lets the search put the transmitters 5.2–5.35 km from the swarm. That alone "reduces" λ by 5–7% for 16 drones in straight flight (λ ratio 0.931 / 0.947), but it is just a larger d. Our primary runs therefore hold every transmitter at 5 km from the swarm centre (`range_from_centre=True`). The literal runs are kept in the JSON.

λ after optimization relative to GNSS-WASP, joint / pseudorange-only, 5 km, GPS 8 satellites:

| Swarm | Condition | Ours, 03:00 | Ours, 15:00 | Paper, 03:00 | Paper, 15:00 | d* factor (ours) |
|---|---|---|---|---|---|---|
| 16 drones | straight, σv 0.05 | 1.000 / 1.000 | 0.999 / 0.999 | 0.993 / 0.992 | 0.986 / 0.982 | 1.00 / 1.00 |
| 16 drones | turn 5°/s, σv 0.005 | 0.923 / 1.191 | 0.967 / 1.329 | 0.992 / 1.002 | 0.998 / 1.000 | 0.96 / 0.98 |
| 4 drones (90 m) | straight, σv 0.05 | 0.794 / 0.794 | 0.990 / 0.990 | 0.739 / 0.739 | 0.872 / 0.872 | 0.89 / 1.00 |
| 4 drones (90 m) | turn 5°/s, σv 0.005 | 0.894 / 1.397 | 0.951 / 1.625 | 0.581 / 0.835 | 0.793 / 1.013 | 0.95 / 0.98 |

**What the table shows**
- **Every start ends in the same place.** In all eight cells, the four random starts (each beginning at λ around 10⁵) converge to within 0.01 of the GNSS-WASP-start optimum. The table gives the best of the five.
- **16 drones: the minimum found is the global minimum of the linear model.** In each cell the linear model's box minimum agrees with the objective the full search reaches. The cells, from the GNSS-WASP starting objective to the linear prediction to the search's best, run 1.195 → 1.195 → 1.195, 2.197 → 2.196 → 2.195, 30.90 → 28.74 → 28.73 and 78.95 → 76.67 → 76.65. The true objective at the endpoint of the linear step is within 1% of the prediction. In straight flight this means no placement in the box does better than GNSS-WASP to first order, which is stronger than the paper's "difficult to improve in our local search".
- **16 drones turning with precise Doppler: we find more than the paper did.** The search lowers the joint λ by 3–8% by using the full ±20 m/s of extra velocity, and pays for it with 19–33% more pseudorange λ. It doesn't matter in practice: λ stays above 1100 and P_D at 1.00. d* shrinks by 2–4%, where the paper's ratios imply under 1%.
- **4 drones: we find less than the paper did, and the box reading explains part of it.** Range-fixed, our joint ratios are 0.79–0.99 where the paper reports 0.58–0.87. With the literal box, all five starts give the table below. In straight flight the gap halves, to 0.03–0.05. The turning rows stay far apart (0.83 / 0.89 against 0.58 / 0.79), and a richer H1 basis (finding 5) can only matter there, since straight flight with ordinary Doppler has identical joint and pseudorange ratios in both works. That explanation is untested. The objective is strongly nonlinear for 4 drones: the true value at the end of the linear step is 1.7–150× the prediction, although the best found ends close to the predicted value. Neither search is a bound.
  | 4 drones, literal box (d from R), five starts | Ours, 03:00 | Ours, 15:00 | Paper, 03:00 | Paper, 15:00 |
  |---|---|---|---|---|
  | straight, σv 0.05 | 0.772 / 0.772 | 0.920 / 0.920 | 0.739 / 0.739 | 0.872 / 0.872 |
  | turn 5°/s, σv 0.005 | 0.830 / 1.222 | 0.894 / 1.594 | 0.581 / 0.835 | 0.793 / 1.013 |

  For 16 drones the literal box (from the GNSS-WASP start) gives joint 0.931 / 0.947 straight and 0.863 / 0.920 turning, all of it from the extra range. The paper's 16-drone numbers fit the range-fixed reading. Its 4-drone straight numbers fit the literal one better. We can't tell which box it used.
- **The optimum sits on the box.** In most cells the extra velocity ends at ±20 m/s, and for 4 drones the direction offset and R offset end at their limits too. The gains are therefore set by the paper's bounds; a less constrained attacker would gain more.
- **Detection barely moves.** Monte Carlo checks of the optimized 4-drone placements, 2000 windows each, give P_D 0.036 → 0.022 and 0.360 → 0.348 in straight flight, and 1.000 → 1.000 when turning with precise Doppler. Our d* factors are 0.89–1.00, against the paper's quoted 0.76–0.96. Of those, 0.76 is √0.581. We can't derive the paper's "8%" or "0.96" from any cell of its table, so we haven't tried to match them.

#### Why delays alone can't cancel the parallax

Each GNSS-WASP transmitter broadcasts one signal, so any delay δ_j(t) or frequency offset f_j(t) the attacker adds to satellite j reaches every drone unchanged. In the misfit that is exactly the per-satellite, per-epoch delay and frequency nuisance the test projects out. `tests/test_core.py::test_projection_exact_under_huge_nuisances` adds per-satellite delays up to ±3 km and frequency offsets up to ±30 m/s, plus receiver clocks of ±300 km, and the residual changes by less than 10⁻⁶. The attacker's only lever on the test is therefore geometry: where the transmitters are and how they move. That is what the adaptive search above explores.

Cancelling the bowl would take a different delay for each drone, which means a separate beam per victim. Two drones 30 m apart at 5 km are 6 mrad apart, so separating them at L1 (λ = 19 cm) needs an aperture of about 1.22λ/6 mrad ≈ 40 m per transmitter. Each beam would also have to track its drone, and sidelobes would still leak. That is a different and much stronger threat model, and the paper puts it out of scope.

#### Slow takeover (`experiments/m6_takeover.py`, `results/m6_takeover.json`)

The offset grows at 1 m/s from zero, and a sliding 10 s window is tested every second at a per-window FRR of 1/3600. There are 1000 runs at 15:00 UTC, GPS 8 satellites. Each run is one continuous 69 s stream, so overlapping windows share their noise, lags and shape error. Takeover happens at 9.5 s, between epochs, and the delay runs from takeover to the last epoch of the first window that alarms.

| Condition | d | Detected in 59 s (joint) | Median / 90th pct delay, joint | Combined test | Paper |
|---|---|---|---|---|---|
| straight, σv 0.05 | 2 km | 1.000 | 3.5 / 4.5 s | 2.5 / 3.5 s | 1.00, 4.5 / 5.5 s |
| straight, σv 0.05 | 5 km | 1.000 | 9.5 / 21.5 s | 9.5 / 21.5 s | 0.99, 11.5 / 24.9 s |
| straight, σv 0.005 | 5 km | 1.000 | 9.5 / 21.5 s | 9.5 / 20.5 s | 0.96, 20.5 / 39.5 s |
| turn 5°/s, σv 0.05 | 5 km | 1.000 | 7.5 / 10.5 s | 8.5 / 10.5 s | 1.00, 8.5 / 10.5 s |
| turn 5°/s, σv 0.005 | 5 km | 1.000 | 0.5 / 0.5 s | 0.5 / 0.5 s | 1.00, 1.5 / 1.5 s |

Detection is complete in every condition.
- **Delays agree with the paper's to within its own resolution.** The cases with a short, sharp alarm run exactly 1 s earlier than the paper's: 3.5 against 4.5 s, and 0.5 against 1.5 s. That fits a one-epoch difference in counting. One example would be raising the alarm when the window is processed, an epoch after its last sample. We kept our stated convention rather than shifting it.
- **The straight, precise-Doppler row is finding 5 again.** The paper ran this table with its joint test alone, and that test lost evidence in straight flight with precise Doppler. Ours doesn't, so its delays equal the ordinary-Doppler row. The paper's own caption names this row as the one the combined test improves.

#### Other ways to spoof a whole swarm (`experiments/m6_family.py`, `results/m6_family.json`, `results/figures/m6_p2_spread.png`)

P2 is modelled from the mirror law. On the plane at the swarm's mean height, the ground array reproduces the field the satellites produce at x + D, and above the antennas the field is reflected about that plane. Since a reflection preserves distances, this equals one point source per satellite at the reflected, shifted satellite position (`P2Source`).

Lowest Monte Carlo P_D over manoeuvre (straight, 5 and 10 °/s) and σv (0.05, 0.005), 2000 windows per cell, 16 drones, 10 s:

| Class | Setting | Ours, 03:00 / 15:00 | Paper | Largest change of any inter-drone distance |
|---|---|---|---|---|
| P0 single transmitter | 5 km | 1.00 / 1.00 (λ ≥ 2.3×10⁶) | 1.00 / 1.00 (λ > 2×10⁶) | 127 m |
| P2 ground array | heights ±1 m | 1.00 / 1.00 | 1.00 / 1.00 | 1×10⁻⁸ m |
| P2 ground array | heights ±0.3 m | 0.10 / 0.02 | 0.08 / 0.02 | 1×10⁻⁸ m |
| P2 ground array | flat | 0.00 | 0.00 | 2×10⁻¹³ m |
| P3 exact shift | — | 0.00 | 0.00 | 2×10⁻¹³ m |

The mirror law checks out in the simulation:
- The drones' fixes come out shifted by D with their heights mirrored exactly (tested).
- No inter-drone distance changes, so the GNSS-WASP countermeasure and any other distance check are blind to P2.
- The swarm test sees P2 once the height spread passes about ±0.5 m. Worst-case P_D crosses 0.5 at ±0.44 m (03:00) and ±0.61 m (15:00) and reaches 1.00 by ±1 m. That sits inside the paper's "between ±0.3 and ±1 m".

#### Time-correlated noise (`experiments/m6_corr.py`, `results/m6_corr.json`, `results/figures/m6_corr.png`)

The true noise is first-order Gauss–Markov on every pseudorange and range-rate series, with correlation time τc. The whitened test (`Detector(tau_c=…)`) is the generalized-least-squares form of the same test: every series is filtered along time by W = chol(Σ)⁻¹, and the misfit, the nuisance design and the H1 Jacobian are all built in those coordinates. So the statistic is χ²₆₄ again when τc is right; a KS test passes (tested). Each FRR comes from 2000 legitimate windows per cell, over 4 conditions, 2 epochs and 10 s and 30 s windows.

| Check | Ours | Paper |
|---|---|---|
| White test under correlated noise, τc ≥ 2 s | FRR 0.96–1.00 | 0.88–1.00 |
| Whitened test, τc known | FRR 0.000–0.004 | 0.0005–0.0035 |
| Whitened test assuming 2τc, τc ≥ 10 s | FRR 0.22–0.54 | 0.27–0.61 |
| Whitened test assuming τc/2 | FRR 0.11–0.18 at τc = 2 s, ≤ 0.03 at τc ≥ 5 s | not given |
| P_D at 5 km, straight flight, τc ≥ 2 s, 10 s window | 0.005–0.063 | 0.00–0.12 |
| P_D at 5 km, straight flight, 30 s window, τc ≥ 5 s (τc = 2 s: 0.10–0.47) | 0.006–0.078 | 0.00–0.12 (τc = 2 s not run) |
| P_D, turn with precise Doppler, τc up to 30 s | 1.00 everywhere | 1.00 |
| P_D, turn with ordinary Doppler, 30 s window, τc = 30 s | 0.93 / 0.99 | 0.98–1.00 |

Correlated noise is the one condition that defeats the test in straight flight, as the paper warns. Noise that barely changes over the window looks like the constant per-drone, per-satellite offset the parallax produces. A turn restores detection because the parallax then changes within the window while the noise doesn't. With ordinary Doppler, P_D is lowest at τc of 5–10 s and recovers at 30 s. Noise that slow is nearly constant, so the H1 patterns that vary with time stand out against it.
