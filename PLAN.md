# swarm-parallax: build plan

An independent reproduction of Park & Yoo, *Detecting Formation-Preserving GNSS Spoofing of UAV Swarms through Transmitter Parallax in Pseudorange and Doppler* (arXiv 2611.26023v1, submitted 19 Nov 2026). Everything runs in simulation: Python and public orbit data, with no hardware and no RF transmission.

> **Historical document.** This is the plan the work started from, kept as a record. Its file layout, environment notes and figures copied from the paper are superseded by `README.md`, `docs/` and `REPRODUCTION.md`.

---

## 1. What the paper claims, and where the original pitch was wrong

Read in full from the paper's LaTeX source (fetched from arXiv, SHA-256 in `scripts/fetch_data.py`). All numbers below are verbatim from it.

**Attack (GNSS-WASP, "P1").** Eight transmitters, one per visible satellite (the 8 highest above a 15° mask). Each sits about d = 5 km from the swarm, on the line toward where that satellite would appear if the swarm were shifted by L (1000 m east). Delays are set so a receiver at the reference point R sees a self-consistent fix at R + L. The formation is preserved, so position-level checks miss it.

**The trace.** A source at distance d produces a curved wavefront. Expand the range to drone *i* at offset q_i from the swarm centre:

```
‖P − x_i‖ = 1/κ − e·q_i + κ·h_i + O(κ²q³),   κ = 1/d,   h_i = ½(‖q_i‖² − (e·q_i)²)
```

The κh_i "bowl" is 0.20 m at the edge and 0.40 m at the corners of a 90 m swarm with d = 5 km. For a real satellite (κ ≈ 5×10⁻⁸ m⁻¹) it's under 1 mm. A transmitter's delay is common to every drone, so the attacker **cannot flatten the bowl** with delays. In Doppler, the trace is zero in straight flight with transmitters flying along. During a turn at rate ω it is ~ωB²/d.

**Detector.** A linearized GLRT. Stack the pseudorange and range-rate residuals over a 10 s window (10 epochs at 1 Hz). Project out the nuisances: per-epoch satellite and attacker delay and frequency offset, per-epoch drone clock offset and drift, drone velocity, Doppler tracking lag, and UWB formation error through a ridge prior. Then compute `T = ‖Qᵀr‖²`, where Q is an orthonormal basis of the Jacobian with respect to 8 source parameters per satellite (64 in total). Under H0, T ~ χ²₆₄. A second pseudorange-only branch, T_c, is combined with it using a Bonferroni split.

**Headline numbers to reproduce (16 drones, 90 m, d = 5 km, 10 s window, 03:00 / 15:00 UTC):**

| Scenario | Paper P_D |
|---|---|
| Straight flight, σ_v = 0.05 m/s | 0.18 / 0.59 |
| Straight flight, σ_v = 0.005 m/s | 0.14 / 0.61 |
| 5°/s turn, σ_v = 0.05 m/s | 0.48 / 0.88 |
| 5°/s turn, σ_v = 0.005 m/s (precise Doppler) | 1.00 / 1.00 |
| GNSS-WASP's own countermeasure | ≤ 0.05 |

Further targets:
- λ ∝ d⁻²·⁰⁰.
- Widening the swarm from 90 m to 300 m multiplies λ by about 123.5.
- 2 km is always detected. The extracted text read "22 km", but that's the same doubled-digit rendering artifact that turned 5 km into "55 km".
- Table 3 evasion distances d*: for example 3.4 / 5.6 km for straight flight over 10 s, and 27.3 / 42.9 km for a precise-Doppler turn.

**Corrections to the original pitch:**
- **The false-alarm rate is stated.** The design rate is FRR = 2⁻⁹ per window. Empirically the paper reports 0–0.003 under white noise and 0.0006–0.0013 over 20,000 trials. Reproducing the FRR is an explicit milestone (M2).
- **Per-drone delay tuning isn't available to this attacker.** Each transmitter broadcasts one signal, so every drone sees the same delay, and the paper puts per-victim spoofing out of scope. The faithful "attacker strikes back" is the paper's **P1-adaptive** attacker, which optimizes transmitter direction, extra velocity and reference offset to shrink the trace. The paper reports at most 1.8% reduction with 16 drones and a d* factor of 0.76–0.96 with 4 drones. We'll reproduce that. A short note will explain why per-drone delays would need per-victim beams, which is a different and much stronger threat model.

---

## 2. Environment

- **Project venv at `.venv`** (created with `uv`, Python 3.14; all wheels installed cleanly, so the 3.12 pin was unnecessary). uv's cache and interpreter dirs live inside the project (`.uv-cache`, `.uv-python`) because the sandbox can't write to `~/.cache`.
- Packages: `numpy`, `scipy`, `skyfield`, `georinex`, `matplotlib`, `plotly`, `ipywidgets`, `jupyterlab`, `pytest`, `tqdm`.
- **Ephemeris (fetched).** IGS merged broadcast nav file `BRDC00IGS_R_20262740000_01D_MN.rnx.gz` (2026-10-01), from BKG's no-login IGS mirror, 1.3 MB, SHA-256 verified. georinex scrambled Galileo fields (duplicate I/NAV and F/NAV records), so `src/swarm_parallax/rinex.py` parses RINEX 3 directly. Healthy records only, Galileo I/NAV only.
- **Paper (fetched).** arXiv PDF and LaTeX source. The tarball listing was checked for links, absolute paths and `..` before extraction. Kept in `data/`, which is gitignored, so it is not redistributed.
- Git repo initialised in this folder. No remote until you want one.

---

## 3. Repo layout

```
swarm-parallax/
  environment.yml
  pyproject.toml
  README.md
  PLAN.md                 ← this file
  REPRODUCTION.md         ← paper-vs-ours table, filled in as milestones land
  data/                   ← ephemeris (gitignored, fetched by script)
  scripts/fetch_ephemeris.py
  src/swarm_parallax/
    orbits.py             sat ECEF position/velocity/accel from RINEX nav (skyfield fallback)
    frames.py             ECEF↔ENU at 37°N 127°E
    swarm.py              4×4 grid, 30 m spacing, ±3 m height levels, 80 m alt, 10 m/s;
                          straight / formation-turn (5°/s, 10°/s) trajectories
    spoofer.py            P0 single tx, P1-A0 (fixed R), P1-A1 (R follows swarm), P2 ground array,
                          P1-adaptive; computes tx positions, velocities, delays, freq offsets
    measurements.py       Eq (1)/(2): pseudorange + range-rate with clocks, lag τ_i~U(0,10ms),
                          white noise (σ_ρ 0.3/1 m, σ_v 0.05/0.005 m/s), UWB shape error σ_X 0.1 m
    detector.py           nuisance design matrix, residual r, Jacobian → Q (precomputed),
                          T, T_c, χ² thresholds at FRR/2 each
    baselines.py          GNSS-WASP pairwise-distance checks (B1, B1w, B1c CUSUM), per-drone RAIM (B2)
    analytic.py           noncentrality λ = ‖Qᵀ μ‖², P_D from noncentral χ², evasion distance d*
    adaptive.py           local search over attacker parameters to minimise λ
  experiments/            one script per figure/table, writes to results/
  notebooks/
    01_magnitude_check.ipynb
    02_demo_drag_the_spoofer.ipynb
  tests/
```

**Numerical precision.** float64 resolves about 4 nm at 2×10⁷ m, so plain ranges are fine. The real precision issue was the H1 Jacobian. The source velocities in it are analytic, and the κ-rate is timed from the window start so a forward step never puts the source behind the swarm. Halving every step changes λ by less than 0.1% (tested).

**Detector formulation.** We use the linear model `r = A·θ_nuis + J·φ_src + n`. Project r and J onto the orthogonal complement of A, take Q as an orthonormal basis of the projected J, and set T = ‖Qᵀr‖². Q depends only on ephemeris and the planned trajectory, not on the spoofer, so it's computed once per scenario.

---

## 4. Milestones, cheapest check first

Each milestone has a pass gate. We don't move on until it passes.

### M1: Geometry and magnitude check (days 1–3)
- Load the orbits, build the swarm, place one P1 transmitter at 5 km, and compute κh_i across the formation.
- **Gate:** 0.20 m at the edge, 0.40 m at the corners, 2.25 cm at q = 15 m. A real satellite gives under 1 mm. With legitimate signals and the exact P3 attack, the pseudorange residual is about 0 and the Doppler residual is below 4×10⁻⁶ m/s.
- Output: `01_magnitude_check.ipynb` with a heatmap of the bowl over the swarm.

### M2: Null hypothesis (days 4–8)
- Full measurement simulator plus detector. Run 20,000 legitimate windows.
- **Gate:** the T histogram matches χ² with rank(Q) = 64 degrees of freedom (QQ plot, KS test), and the empirical FRR is about 2⁻⁹ ≈ 0.002, within the paper's 0.0006–0.003.
- A blown-up FRR means a nuisance is missing (clock drift, tracking lag, the shape prior). This is where most bugs will appear.

### M3: Analytic noncentrality (days 9–11)
- λ(d) = ‖Qᵀ μ(d)‖², where μ is the noise-free spoofed residual.
- **Gates:**
  - log-log slope of λ against d = −2.00 ± 0.05
  - widening 90 → 300 m multiplies λ by about 123.5
  - linearized and nonlinear λ agree within 2%
  - the noise-free fit puts the transmitter at 4.99–5.01 km
- Reproduce the Fig. 5 curves of P_D against distance, and Table 3's d*, using Eq. (7) (agreement within about 10%).

### M4: Monte Carlo reproduction (days 12–17)
- Match the setup exactly: site 37°N 127°E, 2026-10-01, 03:00 and 15:00 UTC, 15° mask, top 8 satellites.
- Cover Table 4 (straight and turn, ordinary and precise Doppler, 5 and 10 km), plus baselines B1/B1w/B1c and B2 calibrated to empirical quantiles.
- **MVP sweeps:** P_D against spoofer distance (2–100 km), swarm size (4, 9, 16, 25 drones, and widths of 90 / 300 m), manoeuvre (straight, 5°/s, 10°/s), and window length (10 / 30 / 60 s).
- **Gate:** within Monte Carlo error of Table 4 where the paper's numbers were read verbatim. Where we disagree, the disagreement goes into REPRODUCTION.md with a diagnosis, not a silent fix.

### M5: Interactive demo (days 18–21)
- `02_demo_drag_the_spoofer.ipynb`: a plotly FigureWidget map of the swarm and transmitters, with ipywidgets controls for transmitter distance and bearing, swarm manoeuvre, Doppler precision and window length. A live readout shows T against the χ² threshold, plus the λ and P_D gauges.
- Because Q is precomputed, each update recomputes only μ, r and T, so it stays responsive.
- Plan for **sliders first**. A true click-and-drag spoofer marker is a stretch goal, since plotly drag events in Jupyter are fiddly.

### M6: Attacker strikes back, and stretch work (days 22–28) — done 2026-11-25, see REPRODUCTION.md M6
- P1-adaptive local search (direction, extra velocity, reference offset), first for 16 drones and then for 4. Compare with the paper's provisional 1.8% and 0.76–0.96×.
- Write the short argument for why delay-only countermeasures can't cancel parallax.
- Stretch goals:
  - GPS + Galileo over a full day (provisional: P_D median 0.52 rises to 0.91)
  - correlated Gauss–Markov noise with whitening (Sec. 5.4)
  - P2 ground array and the mirror law
  - slow takeover

### M7: Write-up
- README with the key figures.
- REPRODUCTION.md: our numbers next to the paper's, with any discrepancies and what caused them.
- Optionally, a short reproduction note suitable for arXiv, and a heads-up to the authors.

---

## 5. Risks

| Risk | Mitigation |
|---|---|
| Null distribution isn't χ²₆₄ | Gate M2. Check rank(Q) and the nuisance list term by term against Sec. 5 |
| Table 4 column layout is ambiguous in the extracted text | Verify against the PDF/TeX before claiming a match or mismatch |
| Sec. 7.2+ numbers came from a summary | Labelled provisional, and verified before they go in REPRODUCTION.md |
| Ephemeris mirror unavailable | CelesTrak/skyfield fallback; results are insensitive to metre-level orbit error |
| Results depend on white-noise assumption (the paper says so itself) | Report it. The M6 correlated-noise stretch goal shows how straight-flight P_D collapses |
| Python 3.14 wheel gaps | Pinned 3.12 conda env |

---

## 6. Decisions (2026-11-25)

1. **Scope:** M1–M5 first, built thoroughly. M6 (adaptive attacker and stretch work) and M7 (write-up) come next. Update: M6 done, including every stretch goal (takeover, P2 and the mirror law, correlated noise; the day sweep landed in M4). M7 is the README and REPRODUCTION.md as they stand.
2. **Constellation:** GPS and Galileo from the start. Every experiment runs two configurations: the paper's baseline (GPS only, 8 highest satellites) for one-to-one comparison, and GPS+Galileo (all satellites above 15°, one clock per system per drone). The full-day sweep moved into M4.
3. **Downloads:** approved. Sources and sizes were checked before fetching, and SHA-256 hashes are recorded.
