<h1 align="center">swarm-parallax</h1>
<p align="center">Catching a GNSS spoofer by its parallax</p>
<p align="center">
  <img src="docs/assets/banner.svg" alt="Curved wavefronts from a nearby transmitter crossing a drone swarm" width="100%">
</p>

<p align="center">
  <a href="https://github.com/shreymp/swarm-parallax/actions/workflows/tests.yml"><img src="https://github.com/shreymp/swarm-parallax/actions/workflows/tests.yml/badge.svg" alt="Test status"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-MIT-2a78d6?style=flat-square" alt="MIT license"></a>
  <img src="https://img.shields.io/badge/python-3.12%2B-2a78d6?style=flat-square" alt="Python 3.12 or newer">
  <a href="https://arxiv.org/abs/2611.26023"><img src="https://img.shields.io/badge/arXiv-2611.26023-b31b1b?style=flat-square" alt="Original paper on arXiv"></a>
  <a href="docs/README.md"><img src="https://img.shields.io/badge/docs-read-2a78d6?style=flat-square" alt="Documentation"></a>
</p>

**swarm-parallax** is an independent reproduction of **Park & Yoo, "Detecting Formation-Preserving GNSS Spoofing of UAV Swarms through Transmitter Parallax in Pseudorange and Doppler"** ([arXiv 2611.26023](https://arxiv.org/abs/2611.26023), Nov 2026). It includes a simulator, the detector, the paper's baselines and attackers, and an interactive notebook.

Everything here is simulation: Python and real broadcast orbits for GPS and Galileo, with no hardware and no transmission.

<p align="center"><b><a href="https://shreymp.github.io/swarm-parallax/">▶ Drag the spoofer in your browser</a></b> (nothing to install)</p>

<p align="center">
  <a href="#what-swarm-parallax-does">What it does</a> &middot;
  <a href="#quickstart">Install</a> &middot;
  <a href="#how-it-works">How it works</a> &middot;
  <a href="#frequently-asked-questions">FAQ</a> &middot;
  <a href="#validation-and-results">Results</a> &middot;
  <a href="#the-attacker-strikes-back">Attackers</a> &middot;
  <a href="#documentation-and-references">Documentation</a>
</p>

## What swarm-parallax does

Drones find their position from satellite signals such as GPS. An attacker can broadcast fake signals that make a drone believe it is somewhere else. This is called **spoofing**.

One defence for a group of drones is to compare positions: if the distances between drones suddenly look wrong, something is off. A published attack called **GNSS-WASP** gets around that. It uses one transmitter for each satellite and shifts every drone's position by nearly the same amount, so the formation still looks right.

The attack leaves a clue. Real satellites are about 20,000 km away, so their signals reach the swarm as almost flat waves. A transmitter a few kilometres away sends visibly curved ones, so drones in different places see slightly different arrival times. That effect is **parallax**, and the attacker can't remove it by adjusting delays, because each transmitter's delay is the same for every drone.

**swarm-parallax simulates the attack and the defence, and measures how often the swarm notices.** For a chosen swarm, flight path, set of satellites and attacker, it:

1. works out what each drone would measure, with simulated noise, clock errors and formation errors;
2. runs the detector from the paper on those measurements, which decides between "normal" and "alarm";
3. reports how likely an attack is to be caught, and how far away the attacker must be to have an even chance of escaping;
4. compares the result with the paper, with simpler defences, and with attackers who know how the detector works.

**The short answer**, for 16 drones spread over 90 m, 8 GPS satellites, 10-second windows and noise that doesn't drift: a transmitter 2 km away is caught every time at the two times of day tested. At 5 km in straight flight, the chance of catching it in one window was 15% at one time and 59% at the other, because the satellites overhead differ. A swarm that turned at 5° per second and measured Doppler precisely caught every simulated window at 5 km. Noise that drifts slowly is the main weakness: straight flight then misses most attacks at 5 km. None of this has been tested on real drones.

<h3 align="center">Example: a spoofer moves from 100 km to 1 km</h3>

![The spoofer approaches, the misfit across the swarm grows, and the test statistic passes its threshold](docs/assets/demo.gif)

<sub>Straight flight, 16 drones, 8 GPS satellites, 15:00 UTC, white noise. At 5 km the swarm catches 0.59 of 10-second windows (analytic). The same swarm at 03:00 UTC catches 0.15. [Full 52-second video](results/video/swarm_parallax_demo.mp4).</sub>

## Capabilities

| Capability | What swarm-parallax provides |
| --- | --- |
| **Real satellite geometry** | Parses a broadcast ephemeris file for GPS and Galileo and propagates orbits. |
| **Attack simulation** | GNSS-WASP (P1: fixed, following and adaptive), single transmitter (P0), slow takeover, ideal ground array (P2) and exact shift (P3). |
| **Swarm detector** | Likelihood-ratio test on pseudorange and Doppler that treats clocks, attacker delays, velocity, lag and formation error as unknown. |
| **Baselines** | The GNSS-WASP distance checks (B1, B1w, B1c) and per-drone RAIM (B2, B2w), on the same simulated data. |
| **Analytic and Monte Carlo** | Closed-form detection probability and evasion distance, checked against simulated windows. |
| **Correlated noise** | Gauss–Markov noise and a whitened version of the test. |
| **Interactive demo** | A [browser page](https://shreymp.github.io/swarm-parallax/) and a notebook where you move the spoofer and watch the test respond. |
| **Reproducibility** | Seeded scripts, saved JSON, a bundled orbit file, tests on real and synthetic skies, and a log of every disagreement with the paper. |

## Quickstart

You need Python 3.12 or newer. The commands are for Linux and macOS. The package isn't on PyPI.

```bash
git clone https://github.com/shreymp/swarm-parallax.git
cd swarm-parallax
python3 -m venv .venv
.venv/bin/python -m pip install -e ".[demo,dev]"
.venv/bin/python -m pytest -q
```

No download is needed: the 1.3 MB orbit file is in the repo. See [Setup](docs/SETUP.md) for uv and for every experiment.

### Option A: try it in your browser

Open the **[browser demo](https://shreymp.github.io/swarm-parallax/)** and drag a transmitter. It runs the real Python detector on your machine through [Pyodide](https://pyodide.org). The first visit downloads roughly 30 MB. GPS + Galileo is slower than GPS alone.

### Option B: use the interactive notebook

```bash
.venv/bin/jupyter lab notebooks/02_demo_drag_the_spoofer.ipynb
```

Run all cells, then change the distance, manoeuvre, Doppler precision, constellation or epoch, or click the map to move the attack's reference point.

### Option C: use it from Python

```python
from datetime import datetime
from swarm_parallax.scenario import Scenario, Geometry
from swarm_parallax.detector import Detector
from swarm_parallax.experiment import analytic
from swarm_parallax.sources import P1Source

geom = Geometry(Scenario(t0_utc=datetime(2026, 10, 1, 15)))
print(analytic(Detector(geom), geom, P1Source(geom, d=5000.0))["pd_comb"])   # about 0.593
```

See the [Python interface](docs/API.md).

### Option D: rerun an experiment

```bash
.venv/bin/python experiments/m6_family.py
```

This takes about a minute and overwrites its files in `results/`. The [results index](results/README.md) lists what each script makes. The slowest recorded run, `m6_adaptive.py`, took 20 minutes.

To redraw the video, install the `video` extra and run `.venv/bin/python scripts/make_video.py`.

## How it works

GNSS-WASP spoofs a drone swarm with one transmitter per satellite, a few kilometres away. It moves the whole swarm without breaking its formation, so formation checks miss it.

1. **The trace.** The transmitters are close, so their wavefronts are curved across the swarm. At 5 km, a 90 m swarm sees a 20–40 cm "bowl" in arrival times. Delays are common to every drone, so they can't flatten it.
2. **Remove what's unknown.** Project out every clock, attacker delay, velocity, tracking lag and formation error.
3. **Test what's left.** Compare the remaining misfit with the patterns a nearby source could leave. A joint test and a pseudorange-only test share a false-alarm rate of 2⁻⁹ per window.
4. **Turn to see more.** Changing geometry adds Doppler evidence, so turning with precise Doppler is the strongest lever.

Details are in [Methodology](docs/METHODOLOGY.md).

## Frequently asked questions

### Is this the paper's own code?

No. It is an independent implementation written from the paper, and it is not affiliated with the authors.

### Can it spoof a real drone?

No. It simulates measurements only. There is no signal generation, transmitter or receiver code.

### Has it been tested on real drones?

No. The orbits are real, and everything else is simulated. See [Limitations](docs/LIMITATIONS.md).

### How close must a spoofer be to get caught?

It depends on satellites, swarm size and flight. For 16 drones over 90 m with 8 GPS satellites and 10-second windows, detection probability falls to 0.5 at 3.9 / 5.2 km in straight flight and 27.4 / 44.1 km in a 5°/s turn with precise Doppler (03:00 / 15:00 UTC). These assume white noise.

### What defeats it?

Correlated noise in straight flight, exact common shifts, a flat swarm facing an ideal ground array, and a separate beam for each drone, which is outside the threat model.

### Can it run offline?

Yes, once installed.

### Can I use another date, site or swarm?

Yes. Site and swarm are set in `Scenario`. For another date, run `scripts/fetch_data.py --date YYYY-MM-DD` and pass the file to `Geometry`; see the [Python interface](docs/API.md).

### Is it free and open source?

Yes, under the [MIT license](LICENSE). The paper and orbit data keep their own terms.

## Validation and results

Milestones M1–M6 of the [plan](PLAN.md) are done. [REPRODUCTION.md](REPRODUCTION.md) has the full comparison, the modelling choices, and which of them were made after seeing results. Pairs are 03:00 / 15:00 UTC unless the row says otherwise.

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

Agreement here means two implementations of one model agree. It is not evidence from the field.

## The attacker strikes back

- **Delays can't hide the parallax.** Each transmitter sends one signal, so any delay or frequency offset the attacker adds reaches every drone alike. That is exactly the per-satellite nuisance the test projects out. Cancelling the bowl would need a separate beam per drone, roughly 40 m of antenna aperture per transmitter at 5 km. That is a different threat model, and the paper puts it out of scope.
- **Moving the transmitters barely helps.** The search optimizes 43 parameters (direction, extra velocity, reference offset) against both tests. Against 16 drones it gains nothing in straight flight. Against 4 drones of the same width it shortens d* by at most 11%.
- **Going slowly doesn't help.** With a 1 m/s takeover, the swarm alarms within a median 0.5–9.5 s, with the swarm moved only 0.5–9.5 m, because the parallax depends on the transmitter distance, not the offset.
- **Ground arrays are seen once heights differ.** P2 keeps every inter-drone distance exactly, so distance checks never see it. The mirror law makes the swarm test see it once heights differ by about ±0.5 m.
- **Correlated noise is the real limit.** With noise correlated over seconds, straight-flight detection at 5 km collapses even with the whitened test, as the paper says. P_D is at most 0.063 for 10 s windows at τc ≥ 2 s, and at most 0.078 for 30 s windows at τc ≥ 5 s. Turning with precise Doppler still detects every window.

## Performance

Simulating one scenario change in the demo took about 0.14 s, and the 57 tests about 18 s, on an Apple-silicon Mac. These are single timings. See [Performance](docs/PERFORMANCE.md).

## Key figures

| Detection against distance | A day of satellite geometry |
|---|---|
| ![P_D against transmitter distance, GPS](results/figures/m3_pd_vs_d_gps8.png) | ![P_D over a day](results/figures/m4_day.png) |
| **Swarm test against baselines** | **Correlated noise** |
| ![Swarm test against GNSS-WASP checks and RAIM](results/figures/m4_table4.png) | ![Whitened test against correlation time](results/figures/m6_corr.png) |

More: [GPS+Galileo distance](results/figures/m3_pd_vs_d_gps_gal.png), [swarm size and manoeuvre](results/figures/m4_mvp_pd.png), [scaling](results/figures/m3_scaling.png), [sweeps](results/figures/m3_sweeps.png), [null distribution](results/figures/m2_null_qq.png) and [ground array](results/figures/m6_p2_spread.png).

## Repository layout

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
scripts/              fetch_data, make_video
docs/                 guides, banner, demo GIF
notebooks/            01_magnitude_check, 02_demo_drag_the_spoofer
tests/                maths on synthetic skies, the paper's numbers on the bundled orbits (pytest)
web/                  the browser demo (Pyodide)
```

## Documentation and references

- [Documentation index](docs/README.md), [software citation](CITATION.cff) and [changelog](CHANGELOG.md).
- [Setup](docs/SETUP.md): install, data, tests and every experiment.
- [Methodology](docs/METHODOLOGY.md): attack, trace, measurements and test.
- [Limitations](docs/LIMITATIONS.md): how to read the numbers, and what's unresolved.
- [Data sources](docs/DATA_SOURCES.md): provenance, hashes and rights.
- [Python interface](docs/API.md): example, inputs and outputs.
- [Performance](docs/PERFORMANCE.md): recorded run times.
- [Reproduction log](REPRODUCTION.md) and [results index](results/README.md).
- M. Park and J. S. Yoo, [arXiv 2611.26023](https://arxiv.org/abs/2611.26023), 2026.
- C. Tibaldo, H. Sathaye, G. Camurati and S. Čapkun, "GNSS-WASP: GNSS Wide Area SPoofing," USENIX Security 2025, pp. 7039–7058.

## License

[MIT](LICENSE). It covers this repository's code, text and generated results. The paper and the IGS orbit products keep their own rights; see [Data sources](docs/DATA_SOURCES.md).

## Contributing and development

Corrections, independent checks and extensions are welcome. See [CONTRIBUTING](.github/CONTRIBUTING.md) and the [issue tracker](https://github.com/shreymp/swarm-parallax/issues).

<details>
<summary>Citation</summary>

Cite this repository with the Git commit you used ([CITATION.cff](CITATION.cff)), and cite the original paper:

```bibtex
@software{patel2026swarmparallax,
  author = {Patel, Shrey},
  title  = {swarm-parallax: an independent reproduction of transmitter-parallax detection of drone-swarm GNSS spoofing},
  year   = {2026},
  url    = {https://github.com/shreymp/swarm-parallax}
}

@article{park2026parallax,
  author  = {Park, Minseok and Yoo, Joon Soo},
  title   = {Detecting Formation-Preserving {GNSS} Spoofing of {UAV} Swarms through Transmitter Parallax in Pseudorange and {Doppler}},
  journal = {arXiv preprint arXiv:2611.26023},
  year    = {2026}
}
```

</details>

## Credits

Created by **Shrey Patel** ([@shreymp](https://github.com/shreymp)) with AI-assisted development. Thanks to Minseok Park and Joon Soo Yoo for the paper, and to the IGS and BKG for the orbit data.
