# Setup

## Requirements

- Python 3.12 or newer. The recorded results were produced with Python 3.14 on an Apple-silicon Mac.
- No GPU, radio hardware or compiler.

The orbit file for 2026-10-01 ships with the package, so nothing else needs downloading.

## Install with uv

```bash
git clone https://github.com/shreymp/swarm-parallax.git
cd swarm-parallax
uv venv --python 3.14 .venv
uv pip install --python .venv/bin/python -e ".[demo,dev]"
```

## Install with pip

```bash
git clone https://github.com/shreymp/swarm-parallax.git
cd swarm-parallax
python3 -m venv .venv
.venv/bin/python -m pip install -e ".[demo,dev]"
```

| Extra | Adds |
|---|---|
| `demo` | JupyterLab, ipywidgets and plotly for the notebooks |
| `dev` | pytest |
| `video` | `imageio-ffmpeg`, which bundles ffmpeg, for `scripts/make_video.py` |

## Tests

```bash
.venv/bin/python -m pytest -q                  # everything, about 18 s
.venv/bin/python -m pytest -q -m "not paper"   # maths, on synthetic skies
.venv/bin/python -m pytest -q -m paper         # the paper's numbers, on the bundled orbit file
```

The maths group runs on made-up constellations (`tests/synthetic_sky.py`), so it doesn't depend on any particular day. The paper group is tied to the bundled file.

## Other dates

```bash
.venv/bin/python scripts/fetch_data.py --date 2026-10-02
```

This saves that day's file under `data/`. [API.md](API.md) shows how to use it. `--paper` fetches the paper's PDF and LaTeX source, which are useful only for checking numbers.

## Reproducing the results

Run from the repository root. Scripts overwrite files in `results/`. [results/README.md](../results/README.md) says which script makes which file, and [PERFORMANCE.md](PERFORMANCE.md) has run times.

```bash
.venv/bin/python experiments/m2_null.py
.venv/bin/python experiments/m3_analytic.py scaling ablation pd
.venv/bin/python experiments/m3_analytic.py dstar
.venv/bin/python experiments/m3_analytic.py sweeps
.venv/bin/python experiments/m3_nonlinear.py
.venv/bin/python experiments/m3_dstar_movingref.py
.venv/bin/python experiments/m4_montecarlo.py
.venv/bin/python experiments/m6_family.py
.venv/bin/python experiments/m6_takeover.py
.venv/bin/python experiments/m6_corr.py
.venv/bin/python experiments/m6_adaptive.py
.venv/bin/python experiments/m6_adaptive.py --literal4
.venv/bin/python experiments/figures.py
```

`m3_analytic.py` and `m4_montecarlo.py` take part names to run less, for example `experiments/m4_montecarlo.py table4`. Use the `m3_analytic.py` parts shown: `figures.py` reads the file names they produce.

Monte Carlo streams are seeded, but exact values can differ slightly across NumPy, SciPy and BLAS versions.
