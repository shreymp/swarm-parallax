# Setup

## Requirements

- Python 3.12 or newer. The recorded results were produced with Python 3.14 on an Apple-silicon Mac.
- Internet access once, for the 1.3 MB ephemeris file.
- No GPU, radio hardware or compiler.

Use an editable install (`-e`). The code looks for `data/` in the checkout, and a non-editable install won't find it.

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

## Data and tests

```bash
.venv/bin/python scripts/fetch_data.py --ephemeris-only
.venv/bin/python -m pytest -q
```

Without `--ephemeris-only`, the script also fetches the paper's PDF and LaTeX source from arXiv, which are useful only for checking numbers. See [data sources](DATA_SOURCES.md).

The 21 tests take about 7 seconds on that Mac.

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
