# Data sources and provenance

`scripts/fetch_data.py` downloads each file and deletes it if its SHA-256 doesn't match. Downloads go into `data/`, which is git-ignored. Nothing downloaded is executed, and the LaTeX archive is checked for unsafe paths before extraction.

| File | Source | Needed for | In this repo? |
|---|---|---|---|
| `BRDC00IGS_R_20262740000_01D_MN.rnx.gz`, 1.3 MB | IGS merged broadcast navigation file for 2026-10-01, from [BKG's IGS mirror](https://igs.bkg.bund.de/) | All simulations and tests | No |
| `2611.26023v1.pdf` | [arXiv](https://arxiv.org/abs/2611.26023) | Reading only | No |
| `arXiv-2611.26023v1.tar.gz` | arXiv LaTeX source | Checking paper numbers | No |

Hashes are in the script.

## Processing

- `rinex.py` parses RINEX 3 directly. georinex mixed up Galileo fields when a satellite had several records per epoch.
- Healthy records only. Galileo uses I/NAV records.
- One record per satellite per window: the latest reference time at or before the window start.

## Rights

The MIT license covers this repository's code, text and generated results. It doesn't cover the paper or the IGS products, which keep their own terms. The paper isn't redistributed here; numbers are quoted from it for comparison.

IGS products: credit the International GNSS Service, and BKG for the mirror.
