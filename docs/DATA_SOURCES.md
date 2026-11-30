# Data sources and provenance

| File | Source | Needed for | In this repo? |
|---|---|---|---|
| `BRDC00IGS_R_20262740000_01D_MN.rnx.gz`, 1.3 MB | IGS merged broadcast navigation file for 2026-10-01, from [BKG's IGS mirror](https://igs.bkg.bund.de/) | All recorded results | Yes, unmodified, in `src/swarm_parallax/data/` |
| Another day's BRDC file | The same mirror, through `scripts/fetch_data.py --date` | Other dates | No |
| `2611.26023v1.pdf` and LaTeX source | [arXiv](https://arxiv.org/abs/2611.26023), through `--paper` | Checking paper numbers | No |

A test checks the bundled file's SHA-256, and the paper's hashes are pinned in the script. Another day's file can't be pinned in advance: the script checks that it holds GPS records for that day and prints its hash. Nothing downloaded is executed, and the LaTeX archive is checked for unsafe paths before extraction.

## Processing

- `rinex.py` parses RINEX 3 directly. georinex mixed up Galileo fields when a satellite had several records per epoch.
- Healthy records only. Galileo uses I/NAV records.
- One record per satellite per window: the latest reference time at or before the window start.

## Rights

The MIT license covers this repository's code, text and generated results. It doesn't cover the paper or the IGS file. The paper isn't redistributed here; numbers are quoted from it for comparison.

The [IGS terms](https://igs.org/wp-content/uploads/2020/09/IGS-Data-and-Product-Disclaimer-and-Terms-of-Use-200805.pdf) (August 2020) make IGS data and products openly available for use without restriction and ask for attribution. They name no specific license. Credit the International GNSS Service and its contributing organizations, and BKG for the mirror:

> Johnston, G., Riddell, A., Hausler, G. (2017). The International GNSS Service. In Teunissen, P. J. G. and Montenbruck, O. (Eds.), *Springer Handbook of Global Navigation Satellite Systems*, pp. 967–982. Springer. doi:10.1007/978-3-319-42928-1
