# Python interface

The package has no command-line tool. Run the experiment scripts, or use the modules directly.

## Minimal example

```python
from datetime import datetime
import numpy as np
from swarm_parallax.scenario import Scenario, Geometry
from swarm_parallax.detector import Detector
from swarm_parallax.experiment import analytic
from swarm_parallax.montecarlo import Simulator
from swarm_parallax.sources import P1Source

geom = Geometry(Scenario(t0_utc=datetime(2026, 10, 1, 15)))
det = Detector(geom)
attack = P1Source(geom, d=5000.0)

print(analytic(det, geom, attack)["pd_comb"])          # about 0.593
runs = Simulator(geom, det, attack, baselines=False).run(2000, np.random.default_rng(0))
print(runs.alarm.mean())                               # about 0.64
```

## Inputs

`Scenario` fields, SI units unless the name says otherwise:

| Field | Default | Meaning |
|---|---|---|
| `t0_utc` | 2026-10-01 03:00 | Window start |
| `systems`, `max_sats`, `mask_deg` | `("G",)`, 8, 15 | Constellations (`"G"`, `"E"`), satellite cap, elevation mask |
| `lat`, `lon` | 37, 127 | Site |
| `K`, `dt` | 10, 1.0 | Epochs and spacing |
| `n_rows`, `n_cols`, `spacing`, `height_levels` | 4, 4, 30, (−3, 0, 3) | Formation |
| `altitude`, `speed`, `heading_deg`, `turn_rate_deg` | 80, 10, 0, 0 | Flight (a positive turn is left) |
| `sigma_rho`, `sigma_v`, `sigma_X`, `lag_max` | 0.3, 0.05, 0.1, 0.01 | Noise, formation error, lag |

The bundled orbit file covers 2026-10-01. For another day, fetch its file and pass it in:

```python
from swarm_parallax.scenario import load_ephemeris
eph = load_ephemeris("data/ephemeris/BRDC00IGS_R_20262750000_01D_MN.rnx.gz")
geom = Geometry(Scenario(t0_utc=datetime(2026, 10, 2, 15)), eph)
```

GPS time is taken as UTC + 18 s, which holds for dates from 2017 until the next leap second.

## Sources

`SatelliteSource`, `P0Source`, `P1Source`, `TakeoverSource`, `P2Source`, `P3Source`, in `swarm_parallax.sources`.

## Outputs

| Call | Returns |
|---|---|
| `analytic(det, geom, src)` | `lam`, `lam_c`, `pd_joint`, `pd_code`, `pd_comb` |
| `Simulator(...).run(n, rng)` | `T`, `Tc`, `alarm`, and `base` with baseline statistics |
| `Detector.scores(R)`, `.alarm(R)` | Statistics and the decision for residuals |
| `adaptive.Attacker(...).optimise()` | Best parameters, objective, `lam`, `lam_c` |
| `demo.ui()` | The notebook dashboard |

Version 0.1.0 makes no compatibility promise.
