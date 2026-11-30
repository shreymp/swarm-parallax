# Performance

Wall-clock times recorded in the run logs, or measured once, on an Apple-silicon Mac with Python 3.14. They are single runs, not benchmarks.

| Task | Time |
|---|---|
| Test suite (57 tests) | about 18 s |
| Detector setup, 16 drones, 8 satellites, first call | about 0.25 s |
| One demo update (analytic plus 300 Monte Carlo windows) | about 0.14 s |
| `m4_montecarlo.py table4` | 97 s |
| `m4_montecarlo.py day` | 234 s |
| `m6_family.py` | 67 s |
| `m6_takeover.py` | 95 s |
| `m6_corr.py` | 309 s |
| `m6_adaptive.py` | 1201 s |

Times for the other scripts were not recorded.

## Browser demo

Measured once in Chromium on the same Mac: about 0.34 s per update with 8 GPS satellites and 1.5 s with 17 GPS and Galileo satellites, plus 1.3 s and 4.7 s for 300 simulated windows.

## Why it is fast enough

- The basis Q depends on orbits and the planned path, not on the spoofer, so it is built once per scenario. Moving the spoofer needs only a new residual.
- Nuisances are removed by QR projection, applied to many windows at once.
- The analytic P_D needs no sampling. Monte Carlo is the check.
