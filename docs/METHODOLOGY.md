# Methodology

A summary of the model and the test. The paper is the primary source. [REPRODUCTION.md](../REPRODUCTION.md) §1 lists every choice it leaves open.

## The attack

GNSS-WASP uses one transmitter per satellite. Each sits at distance d from a reference point R, on the line towards where its satellite would appear from the spoofed position. Delays make a receiver at R compute R + L. Every drone's fix moves by nearly the same amount, so inter-drone distances look right. In the A1 variant R follows the swarm centre and the transmitters fly along; that is the default here. In A0 R is fixed.

| Class | Meaning |
|---|---|
| P0 | One transmitter for all satellites |
| P1 | GNSS-WASP, one transmitter per satellite (A0, A1, adaptive) |
| P2 | Ideal ground array, which reflects heights about its plane (the mirror law) |
| P3 | Exact common shift, with no geometric trace; undetectable by construction |

## The trace

For a source at distance d, with κ = 1/d, unit direction e, and a drone at offset q from the centre:

```
range = 1/κ − e·q + κ·h + O(κ²q³),    h = ½(|q|² − (e·q)²)
```

The κh term is a bowl across the swarm: 0.20 m at the edge and 0.40 m at the corners of a 90 m swarm with d = 5 km. For a real satellite it is under 0.1 mm. A transmitter's delay is common to all drones, so delays can't remove it.

## Measurements

Each drone measures a pseudorange and a range rate per satellite per epoch. The baseline is 16 drones in a 4×4 grid, 30 m apart, with ±3 m height levels, 80 m up and flying at 10 m/s over 37°N 127°E on 2026-10-01. A window is 10 epochs at 1 Hz.

| Quantity | Value |
|---|---|
| Pseudorange noise | 0.3 m |
| Range-rate noise | 0.05 m/s (ordinary) or 0.005 m/s (precise) |
| Formation (UWB) error | 0.1 m per axis |
| Tracking lag | uniform, 0–10 ms |

## The test

1. Subtract the prediction made from broadcast orbits and the drones' own fixes.
2. Project out the nuisances: per-epoch satellite delay and frequency, receiver clock and drift, drone velocity, tracking lag, and formation error through a ridge prior.
3. Build an orthonormal basis Q of the projected derivatives with respect to 8 source parameters per satellite.
4. Compute the joint statistic T = |Qᵀr|² and a pseudorange-only version T_c.
5. Alarm if either exceeds its χ² threshold. Each uses half of the false-rejection rate (FRR) 2⁻⁹ per window.

With no attack, T is χ² with rank(Q) degrees of freedom: 64 for 8 satellites. Under attack it is noncentral χ² with noncentrality λ, which scales as d⁻².

Reported analytic P_D is the larger of the two single-test values, a lower bound on the combined test. Monte Carlo P_D counts alarms on simulated windows.

## Extensions

- **Whitened test:** `Detector(tau_c=…)` filters every series along time for first-order Gauss–Markov noise of known correlation time.
- **Moving reference:** `Detector(moving_ref=True)` references the source family to the planned swarm path. It is recommended for turning windows longer than about 20 s.
- **Adaptive attacker:** bounded least squares over direction, extra velocity and reference offset.

## Verification

Tests cover geometry, orbits, exactness of the nuisance projection, the null distribution, the mirror law, takeover sources and the demo. Deterministic gates (the d⁻² law, width scaling, linear against nonlinear λ) run before any Monte Carlo comparison.
