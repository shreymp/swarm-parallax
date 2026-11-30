# Interpreting results and limitations

## What the evidence supports

Everything is simulation with real broadcast orbits. Nothing has been tested with a receiver, a recorded signal or a flying drone. Agreement with the paper shows that two implementations of the same model agree. It doesn't show that the model matches the field.

## How to read the numbers

- **P_D** is the probability that one window alarms. It is not the probability that a given alarm is an attack, which depends on how common attacks are.
- **Analytic combined P_D** is a lower bound. In the full-day spot checks, Monte Carlo and analytic values differed by at most 0.09.
- **Pairs such as 0.19 / 0.67** are 03:00 and 15:00 UTC. Satellite geometry matters a great deal. Over a full day, GPS-only straight-flight P_D at 5 km has a median of 0.52 and a minimum of 0.06.
- **d\*** is the distance at which P_D falls to 0.5. It is not a guarantee on either side.
- **"1.00"** means every simulated window, or a probability that rounds to 1.

## Known limits

- **Correlated noise.** Straight-flight detection at 5 km collapses even with the whitened test. If the assumed correlation time is wrong, false alarms rise: FRR is 0.22–0.54 when assuming 2τc at τc ≥ 10 s.
- **White-noise results are optimistic** wherever real errors are correlated, as multipath is. The baseline, day-sweep, takeover and adaptive results all use white noise.
- **Adaptive search** is a local search from five starts. It is not a bound on every attacker. Its gains often sit on the paper's parameter limits.
- **Out of scope:** a separate beam for each drone, exact common shifts (P3), flat swarms facing an ideal ground array, and attacks on the swarm's own ranging links.
- **Not modelled:** light time and Sagnac (shared by generator and defender, so they cancel), atmosphere, multipath geometry, antenna patterns, signal acquisition and tracking loops.
- **One site and one date**, with a regular grid swarm.

## Open disagreements with the paper

- 4 drones turning: our adaptive search finds much less reduction, and we don't know why.
- Takeover delays run 1 s shorter in the sharp cases, probably a counting convention.
- Monte Carlo P_D runs 0–0.16 higher in the mid-range. The paper's below-nominal FRR may explain part of it.

Details are in [REPRODUCTION.md](../REPRODUCTION.md) §2 and §3.
