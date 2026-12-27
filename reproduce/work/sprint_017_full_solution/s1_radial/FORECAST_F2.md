# FORECAST_F2: the solver's states on four curved walls, quiet runs, small steps (Sprint 017, locked before the runs)
**Why a second time.** FORECAST_F was REFUTED (9 of 16 states). Causes found afterwards: particle noise ends states near the ends of a branch (X_A and X_B hold with four times the particles), and cutting the loss by half in one step throws the dip out (S2, X_D). Both belong to the run, not to the equations. This test has four times the particles and steps of at most 25%. The solver is unchanged (hashes of 00:41).
**What is fresh:** walls G and H were never run. A at C 5.7 and D at 13.2 were asked before, but no resting dip has been seen there. D at 17.8 was seen resting for t 6000: least fresh.
| | shape | R/L | Tem/Te | K | end of dip (solver) |
|---|---|---|---|---|---|
| A | cylinder | 1/3 | 0.2 | 9 | 4.5 |
| D | sphere | 1/10 | 0.2 | 16 | 9.5 |
| G | sphere | 1/6 | 0.15 | 6.25 | 8.7 |
| H | cylinder | 1/10 | 0.25 | 12.25 | 7.0 |
**Forecast,** each point held for t 16000, scored after t 4000 (cpic14d unchanged, V0 = 0.2071, 0.2063, 0.1447, 0.2516):
| point | C | state | V | D/L |
|---|---|---|---|---|
| AL | 5.7 | dip | +0.025 | 0.82 |
| DU | 17.8 | dip | -0.037 | 0.75 |
| DL | 13.2 | dip | +0.008 | 0.81 |
| GU | 14.0 | dip | -0.027 | 0.75 |
| GL | 11.0 | dip | +0.010 | 0.83 |
| HU | 12.04 | dip | -0.044 | 0.74 |
| HL | 10.35 | dip | +0.007 | 0.80 |
| GW | 14.0, started without a dip | no dip | +0.146 | - |
| HW | 12.04, started without a dip | no dip | +0.252 | - |
GU and HU: branch solved to 1e-3 only; GU, GL read between two neighbouring solutions.
**Marks.** State: forecast state for at least 90% of the scored time (9). V within 0.03 (9). D/L within 0.06 (7). Total 25.
**Pass: 8 of 9 states and 21 of 25. Refuted: fewer than 6 states.** Else not decided. A numerical guard broken = wrong.
**Rivals.** Plane law for all shapes: V = 0 at C 3.74, so V clearly below 0 (under -0.1) at all seven dip points. One state per setting: GW ends like GU, HW like HU.
**Doubt.** AL, GL, HL lie close to the box rule (0.90). If the noise at this particle number is still enough, they go first.
**Not claimed:** how long a state lives at a real plasma's noise.
