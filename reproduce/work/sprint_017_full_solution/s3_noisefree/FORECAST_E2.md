# FORECAST_E2: the same question, this time from checked inverse starts (Sprint 017, written before its four runs)
**Why again.** FORECAST_E1 came out REFUTED by its own rule: E1 stayed, E2 and E3 "fell". But E2 and E3 never were inverse: their starts were prepared from a uniform fill, not from an inverse profile, and stood at -2.66 and -3.08 V in a dip when the loss began. That is my preparation error; the verdict stays on file. E1 shows little too: a 1% ripple moved V by 0.02 V and never opened a dip, so the loss never acted.
**Starts, checked before this was written** (prepared from the inverse profile init_5_1.2, nu_i x30, 4 us): H115 +0.714 V, H110 +0.332 V, B0 (track 11) +1.078 V, all with the gate closed.
**Kick.** 10% ion density ripple per cell of 0.125 mm. A normal particle run (960 per mm, 120 per cell) carries 9% at every moment. Averaged over a Debye length (14 cells) that is 2.7%, about 0.5 V. Here it is given once.
Solver, mesh, limits and the meaning of "falls" and "stays" as in FORECAST_E1. nu_i x1, q 3, 8 us, ripple seed 2. V0 = the voltage of the start.
| run | yield | V0 | ripple | forecast | rival "falls below V0 = 1.2 V" |
|---|---|---|---|---|---|
| F1 | 1.2 | 1.078 | 0.1 | stays | falls |
| F2 | 1.15 | 0.714 | 0.1 | stays | falls |
| F3 | 1.1 | 0.332 | 0.1 | no forecast: V0 is below the kick | falls |
| F4 | 1.1 | 0.332 | 0.01 | stays | falls |
**Pass: F1, F2 and F4 stay. Refuted: F1 or F2 falls.** Else not decided. F3 only shows where a kick of this size starts to matter.
**A pass means** that the equations hold the state at 5 eV well below 1.2 V, so the falls in particle runs come from the lasting noise. It does not give a life with noise.
