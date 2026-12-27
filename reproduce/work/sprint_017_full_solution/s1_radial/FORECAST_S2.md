# FORECAST_S2: is the sphere's dip at C 13 thrown out by the sudden step, or is there none? (Sprint 017, written before the runs)
**Known.** S2: loss cut from C 27 to 13 in one step, dip lost by t 1000 to 2000 (3 to 6 ion collision times). S1 at C 18.6 rests with its dip (V -0.072, D/L 0.68). The solver has a dip at C 13 (V -0.003, D/L 0.79) and ends at C 7.7 in the run's units (8.3 in its own), where the dip reaches the box's 3 lambda_D rule.
**Reason for the test.** After a cut the held ions grow faster than the widening dip and the plasma behind can follow. The dip then overshoots its new resting width. From 0.62 to 0.79 a swing past 0.90 ends it. With small steps the overshoot is small.
**Runs** (unchanged code and box as FORECAST_S1, `go.py`), each from the end of the one before:
G1 nul 0.00055 (C 15.8) seed 81 from S1, t 6000; G2 nul 0.0005 (C 14.4) seed 82 from G1, t 6000; **G3 nul 0.000451299 (C 13.0) seed 83 from G2, t 24000, scored t > 12000.**
| | solver (step was the cause) | rival: "the state ends between C 18.6 and 13" |
|---|---|---|
| G3 share of time with dip | >= 0.5 | < 0.1 |
| G3 V in the dip phase | -0.003 +- 0.04 | no dip, +0.18 |
| G3 D/L | 0.79 +- 0.08 | - |
**Pass: share and at least one of the two others. Refuted: share < 0.1, whichever of the three runs loses the dip.** Else not decided. If refuted, the solver's edge for the sphere is too low, and the end is quoted from runs as lying between 18.6 and the last C with a dip.
