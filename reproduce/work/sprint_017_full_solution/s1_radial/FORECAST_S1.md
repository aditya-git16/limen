# FORECAST_S1: does the sphere's dip live where earlier runs lost it? (Sprint 017, written before any of these runs)
**Solver:** `rks.py` + `gum.py`, steady radial kinetic equations, no fitted number, no waves. Box, code and physics of the runs: `cpic14d.c` unchanged (hash equal to sprint 016 track 14), sphere, R 5, L 30, Tem/Te 0.2, J 1, nu_i 4 c_s/L (K 16).
**Runs:** all start from the settled dip state M2_C27 (sprint 016), then the loss is lowered. t 24000, scored from t 12000 with the dip-phase reading of `cond.py` (dip: wall level passed at D/L < 0.9). Command: `go.py NAME 2 nul seed M2_C27 24000`.
| run | nul | C (run V0 .1785) | seed | solver: state | V/Te | D/L |
|---|---|---|---|---|---|---|
| S1 | 0.000645704 | 18.6 | 71 | dip | -0.060 | 0.70 |
| S2 | 0.000451299 | 13.0 | 72 | dip | -0.003 | 0.79 |
| S3 | 0.000260365 | 7.5 | 73 | no dip, inverse | +0.196 | - |

**Marks.** State: S1 and S2 share of time with dip >= 0.5, S3 <= 0.1. Voltage in the forecast state: within 0.04 of the solver. Width: S1 and S2 within 0.08 of the solver. That is 3 + 3 + 2 = 8. **Pass: all three states right and at least 6 of 8.** A run that breaks a numerical guard is void and counts as not right.
**Rivals.** (A) "Threshold between 18.6 and 27 whatever the start" (reading of sprint 016): no dip in S1 and S2. (B) The old friction law (edge 4.67, V = 0 at 7.45): dip in all three, D/L about 0.46 at S1.
**Known when written.** M2_C18.6 and M2_C13 had the SAME settings as S1 and S2, started from the weak state Q2_hi, and lost the dip. So if S1 and S2 keep it, two states exist on a sphere and the start decides; if they lose it, the solver misses something. Solver minus run in the five known dip states: V +0.003 to +0.010, D/L +0.01 to +0.02; without dip V +0.012 to +0.018. The solver has not been changed after seeing S1 to S3 settings.
**Main doubt.** Near the end of the branch (S2) noise can throw the dip out.
