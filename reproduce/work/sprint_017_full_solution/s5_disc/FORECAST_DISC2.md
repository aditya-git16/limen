# FORECAST_DISC2: a fresh round disc, predicted by the solver alone (locked before the run)
**What is new.** FORECAST_DISC failed because its loss used one length read from a strip. The solver of `s6_solver/` uses none: it solves electrons, ions and field over the disc. On the known disc d40 it gave V -29.7 V and loss 1.07 (particles -31.5, 1.16).
**Setting:** disc radius 4 mm, ring to 5.5 mm held 55 V below it (d40: 5 mm, 40 V). All else as d40: 2.5 eV, yield 2, nu_i x4, 20 eV, 3.5e14 m^-3. No particle run at this radius or this voltage exists.
**Solver (three solutions, all its marks met):** V -44.47, -44.36 (second ion draw), -44.78 V (half the mesh); loss past the rim 2.09, 2.08, 2.17 per held ion and nu_i; no dip in the middle of the disc (0.00 to 0.02 V), a ring of held ions outside.
**Run:** `run_disc_a.py d55 4 a=4 vset=-55 seed=33`, 4 cores, 4 us, read over 2 to 4 us.
| mark | forecast | rival A: loss as in d40 | rival B: rim per area and square root of the voltage from d40 |
|---|---|---|---|
| G1 mean V | -48.5 to -40.5 V | - | - |
| G2 loss past the rim | 1.78 to 2.40 | 1.16 | 1.70 |
| G3 dip in front of the inner 1 mm (mean of the lowest potential, x < 5 mm) | shallower than 0.15 V | - | - |
**Pass: G1, G2, G3. Refuted: loss outside 1.46 to 2.72, or V more than 8 V off -44.5.** Else not decided.
**Void:** emitted density past the printed limit, or a particle crossing more than a cell per step.
**Weak points.** One seed. A field of discs (mirror at 5.5 mm). The far profile of the solver is the plane one, about 2 V too low in d40; that error is inside G1. The solver treats electrons column by column (no sideways force on them).
