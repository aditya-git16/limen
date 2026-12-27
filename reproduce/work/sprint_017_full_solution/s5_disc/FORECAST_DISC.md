# FORECAST_DISC: a round disc in three dimensions (Sprint 017, written before any disc run)
**Setting:** disc radius a = 5 mm (2.8 lambda_D), ring from 5 to 6.5 mm (1 mm joint inside), held 40 V below the disc, pair floats together. Mirror at 6.5 mm and at 50 mm. 2.5 eV, yield 2, nu_i x4, 20 eV, 3.5e14 m^-3. All numbers equal to strip r40 (half width 5 mm); only the shape differs. Same start file.
**Runs (4 cores each, 5 us, ppc 64 at r = 2.5 mm):** d40 (`vset=-40 seed=31`), d40m (`vset=-40 refl=2 seed=32`: ions cannot cross r = 5 mm at x < 12.5 mm).
## Derivation (`slide.py`)
1. Held ions slide off sideways in psi = -dV x_eff (E0(r) - E0(0)); E0 = field of the neighbour at the plate, from the field solver for this box. Over a disc E0 at the centre is about twice that of a strip (79 against 38 per m and volt here; endless plane: 1/a against 2/(pi a)).
2. x_eff is set by one strip run (r40, loss 0.232 per held ion and nu_i): 0.0515 a. Kept for the disc. The motion is solved in two directions, births spread over the area.
3. **Loss of the disc 0.58 (0.50 to 0.67 for the spread of the strip's 0.20 to 0.265): 2.5 times the strip.**
4. K = nu_i^2 L^2/c_s^2 = 36 (nu_i L_h/c_s = 6). Balance: emitted 2 x 25, collected 25 + 17.25 exp(-2) (ring) = 27.3: working yield 1.83, V0 about 1.75 V = 0.088 Te. f = 0.58 x 36 / 0.088 = 240: far above 3.736, a dip stays. With the exit closed f = 0: the dip goes.
## Marks (d40 and d40m: mean over 4 to 5 us)
| | forecast | rival "loss as in the strip, shape does not matter" | rival "loss grows with rim per area, factor 2" |
|---|---|---|---|
| D1 d40 mean V | < -8 V, dip | same | same |
| **D2 d40 loss past the rim, per held ion and nu_i, mean 2 to 5 us** | **0.50 to 0.67** | 0.20 to 0.265 | 0.46 |
| D3 d40m mean V | > -3 V and at least 8 V above d40 | about V of d40 | same |
**Pass: D1, D2 and D3.** Law of the side loss refuted: D2 outside 0.40 to 0.80. Cause refuted: D3 below -8 V and flat (slope under 0.5 V/us). Else: not decided.
**Checks before the lock:** `test.py`: orbits, charge, plasma frequency, disc field on the axis all passed. Two field marks missed by a little: order 1.90 (asked 2.0 +- 0.1), error 2.4e-4 (asked 2e-4). Cause (`test_axis.py`): on the axis the error goes as h^2 ln h, known for ring grids with linear weights; beyond r = 1/8 the order is 2.00. Accepted: 0.02% of the potential.
**Void** if the emitted density (r > 3 cells) passes the printed limit, or a particle crosses more than a cell per step (the code stops).
**Weak points.** One seed each. Few particles near the axis (noise). x_eff is read from a strip and assumed to depend on a only. The mirror at 6.5 mm means a field of discs, not one disc in free space.
**Added before the lock:** smoke test of 600 steps from the real start file: ions kept, charge residual 1e-10, 78 ions past r = a with the exit open, 0 with it closed, V -13.2 V in both (still the start). No longer disc run exists.
