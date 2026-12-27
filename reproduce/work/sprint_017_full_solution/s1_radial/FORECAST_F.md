# FORECAST_F: four fresh curved walls, each led around a full loop (Sprint 017, locked before any run at these settings)
**Solver:** `gum.py`/`rks.py` (hashes locked 00:41), generic start (`branch.py`, `fcF2.py`, `fcF.py`), no run read, nothing fitted. **Runs:** cpic14d.c unchanged. All at L 30, J 1, Ti 0.01, m_i 1836.
**Fresh:** no saved run has R 10 or R 3, K 9, or Tem 0.1 in this box.
| | shape | R/L | Tem/Te | K |
|---|---|---|---|---|
| A | cylinder | 1/3 | 0.2 | 9 |
| B | sphere | 1/3 | 0.2 | 9 |
| C | cylinder | 1/6 | **0.1** | 16 |
| D | sphere | **1/10** | 0.2 | 16 |
**Loop,** each stage from the end of the one before (loss as C = nul nui L^2/(cs^2 V0), V0 the solver's 0.2071, 0.1926, 0.1018, 0.2063): start with much loss, down to **U** (t 14000), down to **L** (t 14000), below the end of the dip **E** (t 8000), then **W: back up to the loss of U** (t 14000). Scored in the second half of each stage.
| | end of dip (solver) | U: C, V, D/L | L: C, V, D/L | E: C, V | W: V |
|---|---|---|---|---|---|
| A | 4.5 | 8.0, -0.044, 0.72 | 5.7, +0.025, 0.82 | 3.6, +0.208 no dip | +0.208 no dip |
| B | 7.2 | 12.0, -0.040, 0.73 | 8.9, +0.019, 0.83 | 5.7, +0.193 no dip | +0.193 no dip |
| C | 3.9 | 10.2, -0.052, 0.58 | 5.6, +0.001, 0.76 | 3.1, +0.103 no dip | +0.103 no dip |
| D | 9.5 | 17.8, -0.037, 0.75 | 13.2, +0.008, 0.81 | 7.5, +0.207 no dip | +0.207 no dip |
So U and W have the same loss and must end in different states: two states, chosen by the history.
**Marks.** State (dip share >= 0.5 for U, L; <= 0.1 for E, W): 16. Voltage within 0.04 (C: 0.025): 16. Width within 0.08 for U and L: 8. Total 40.
**Pass: at least 14 of 16 states, U and W right in at least three of the four walls, and at least 32 of 40.** Refuted: fewer than 11 states. Else: not decided. A stage that breaks a numerical guard is void and counts as wrong.
**Rivals.** (1) Plane law for all shapes (dip from 2, V = 0 at 3.736): dip in every E of B, C, D is allowed, V in all U and L clearly below 0 (about -0.1 to -0.3). (2) No history: W ends like U.
**Main doubts.** Waves at K 9 (runs without a dip lay 0.012 to 0.018 below the solver). L of A and B lie close to the box rule D/L 0.90; noise can throw them out. In W the weak state may fall back into the dip by noise; the solver has no lifetime.
