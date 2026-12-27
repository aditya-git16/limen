# FORECAST_WALLS: a fresh plane, cylinder and sphere from one solver (locked before the runs)
**The rule under test.** One steady kinetic solver (`branch.py`, d = 0, 1, 2 is the only change of shape), started from its own generic dip, no run read, no number fitted, gives: (1) V and the edge D of the dip wherever a dip rests; (2) C_end, below which no dip rests. It does NOT give the exact place where a dip is lost (seen in FORECAST_END3).
**Fresh walls** (settings not used in any run): K 12.25 in all.
| wall | R/L | T_em/T_e | solver V0 | solver C_end | solver at a few C: V/D over L |
|---|---|---|---|---|---|
| I plane | - | 0.15 | 0.1991 | 2.32 | 4.92: -0.064/0.65; 3.64: -0.010/0.74; 2.69: +0.036/0.84 |
| J cylinder | 0.233 | 0.15 | 0.1550 | 4.24 | 13.1: -0.125/0.56; 8.35: -0.043/0.67; 5.31: +0.015/0.82 |
| K sphere | 0.233 | 0.25 | 0.2416 | 9.55 | 25.4: -0.200/0.64; 16.2: -0.046/0.76; 12.0: +0.028/0.84 |
**Runs:** cpic14d unchanged, four times the particles, uniform start at the highest C (9, 24, 40), then 7% steps until about 20% below C_end. One seed each.
**Reading:** as in FORECAST_END2 (edge below 0.90 L in more than half of the profiles of the second half of a stage = dip). Solver values between its points: straight lines in C (`br_*.csv`).
**Marks per wall:**
- N1: in at least 80% of the stages with a dip (first stage left out), V within 0.04 T_e AND D/L within 0.06.
- N2: no dip in a stage below 0.85 C_end.
- N3: the dip lasts at least down to 1.8 C_end (so that N1 is not met by a handful of stages).
**PASS: N1, N2, N3 in all three walls. REFUTED: N2 fails anywhere, or N1 fails in two walls.** Else not decided.
**Rival: plane law for all shapes** (D/L = sqrt(2/C), end at C 2): in J at C 8.35 it gives D/L 0.49, in K at C 16.2 0.35: outside the marks. In the plane it is not a rival but the same answer.
**Void:** a numerical limit passed, or no dip in the third stage.
**Doubts, written before:** the solver's states at the highest C are not fully converged (error 1e-3 to 2e-3); the sphere S at 45 to 34 was off by 0.03 in V, close to the mark.
