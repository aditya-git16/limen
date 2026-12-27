# FORECAST_PLANE: ten fresh plane points from the solver that carries waves (locked before the runs)
**Why.** FORECAST_WALLS: the steady solver fails on the plane (wall I), where the measured wave push is 0.04 to 0.11 Te, and works on cylinder (0.01 to 0.02) and sphere (0.000 to 0.005) (`waves.py`). So in a plane the waves belong into the forecast. The noise-free solver `solver/vp.py` (sprint 016, unchanged, vp.c 2d93736b) solves the same kinetic equations in time, without particles, and makes its waves itself. It has no fitted number.
**Box:** plane of `packet.md` (verify/017), 50 mm, 20 eV, 3.5e14 m^-3, hydrogen, electron collisions 8 v_T/L_full, loss of held ions q nu_i, nu_i = nu x 3 c_s/L_full. Start: uniform plasma. 12 us, read over 6 to 12 us. None of the ten settings was run before (63 earlier ones checked).
| point | T_em eV | yield | q | nu | C (V0 ~ T_em ln yield) | **solver V** | dip | formula eq. (2) (rival) |
|---|---|---|---|---|---|---|---|---|
| A1 | 1.5 | 2.0 | 0.5 | 1 | 21.6 | **-4.87** | yes | -1.97 |
| A2 | 2 | 1.6 | 0.35 | 1 | 16.8 | **-2.78** | yes | -1.43 |
| A3 | 2 | 2.2 | 0.25 | 1 | 7.1 | **-1.70** | yes | -0.87 |
| A4 | 3 | 1.6 | 0.6 | 1 | 19.1 | **-4.55** | yes | -2.42 |
| A5 | 3 | 2.2 | 0.7 | 1 | 13.3 | **-5.26** | yes | -2.91 |
| A6 | 4 | 2.0 | 0.5 | 1 | 8.1 | **-3.01** | yes | -1.89 |
| A7 | 1.5 | 1.4 | 0.15 | 1 | 13.4 | **-1.55** | yes | -0.62 |
| A8 | 3 | 1.8 | 0.12 | 2 | 12.2 | **-2.51** | yes | -1.99 |
| A9 | 4 | 2.0 | 0.08 | 1 | 1.3 | **+3.40** | no | +2.77 |
| A10 | 3 | 2.2 | 0.15 | 1 | 2.9 | **+2.61** | no | +0.46 |
Finer steps (dt 0.05 ns, velocity cells 1.5 times finer): A1 -4.79, A3 -1.82, A4 -4.54. A10 repeated at dt 0.065 because the first run (+2.50) passed the step limit.
**Runs:** `pic/r1.py` (own particle code, unchanged), start=fill, 12 us, 1920 ions per n0 mm, cells 62.5 um and 5 ps (A6, A9: 83.3 um, 6.67 ps), seeds 1701 to 1710, one each.
**Marks.** M1 state (sign of V): right in at least 9 of 10. M2 V within the larger of 0.4 V and 15%: at least 8 of 10.
**PASS: both. REFUTED: state right in fewer than 7, or V in 5 or fewer.** Else not decided.
**Rival:** eq. (2) has all signs right too, but if the solver is right it hits 0 of 10 in V. So M2 is the real test.
**Void:** a run past a numerical limit (dx 0.5 cold Debye length, wpe dt 0.2, one cell per step) or shorter than 12 us. A void run counts as neither; with more than two voids: not decided.
**Doubts, written before:** A10 lies between 2 and 3.74, where the start decides; particle noise can end an inverse state (A9, A10). At 1.5 eV earlier particle runs lay deeper than theory.
