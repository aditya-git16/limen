# The rule, version 2 (2026-12-27, after FORECAST_WALLS, PLANE and SWITCH; before FORECAST_ZONE)
Version 1 (`RULE.md`) stays as locked. **Changed:** (a) plane: V from the solver that carries waves, the steady one failed there; (b) strip: a zone instead of one switching voltage; (c) how far above C_end a dip can already be lost: up to 1.9 times, not 1.6. Nothing was tuned; no number was added.

**In one sentence:** a dip in front of an emitting wall can last only if held ions are taken out faster than the gas puts them back; the boundaries set how fast they are taken out; both rates follow from the kinetic equations for the shape at hand, with no number fitted to a run.

## Input
Shape, gap L, wall radius or width, neighbour's voltage, T_e, T_em, emitted flux or yield, density, T_i, ion mass, ion collision rate nu_i; loss of held ions in the volume, if any.
V: wall minus plasma, plasma = mean of the outer half of the gap. V0: V without ion loss, same solver.

## Steps
1. **Loss rate nu_loss per held ion.** Volume loss: given. Strip, disc: from ions moved in the solved field. A neighbour that is not lower takes none.
2. **C = nu_loss nu_i L^2 / (c_s^2 V0/T_e).**
3. **Can a dip last?** Only above a floor: plane C = 2 (closed form; V < 0 only above about 3.7), cylinder and sphere: C_end of the steady solver.
4. **V and size of the dip.**
   | shape | solver | waves in it |
   |---|---|---|
   | plane | time-dependent, no particles (`s7_plane/solver`) | yes, needed: they move V by 0.04 to 0.11 Te |
   | cylinder, sphere (R = 3 to 10 Debye lengths) | steady (`s1_radial/branch.py`) | no, not needed: 0.00 to 0.02 Te |
   | disc | steady, two-dimensional (`s6_solver`) | no |
   | strip | as disc; none found for the 10 mm strip at nu_i x4: it swings | - |
5. **State.** C below the floor: no lasting dip; wall above the plasma (inverse), or classical when emission is weak. Above the floor: dip states exist; V < 0 is space-charge-limited, V > 0 mixed. A wall started without a dip can stay inverse: **two states**, the history decides.

## Not claimed
- The exact place where a dip is lost: seen between 1.05 and 1.9 times C_end. Between C_end and about 2 C_end a dip can be lost.
- Lifetimes. Which of two states a given history ends in, except for a uniform start in the plane, which the time-dependent solver follows itself.
- Plane with V0 under about 0.03 Te (the one miss in ten; T_em 1.5 eV, yield 1.4), T_em/T_e at 0.05.
- Strip: where the dip begins to last. Known: gone at 0.5 V, comes and goes at 3 V, stays at 40 V below.

## Every claim with its blind test
| claim | forecast locked before the run | result |
|---|---|---|
| plane: state and V | ten new settings | **PASS**: states 10 of 10, V 9 of 10. Closed formula: V 1 of 10 |
| sphere: V, size, floor | K, 22 steps of loss | **all marks met**: 18 of 18 steps, rms 0.011 Te; dip lost at 1.05 to 1.13 C_end |
| cylinder: V, size, floor | J, 26 steps | 14 of 15 steps, rms 0.010 Te, floor holds; dip lost at 1.77 to 1.91 C_end: **third mark missed** |
| floor: no dip rests below 0.85 C_end | 3 walls (END), 3 new walls (WALLS) | holds in all six |
| disc: V and side loss | new radius and voltage | **PASS**: -44.8 V, 2.13 against -44.5 V, 2.09 |
| strip and disc: the ions' sideways exit is the cause | exit closed, all else equal | strip -14.5 to -0.3 V: **shown**; disc -31.5 to -1.0 V: marks for the cause met |
| strip: dip gone at 0.5 V, kept at 3 V below | a05, a3 | first met, **second missed**: NOT DECIDED |
FORECAST_WALLS as a whole was NOT DECIDED (plane failed with the steady solver, cylinder missed one mark). One seed for most runs. All PROVISIONAL until another code repeats them.

## Numbers that are conventions, not results
A dip counts only up to 0.90 L in the radial box; C_end depends on it. 2 and 3.736 depend on where lost ions return, 3.736 also on where the plasma is read.
