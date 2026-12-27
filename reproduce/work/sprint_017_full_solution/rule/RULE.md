# The rule (frozen 2026-12-27, before the verdicts of FORECAST_SWITCH and FORECAST_WALLS)
**In one sentence:** a dip in front of an emitting wall can last only if held ions are taken out faster than the gas puts them back; the boundaries around the wall set how fast they are taken out; both rates follow from one set of steady kinetic equations, solved for the shape at hand, with no number fitted to a run.

## Input
Shape (plane, cylinder, sphere, strip, round disc), gap L, wall radius or width, voltage of the neighbour, T_e, T_em, emitted flux or yield, density, ion temperature, ion mass, ion collision rate nu_i. If held ions are also lost in the volume: that rate.
Units: V is wall minus plasma over T_e, plasma = mean of the outer half of the gap. K = (nu_i L/c_s)^2. V0 = V of the same solver without any ion loss.

## Steps
1. **How fast are held ions taken out?** Rate nu_loss per held ion.
   - Loss in the volume: given.
   - Strip, disc: ions are moved in the solved field; those that slide past the edge toward the lower neighbour are the loss. A neighbour that is not lower gives none.
2. **Control number C = nu_loss nu_i L^2 / (c_s^2 V0)** (loss against refilling).
3. **Can a dip last?** Not below C_end, the C at which the solver's dip reaches the outer edge of the gap.
   - Plane, closed formula of the simplest model: C_end = 2, V = 0 at 3.736 (no fit).
   - Plane with full kinetics, cylinder, sphere: C_end from the solver (`s1_radial/branch.py`, d = 0, 1, 2 is the only change).
   - Strip, disc: the plane's 2 to 3.736 gives the neighbour voltage at which the dip goes; ions moved in the field give the loss at each voltage.
4. **Answer.**
   | case | state |
   |---|---|
   | C below C_end | no lasting dip: wall above the plasma, V near V0 (inverse), or the classical sheath when emission is weak |
   | C above C_end, dip present | dip. V and the dip's edge from the solver. V < 0: space-charge-limited. V > 0: dip with the wall above the plasma (mixed) |
   | C above C_end, wall started without a dip | both states are solutions. Which is seen depends on the start and on disturbances. The rule says "two states possible" and does not choose |
   | solver finds no steady state (strip near r40) | "no steady forecast": such runs swing |

## What the rule does not claim
- **C_end is a floor, not the exact place where a dip is lost.** In particle runs the dip went at 1.10 to 1.15 times C_end (cylinder H, sphere B) and 1.47 to 1.58 times C_end (sphere S). A sudden cut of the loss can end a dip higher up.
- It gives no lifetime of either state.
- Waves of the emitted stream are not in the steady solver. Where they alone push the wall below the plasma (T_em/T_e 0.05, yield near 1.2) the rule is outside its range.
- V and loss of strip and disc only where the solver meets its own marks.

## Where numbers come from
| number | origin |
|---|---|
| 2 and 3.736 = 200/(4+sqrt 11)^2 | algebra of the plane model; depends on where lost ions return and where the plasma voltage is read |
| V, D/L, C_end for curved walls | solver, generic start, no run read |
| side loss, V of strip and disc | solver, ions in the solved field, no run read |
| outer limit of a dip, 0.90 L (0.85 to 0.95 not varied) | convention of the box, same in solver and particle code; NOT physics, C_end depends on it |
| 0.52 and x_eff = 0.069 or 0.0515 (version 1) | **withdrawn**, were read from states or runs |
| switching voltage 0.8 to 1.4 V of the 10 mm strip | ions moved in the mean field of a particle run (r00): the only step that still reads a run |

## Blind tests of this rule
| test | forecast fixed before the run | result |
|---|---|---|
| Disc, 4 mm, ring 55 V lower | V -44.5 V, loss 2.09 | PASS: -44.8 V, 2.13. Judged before this file was frozen |
| Strip, neighbour 3 V and 0.5 V lower | dip kept; dip lost | running |
| Fresh plane, cylinder, sphere | V, D/L along the descent; no dip below C_end | queued |
**Already seen of the running tests when this was written:** a3 (3 V lower) swings between -5.5 and -10 V up to 3.5 us, not scored before 5 us. Nothing of a05 or of the three walls.
**If a test fails:** the failed claim leaves the rule and the failure stays in this table; no number is adjusted.
