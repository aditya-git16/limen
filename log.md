# Work log

A short account of how the result was reached, including what failed. Table 10 of the solution lists the forecasts of the last stage and the three earlier tests of the friction law with their outcomes. Earlier stages produced about 60 further forecast files, some of them refuted, which are not listed there.

## 22 to 23 December 2026: 1D code and a first leak rule
- Read the problem and the literature. Wrote a 1D particle code and checked field solver, plasma frequency, energy and the emitting wall.
- Scanned the ion loss by hand. Built a rule for the loss at which the sheath switches.
- **Failed:** the first blind test of a solver built on this rule, and its second version too. The leak rule was the weak point.
- Kraus and Raitses (2018) had already described a trapped-ion balance with sideways loss. The idea of a balance is therefore not new here.

## 23 to 25 December: strips in 2D
- Wrote a 2D particle code. A 0.25 mm grid was too coarse; 0.125 mm was used from then on.
- A strip next to a lower neighbour keeps its dip with no loss put in by hand: ions leave sideways.
- At a 20 mm strip the wall swings instead of settling. An earlier steady value for it was dropped.

## 25 to 26 December: one balance for plane and curved walls
- A friction balance gave the planar limits C = 2 and C = 3.736.
- **Failed:** the same friction law on cylinders and spheres, in three tests. It leaves out the inertia of the converging ions. The law was abandoned for curved walls.

## 27 December: kinetic solvers and locked forecasts
- **Curved walls:** a steady solver with ion inertia and angular momentum replaced the friction law. It gives the limit and the potential along a slow decrease of the loss.
- **Failed:** three kinds of forecast of the final branch (after a loop, a fine descent, and a release from a solver state). The start and the path decide. For curved walls the criterion therefore states which sheaths can exist and not which one appears.
- **Missed:** sphere S lost its dip 53% above the limit; cylinder J just beyond the allowed 1.8 times the limit. The steady solver fails on plane I, where ion waves matter.
- **Plane:** a time-dependent kinetic solver, which contains the waves, met 10 of 10 signs and 9 of 10 voltages. All ten runs started from a uniform plasma, and the solver also predicted which sheath forms in 10 of 10: a dip in eight, none in two.
- **Two states:** without particle noise the same planar settings rest at -10.76 V or at +0.81 V, depending on the start. The two forecasts about this were refuted and undecided because starts were wrongly prepared; the pairs were found afterwards.
- **Cause:** reflecting the ions at the edge of the strip raised the wall from -14.5 V to -0.3 V. A settled inverse state (about +1.7 V) was not reached, nor on the disc (-1.0 V).
- **Argon probe:** at the ionisation rate printed in the published study no steady state was reached from two starts, as forecast.
- **Disc:** a loss length carried over from the strip was refuted (1.16 against 0.50 to 0.67). The full orbit solver then forecast a new disc correctly.

## 27 to 28 December: second code
- **First campaign: 5 of 7.** Plane, disc and strip passed; cylinder and sphere missed. Our specification allowed two readings of the reference region. That accounts for the sphere's voltage gap, and can account for the cylinder's, but not for the cylinder's width. The score stands. Codex also audited this comparison; that was not an external review.
- **Second campaign: 4 of 4** on two new curved walls, with the reference region fixed by formula.

## 28 December: texts
- Solution written up. All figures are drawn from saved files; no run was repeated or rescored for them.

## Open
- Which branch a given history ends in on curved walls and strips, how long a branch lives, and the upper end of the region with two states.
- One seed per setting for strips and discs.
- A comparison with an experiment.
