# Attack on rule version 2 (started 2026-12-27, by its own builder; an outside attack is still needed)
| # | attack | finding | what follows |
|---|---|---|---|
| 1 | "A simple closed law would have passed on the new curved walls too" (`rival_friction.py`) | **Fails.** Friction law inside the marks: cylinder 4 of 15 stages, sphere 0 of 18 (rms V 0.040 and 0.087 Te). Solver: 13 and 18 (13, not 14, because this script reads rounded numbers), rms 0.011 | claim stands |
| 2 | "The floor is a cheap claim" | **Partly right.** For cylinder J the dip was lost at 1.8 to 1.9 times the floor; any lower floor, also the plane's 2, would have held as well. It is a sharp statement only for sphere K (1.05 to 1.13), H (1.11 to 1.19) and B (1.07 to 1.15) | paper: call it a lower bound, give the distances wall by wall |
| 3 | "C_end is set by the 0.90 cut" | **Right.** D grows slowly with C there | stated as a convention in rule and paper |
| 4 | "Solver and particle code share the same model" | **Right.** Agreement shows that the equations are solved correctly and that the steady (or wave-carrying) state is the one reached. It does not show that uniform loss describes a real wall | stated under Limits; strip and disc have no such loss term |
| 5 | "The repair of the plane came after the failure" | Right, and it was then tested on ten new settings locked beforehand | order of events is in the paper |
| 6 | "Loss lowered only downwards" | Right: V and D were tested on the way down only. From above C_end without a dip the state can stay inverse | stated: history decides |
| 7 | "One seed" | Right for plane, J, K, disc, strips. H, B, S: two seeds | Codex packet |
| 8 | "In disc and strip, V is far below the plasma, so the test is far from the limit" | Right for the disc (-45 V). The strip near the limit swings and is not forecast | stated; FORECAST_ZONE maps it |
**Nothing found that ends a claim. Two sentences made more careful (2, 3).**
