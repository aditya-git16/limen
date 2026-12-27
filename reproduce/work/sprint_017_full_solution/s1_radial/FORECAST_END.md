# FORECAST_END: where does a resting dip end when the loss is lowered gently? (locked before the runs)
**Question.** The solver says a dip cannot last below a loss C_end, where it would fill the whole gap. Zero fitted constants. Earlier tests lost dips above it through kicks; none has rested below it.
**Runs.** From the three dips that rested quietly, loss lowered by 7% per stage, t 5000 per stage (4 to 5 ion crossings), until C is 25% below the predicted end. Code cpic14d, box, mesh and step unchanged.
| wall | start | predicted C_end (solver) | stages |
|---|---|---|---|
| H cylinder R/L 1/10, Tem 0.25, K 12.25 (4x particles) | YH6, C 10.35 | 7.0 | 9.65 to 5.2 |
| B sphere R/L 1/3, Tem 0.2, K 9 (4x particles) | XB4, C 8.9 | 7.2 | 8.3 to 5.4 |
| S sphere R/L 1/6, Tem 0.2, K 16 (1x) | G3, C 13.0 (runs' V0 0.1785) | 7.7 in the same units | 12.1 to 5.8 |
**Reading:** a stage has a dip if its edge is below 0.90 L in more than half of the profiles with t > 2500 of the stage. The end lies between the last stage with a dip and the first without.
**Forecast:** the middle of that bracket is 0 to 25% ABOVE C_end in each wall (particle noise throws the dip out a little early).
**Pass: at least 2 of 3 middles within -10% to +25% of C_end, and in no wall does a dip rest at C < 0.85 C_end. Refuted: a dip rests below 0.85 C_end in any wall, or two middles more than 40% above it.** Else not decided.
**Rival.** Plane law for all shapes: the dip fits down to C 2, so it stays in every stage of all three walls.
**Not blind in one respect:** these walls were chosen because their dip rested. The end itself was not run in any of them.
