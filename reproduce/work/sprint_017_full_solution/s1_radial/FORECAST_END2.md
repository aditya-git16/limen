# FORECAST_END2: was the early loss in wall S noise? And do H and B repeat? (locked before the runs)
**Why.** FORECAST_END passed on H (+15%) and B (+11%), one seed each, and missed on S (+63%), which had a quarter of their particles.
**Runs** (cpic14d, mesh, step and box unchanged; loss lowered 7% per stage, t 5000 per stage):
- Sa, Sb: sphere S (R/L 1/6, Tem 0.2, K 16), four times the particles, own start from a uniform plasma at C 22 (t 6000), down to C 5.5. Two seeds.
- Ha (from YH6, C 10.35 down to 5.4), Ba (from XB4, C 8.9 down to 5.4): as before with new seeds.
**Reading as in FORECAST_END:** dip in a stage = its edge below 0.90 L in more than half of the profiles with t > 2500. The end lies between the last stage with a dip and the first without.
**Solver, unchanged, no fitted number:** C_end 7.7 (S), 7.0 (H), 7.2 (B).
**Forecast:** middle of the bracket within -10% to +25% of C_end in all four.
**Verdict on S:** NOISE if both Sa and Sb are inside -10% to +25%; SOLVER WRONG THERE if both are more than 40% above; else NOT DECIDED.
**Verdict on repeats:** REPEATED if both Ha and Ba are inside -10% to +25%.
**The necessary condition is refuted** if a dip rests below 0.85 C_end in any chain.
**Void:** no dip in Sa or Sb in the stage at C 19 (start failed): that chain says nothing.
**Rival:** plane law, dip down to C 2 in every shape: never lost here.
**Not blind:** the four walls and their C_end are known, H and B were seen once.
