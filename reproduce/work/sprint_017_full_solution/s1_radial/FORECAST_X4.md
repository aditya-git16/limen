# FORECAST_X4: do the spontaneous jumps come from particle noise? (Sprint 017, locked before the runs)
FORECAST_F was refuted by jumps after a rest: BL (dip lost at t 6000 to 8000), DU (6000 to 8000), AW (dip appears at 6000 to 10000), CW (4000 to 6000). The solver has a resting state at each of these points.
**Test:** the same settings, box, mesh, step and code, **four times the particles** (weights a quarter, emission and source numbers four times), new seeds. Each point held for t 28000, twice as long as before.
| run | setting | start |
|---|---|---|
| X_D | D at C 17.8 | dip, through C 45 and 22 as before |
| X_B | B at C 8.9 | dip, through 22, 15, 12, 10.3 |
| X_A | A at C 8.0 | no dip: C 3.6, wall started level with the plasma, t 4000 |
| X_C | C at C 10.2 | no dip: C 3.1, same |
| | "particle noise": forecast | rival "waves of the plasma itself" |
|---|---|---|
| X_D, X_B, X_A, X_C | start state kept for at least t 16000 (twice the old life) | state left within about the old time |
**Noise shown: at least 3 of 4 keep their state to t 16000. Waves shown: at least 3 of 4 leave it before t 12000.** Else: both or not decided.
Why I expect noise: the density noise halves. In the plane of sprint 016 the life of the inverse state grew with the particle number (1.8, 3.2, 6.4 us at 480, 960, 1920 per mm), and the noise-free runs stayed for good. In curved runs the waves carry only 0.005 to 0.010 of the ion force.
**Doubt.** At Tem/Te 0.1 (X_C) V0 is only 0.10 Te; ion waves of the plane reach 0.05 to 0.11 there. X_C may be the one that falls.
