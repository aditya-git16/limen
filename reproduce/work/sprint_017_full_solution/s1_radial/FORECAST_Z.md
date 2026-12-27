# FORECAST_Z: do the solver's states stay when a particle code starts from them, and does the dip go below the predicted end? (locked before the runs)
**History, openly:** the blind tests with stepwise preparation were S1 MISSED, S2 PASS, F REFUTED, F2 REFUTED. In F and F2 most dips were lost before the scored stage. Those tests asked "does a run find the state by a given path". This one asks something narrower: **is the state itself a resting state of the particles, and is the end of the branch real?** It does not turn F and F2 into passes.
**Method:** `cpicz` (cpic14d plus one option). Until t 5000 the potential is held at the solver's profile while particles fill it (about 4 ion crossings). Then the field is free until t 15000 (about 8 crossings). Four times the particles, box, mesh and step as in F2.
| run | wall | C | end of dip (solver) | forecast after release | V | D/L |
|---|---|---|---|---|---|---|
| ZA1 | A cylinder R/L 1/3, K 9 | 8.0 | 4.5 | dip stays | -0.044 | 0.72 |
| ZA2 | A | 5.7 | 4.5 | dip stays | +0.025 | 0.82 |
| ZC | C cylinder R/L 1/6, Tem 0.1, K 16 | 5.5 | 3.9 | dip stays | +0.002 | 0.77 |
| ZH | H cylinder R/L 1/10, Tem 0.25, K 12.25 | 8.4 | 7.0 | dip stays | +0.065 | 0.86 |
| ZD1 | D sphere R/L 1/10, K 16 | 17.8 | 9.5 | dip stays | -0.037 | 0.75 |
| ZD2 | D | 12.0 | 9.5 | dip stays | +0.021 | 0.83 |
| ZG1 | G sphere R/L 1/6, Tem 0.15, K 6.25 | 14.0 | 8.7 | dip stays | -0.022 | 0.77 |
| ZG2 | G | 10.2 | 8.7 | dip stays | +0.020 | 0.85 |
| ZA0 | A, from the profile of C 5.7 | 3.4 | 4.5 | **dip goes** | | |
| ZH0 | H, from the profile of C 8.4 | 5.3 | 7.0 | **dip goes** | | |
| ZD0 | D, from the profile of C 12 | 7.1 | 9.5 | **dip goes** | | |
| ZG0 | G, from the profile of C 10.2 | 6.5 | 8.7 | **dip goes** | | |
**Marks.** Stay: dip (edge below 0.90 L) in at least 90% of t 7000 to 15000. Go: no dip in at least 90% of t 12000 to 15000. V within 0.03, D/L within 0.06 (16 marks).
**Pass: at least 7 of 8 stay, all 4 go, at least 13 of 16. Refuted: fewer than 5 stay, or fewer than 2 go.** Else not decided. A broken guard = wrong.
**Rivals.** Plane law for all shapes (dip fits above C 2): the four "go" runs keep their dip. "The solver's states are artefacts of its iteration": the eight leave.
**Doubt.** A (K 9) and G (K 6.25) swing when disturbed. ZH sits at 0.86, close to the box rule 0.90.
