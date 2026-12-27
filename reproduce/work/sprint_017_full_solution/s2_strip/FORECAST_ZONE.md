# FORECAST_ZONE: where does the strip's dip begin to last? (locked before the runs)
**Known:** neighbour at the strip's voltage and 0.5 V below: the deep dip goes (r00, r00b, a05). 3 V below: it comes and goes, V between -10 and +0.3 V (a3; loss 0.027 per held ion and nu_i). 40 V below: it stays, -14.5 V, held ions swing by 30% (r40, c40; loss 0.23 to 0.245).
**Argument.** Existence needs a loss of 0.005 to 0.010; a3 has three times that and still does not rest. A dip that lasts must also refill evenly: the loss must be fast enough that held ions leave before a cloud builds up that lifts the wall. In a3 a held ion stays 1/(0.027 nu_i) = 37 collision times, about 7 us, as long as the run; in r40 about 4 (0.8 us, the period of its swing). Loss grows about with the voltage at small values (`door.py`: 0.018 at -2, 0.071 at -5): about 0.09 at -6 and 0.13 at -10 V, that is 2.2 and 1.5 us. This is an argument for the direction, not a derived limit.
**Runs:** as a3, 7 us, 4 cores each: a10 `vset=-10 seed=43`; a6 `vset=-6 seed=44`.
| mark | forecast |
|---|---|
| Z1 a10: V below 0 in every half us from 5 to 7 us, mean below -4 V | yes: **the dip lasts at -10 V** |
| Z2 a6 | **no forecast**, for the map only |
**PASS: Z1. REFUTED: a10 has a half us above 0 between 5 and 7 us.** Else not decided.
**Then the answer is a zone:** no lasting dip at 0.5 V, coming and going at 3 V, lasting at 10 V below the strip (0.025, 0.15, 0.5 Te).
**Weak points:** one seed each; 7 us; the zone holds for this strip (10 mm, 5.6 Debye lengths, nu_i x4), which swings even at -40 V.
