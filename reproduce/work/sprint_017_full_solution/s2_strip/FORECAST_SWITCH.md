# FORECAST_SWITCH: at which neighbour voltage does the strip lose its dip? (locked before the runs)
**Known:** neighbour at the strip's voltage: dip lost (r00, r00b: +0.4, +0.8 V, swinging). 40 V below: dip kept (r40, c40: about -14.5 V). Nothing between has been run in this setting (10 mm, yield 2, nu_i x4, 2.5 eV, neighbour 1.5 mm half width).
## Derivation (no fitted number)
1. The dip needs f = loss x K/(V0/Te) above 2 to fit and above 3.736 for V < 0. K = 36, V0 about 1.9 V = 0.095 Te. So the loss per held ion and nu_i must pass 0.0053 to 0.0099.
2. Loss (`s6_solver/door.py`): ions of the solver in r00's own field while it still had its dip (first 0.5 us), plus the neighbour's field, unscreened: 0.0014 at 0 V, 0.0023 at -0.3, 0.0065 at -1, 0.018 at -2, 0.071 at -5 V.
3. **Switching voltage: 0.8 to 1.4 V below the strip (0.04 to 0.07 Te).** With a factor 2 either way in the loss: 0.4 to 2.1 V.
## Runs (start file and settings of r00 and r40, 7 us, 4 cores each)
- a3: `a3 10 scl 7 side=1.5 g=2 nui=4 vset=-3 seed=41`: loss about 0.035, f about 13: **keeps its dip.**
- a05: `a05 10 scl 7 side=1.5 g=2 nui=4 vset=-0.5 seed=42`: loss about 0.003, f about 1.2: **loses it.**
## Marks
| | forecast | rival "the dip needs a neighbour lower by about Te (20 V)" | rival "any lower neighbour will do" |
|---|---|---|---|
| W1 a3: mean V over 5 to 7 us below -2 V, and every half us from 5 us on below 0 | yes | no | yes |
| W2 a05: mean V over 6 to 7 us above -1 V | yes | yes | no |
**BRACKETED (0.5 to 3 V): W1 and W2. RULE REFUTED: a3 has mean V above -1 V over 5 to 7 us, or a05 lies below -3 V over 6 to 7 us with a slope under 0.5 V per us from 5 us on.** Else not decided.
**Reported, not scored:** loss of a3 against 0.035 (0.018 to 0.07).
**Weak points.** One seed each. The strip swings (r40: held ions by 30%), r00 needed 4.5 us to cross zero, so 7 us may be short for a05. The neighbour's field is taken unscreened, which overstates the loss and so understates the switching voltage. The field of r00 is from a particle run, so this forecast is not free of particle input.
**Void:** emitted density past the printed limit.
