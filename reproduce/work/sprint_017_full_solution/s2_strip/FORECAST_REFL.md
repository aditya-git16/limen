# FORECAST_REFL: does the sideways exit of ions keep the strip's dip alive? (Sprint 017)
Written before any run of this test. Known: r00b (neighbour at the strip's voltage, second seed) was judged NOT SETTLED at 01:12: +0.80 V over 8 to 10 us, but with dips to -1.1 V at 7.5 to 8 us. So a strip without side loss is above the plasma on average and still swings by about 1 V.
**What is open.** r40 (neighbour 40 V below the strip) keeps a dip at -14.5 V; r00 (neighbour at the strip's voltage) does not. But the two runs differ in more than the ion exit: the neighbour's voltage also changes the field over the strip and which electrons the neighbour collects. So r40 against r00 does not prove the cause.
**The control.** Go on from the end of r40 with everything unchanged, and put a wall for ions only at the strip's edge (y = 5 mm, 0 < x < 12.5 mm, where ions are not given back): an ion crossing this line either way is turned back with its energy unchanged. Electrons, field, voltages, neighbour and collisions stay as they are. Code: copy of pic4 (the library r40 ran with) with one added line (`refl=2`).
Why both ways and all ions, and not only held ions going out: "held" is defined by the dip. When the dip fades, nothing is held any more and the mirror would switch itself off half way.
| run | command | purpose |
|---|---|---|
| f40 | `f40 10 scl 6 side=1.5 g=2 nui=4 vset=-40 seed=11 refl=2 from=.../track12_strip_delay/r40_end.npz` | exit closed |
| c40 | `c40 10 scl 2 side=1.5 g=2 nui=4 vset=-40 seed=11 refl=0 from=.../track12_strip_delay/r40_end.npz` | exit open, same start |
## Derivation
1. Exit closed: loss rate 0, so f = 0, below the threshold 2. In the plane no dip fits. Held ions grow until the dip is gone.
2. Balance: strip 5 mm, yield 2, gives 10. Collected: 5 (strip) + about 1.5 exp(-2) = 0.2 (neighbour, 40 V = 2 Te lower) - ions 0.05. Working yield 10/5.15 = 1.94. Plane without waves at 2.5 eV: V0 between 1.62 V (yield 1.75) and 2.04 V (yield 2): **1.94 V**. The waves take off about 0.5 to 1 V (r00: V0 1.23 V, seen +0.43 at 5 us).
3. Time: r00 needed 3.6 us from the same number of held ions (18 N0 mm2, at 0.7 us) to V = 0 (4.3 us). So V crosses 0 at about 3.5 us; scored over 5 to 6 us.
## Marks (f40: mean over 5 to 6 us; c40: mean over 1 to 2 us)
| | forecast | rival R1: "the low neighbour's field or its electrons hold the dip" | rival R2: "waves, not the exit, empty the dip" |
|---|---|---|---|
| M1 f40 mean V | > -2 V | about -14 V | about -14 V |
| M2 c40 mean V | < -12 V | < -12 V | < -12 V |
| M3 f40 mean V | 0 to +2 V | - | - |
| M4 f40, highest potential beyond 1 mm minus wall | <= 0.1 V | > 5 V | > 5 V |
**Verdict.** Cause shown: M1 and M2. Full pass: M3 and M4 as well. Refuted: f40 below -8 V and rising by less than 0.5 V per us over the last 2 us. Anything else: not decided.
**Checks done before the lock (`smoke.sh`, from r40_end):** `refl=0` against the unchanged pic4, 0.02 us: all counts, charges, potential sums and particle sums identical. `refl=2`, 200 steps: 337 ions turned back, held ions past the edge 0, charge residual 1.3e-10.
**Weak points.** One seed. The wall also stops ions that would come in from above the neighbour. Mesh 0.125 mm as in r40; void if the emitted density passes the printed limit.
