# FORECAST_E1: inverse sheath at 5 eV and low voltage, no particle noise, loss on (Sprint 017, written before the three new runs)
**Question.** At 5 eV, yield 1.2 (V0 1.10 V) the inverse state fell in 3 of 3 normal particle runs. Is that the equations or the particle noise?
**Already known, not a forecast:** Bt (track 11): 5 eV, yield 1.2, q 0.3, quiet start, 12 us, stays at +1.081 V. RULE.md of sprint 016 calls this test "not run"; that is wrong. N1 (track 7): 2.5 eV, yield 1.5, V0 1.15 V, q 0.5: falls. The two have nearly the same V0 and opposite ends.
**Limit of Bt:** the code takes ions out only while a dip is open. In a quiet run it never opens, so the loss is never tried. The new runs therefore start with a random ion density ripple of 1% per cell.
**Solver:** track 11's vp.c unchanged (hash 2d93736b), N 400/256/512/320, dt 0.1 ns, nu_i x1. Start: settled at nu_i x30 for 2 us, then ripple (seed 1), loss on, 8 us.
| run | Tem eV | yield | V0 (V) | q | rule (A_w 0.002 Te = 0.04 V) | rival "falls below a fixed V0 of 1.2 V" |
|---|---|---|---|---|---|---|
| E1 | 5 | 1.2 | 1.096 (ks.py) | 3 | stays | falls |
| E2 | 5 | 1.15 | about 0.84 (line through yields 1.2, 1.35) | 3 | stays | falls |
| E3 | 5 | 1.1 | about 0.6 | 3 | stays | falls |
"Falls": mean V over the last 0.2 us below half of V0 within 8 us. "Stays": the opposite, and mean V of the last 4 us within 0.15 V of V0.
**Pass: 3 of 3 stay. Refuted: E1 or E2 falls.** Anything else: not decided. dx/cold <= 0.5, wp dt <= 0.2 or the run is void.
**What a pass means:** without noise the state is stable against a small push. It does not say how large a push it survives, nor how long it lives with particle noise.
