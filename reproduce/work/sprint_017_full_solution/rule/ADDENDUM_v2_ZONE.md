# Addendum to rule version 2 (2026-12-27, after FORECAST_ZONE). `RULE_v2.md` itself is unchanged.
**FORECAST_ZONE: PASS** (Z1). It replaces the line "Strip: where the dip begins to last" under "Not claimed" for this one strip: 10 mm, 5.6 Debye lengths, ν_i ×4, yield 2, T_em 2.5 eV.

All values over 5 to 7 µs, one seed each. The last two columns were read after the verdict (`s2_strip/mean_profile.txt`).
| neighbour below the strip | mean V | time with V above 0 | side loss per held ion and ν_i | mean profile back at wall level at | frames with a dip that closes inside 25 mm |
|---|---|---|---|---|---|
| 0.5 V (a05) | −0.07 V | 70% | 0.000 | 25 mm | 60% |
| 3 V (a3) | −2.94 V | 25% | 0.027 | 12 mm | 55% |
| 6 V (a6, no forecast) | −5.11 V | 0% | 0.047 | 8.1 mm | 90% |
| 10 V (a10, forecast: lasts) | −8.28 V | 0% | 0.059 | 9.4 mm | 100% |
| 40 V (r40, 3 to 5 µs) | −14.5 V | 0% | 0.23 | 4.1 mm | 100% |

**So:** the strip stays below the plasma once its neighbour lies about 6 to 10 V (0.3 to 0.5 T_e) lower. Below that it crosses over again and again.

**Read it with care**
- "Lasts" means that V stays below 0. It does not mean rest: at 6 and 10 V the strip swings between about −10 and −1.5 or −3.6 V, with a period near 1.5 µs. The top of each swing was still rising at the end (10 V: −7.8, −4.6, −3.8, −3.6 V; 6 V: −5.8, −2.4, −1.5 V). At 10 V the rise is dying out. At 6 V it is not clear that it stops below 0.
- "Dip gone" at 0.5 V means the deep state is gone. A shallow minimum of about 1 V that flickers stays in front of the strip. The same holds for the strip with its exit closed.
- The loss was forecast at 0.13 (10 V) and 0.09 (6 V): the runs have half of it. The argument gave the direction, not the number.
