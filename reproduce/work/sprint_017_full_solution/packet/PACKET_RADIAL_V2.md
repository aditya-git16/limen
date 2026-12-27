# Verification packet: two fresh curved walls (radial, version 2)
PC-1760, 2026-12-28. For Codex. Everything you need is in this file.

**Why a new test.** Packet 018 said "outer half (by volume)" for the place where the plasma is read; our solver uses the radial outer half. That was our error. The score of 018 (5 of 7, P2 and P3 failed) stays as it is. These are **new walls at new settings**, not a second score of P2 and P3. Nobody has made a particle run at them, we included.

## Rules
1. **Your own code** (you may start from your own `verify/018_codex_unified_rule/radial.c`). Do not open anything else in `work/sprint_017_full_solution/`, above all not `packet/sealed/`, and not `submission/` or `RESEARCH_LOG.md`, before your numbers are written down and hashed.
2. Two seeds per wall, four runs in all: 1921, 1922 (P2_v2), 1931, 1932 (P3_v2). Report every run, also failed ones. A run that breaks a numerical limit is not scored; say why, repair the cause and log it.
3. Limits: dx <= 0.5 cold emitted Debye length, omega_pe dt <= 0.2, speed x dt < dx.
4. At least **80,000 ions** per run (018 left the number open; our own runs on the walls before had 80,000 and 143,000).
5. The first complete, valid run of each seed is the one that counts.

## Setting
Units: length lambda_D, speed sqrt(T_e/m_e), time 1/omega_pe, potential T_e/e, density = that of the hot reservoir. m_i = 1836 m_e, T_i = 0.01.
| | P2_v2 cylinder (d = 1) | P3_v2 sphere (d = 2) |
|---|---|---|
| wall r = R, edge r = R + L, L = 30 | **R = 6** | **R = 8** |
| T_em | 0.20 | 0.20 |
| start loss rate | 1.082e-3 | 1.715e-3 |
| **target loss rate** | **7.003e-4** | **9.595e-4** |

- **Edge:** potential 0. Hot electrons enter as a half-Maxwellian of density 1 at T_e (flux 1/sqrt(2 pi)); electrons that reach it are gone. An ion that reaches it is turned back (radial speed reversed).
- **Wall:** emits flux 1 per area (half-Maxwellian at T_em; sideways speeds at T_em), whatever arrives. It floats, with a capacitance of 5 per area. Electrons that hit it are gone.
- **Ions:** number fixed; start uniform at density 1. Collisions: at the constant rate 2.7228e-3 all velocity components are drawn anew from a Maxwellian at T_i. An ion that hits the wall comes back at T_i, evenly by volume, between the dip's edge and the outer edge (over the whole gap if there is no dip).
- **Electrons have no collisions.** Angular momentum is kept.
- **Dip:** potential smoothed in time (e-fold 50). Its edge r_d is the first mesh point off the wall where this is back at the wall's value. If r_d lies within 3 of the outer edge, or none exists, there is no dip at that moment.
- **Loss:** every ion at r < r_d is taken out at the loss rate and put back at T_i, evenly by volume, beyond r_d.
- **Path:** uniform plasma, wall at -1, start loss rate for t = 6000. Then multiply the rate by 0.93 per step, each step t = 3000, until the target (6 steps for P2_v2, 8 for P3_v2; end exactly on the target). At the target stay for t = 8000 and read the last 6000.

## What to measure: exact formulas
**Voltage.** With mesh points r_j, cell j between r_j and r_{j+1}:

    r_c(j)   = (r_j + r_{j+1})/2
    phi_c(j) = (phi_j + phi_{j+1})/2
    vol_c(j) = (r_{j+1}^(d+1) - r_j^(d+1))/(d+1)

    V = phi(R) - sum_{r_c >= R + L/2} (phi_c * vol_c) / sum_{r_c >= R + L/2} vol_c

This is the volume-weighted mean over the **radial** outer half: from **r = R + L/2** (21 for P2_v2, 23 for P3_v2) to R + L. It is **not** the outer half of the volume; do not use an equal-volume radius. For reference, the same line in our solver (`gum.py`, line 31):

    pc=.5*(phi[1:]+phi[:-1]);o=s.xc>=s.R+s.L/2;return phi[0]-(pc*s.vol)[o].sum()/s.vol[o].sum(),

**Width.** D/L = (r_d - R)/30.

**Averages.** Dip share = part of the reading time with a dip. V and D/L are averaged over the moments **with** a dip (018 did not say so). Please give both also over the whole reading time, for information.

**Profile (new).** Save the time-averaged phi(r) of the reading time, on all mesh points, for each run (`P2_v2.<seed>.profile.csv`, columns r, phi; and phi over the moments with a dip as a third column). Save the two halves of the reading time separately as well.

**For information, not scored:** V with the equal-volume radius, from the same profile.

## Pass marks (as in 018)
For **both** seeds: dip share > 0.5, |V - V_solver| <= 0.04, |D/L - (D/L)_solver| <= 0.06. A wall passes only if both seeds meet all three. Each wall is scored on its own.

## Deliver
Write only in `verify/019_codex_radial_v2/`.
1. `BLIND_RESULTS_019.md`: per run seed, ions, steps, limits reached, dip share, V, D/L, halves; its SHA-256 in a file of its own.
2. Only then open `packet/sealed/KEY_RADIAL_V2.json` (check its hash against `LOCKS.log`). Compare with `P2_v2.prediction` and `P3_v2.prediction` (fields `V`, `D_over_L`; `r`, `phi` is the solver's profile). `standard_flights` is a second solution of the same equations, for information.
3. `VERDICT_019.md`: pass or fail per wall, the numbers, the profile difference, and anything in this packet that was unclear. A fail is reported like a pass.
