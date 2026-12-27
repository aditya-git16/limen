# Verification packet 2 for Codex: one key point per shape
PC-1760, 2026-12-27. Rule under test: `rule/RULE_v2.md` (you may read it; it holds no answer to P1, P2, P3; it does print P4's voltage and loss). Second state of this packet: P1 was a point of the radial box; the solver failed there (FORECAST_WALLS), so P1 is now a point of the plane box you know from packet 1.
## Rules
1. **Your own code.** Do not open our code, runs, figures, LOG.md or `packet/sealed/` before your numbers are written down and hashed.
2. Report every run, also failed ones. A run that breaks a numerical limit is not scored.
3. P4 is only partly blind (its answer is in the rule). P1 to P3 are blind. P5: earlier drafts print the voltage with the exit open.
4. Two seeds where you can afford it. Different outcomes from two seeds = "not reproduced".
5. Limits: dx <= 0.5 cold emitted Debye length, omega_pe dt <= 0.2, speed x dt < dx.

## P1: plane
Box, dip rule, loss, limits: exactly the plane set-up of packet 1 (`verify/017_codex_confirm_part1/packet.md`, points 1 to 5).
| | T_em | yield | q | nu_i | start | length | read |
|---|---|---|---|---|---|---|---|
| **P1a** | 3 eV | 1.6 | 0.6 | x1 | uniform | 12 us | 6 to 12 us |
| **P1b** | 4 eV | 2.0 | 0.08 | x1 | uniform | 12 us | 6 to 12 us |
At least 1900 ions per n0 mm. **Pass:** sign of V right and V within the larger of 0.4 V and 15% of the sealed solver value, in both. The two lie on different sides of the condition.

## P2 and P3: cylinder and sphere (one box)
Units: length lambda_D, speed sqrt(T_e/m_e), time 1/omega_pe, potential T_e/e, density = that of the hot reservoir. m_i = 1836 m_e, T_i = 0.01.
| | P2 cylinder | P3 sphere |
|---|---|---|
| wall at r = R, edge at R + 30 | R = 7 | R = 7 |
| T_em | 0.15 | 0.25 |
| start loss rate | 8.268e-4 | 2.148e-3 |
| **target loss rate** | **2.994e-4** | **8.991e-4** |
- **Edge:** potential 0. Hot electrons enter there as a half-Maxwellian of density 1 at T_e (flux 1/sqrt(2 pi)); electrons that reach it are gone. An ion that reaches it is turned back (radial speed reversed).
- **Wall:** emits flux 1 per area (half-Maxwellian at T_em; sideways speeds at T_em), whatever arrives. It floats, with a capacitance of 5 per area. Electrons that hit it are gone.
- **Ions:** number fixed; start uniform at density 1. Collisions: at the constant rate 2.7228e-3 all velocity components are drawn anew from a Maxwellian at T_i. An ion that hits the wall comes back at T_i, evenly by volume, between the dip's edge and the outer edge (over the whole gap if there is no dip).
- **Electrons have no collisions.** Angular momentum is kept in P2 and P3.
- **Dip:** potential smoothed in time (e-fold 50). Its edge r_d is the first mesh point off the wall where this is back at the wall's value. If r_d lies within 3 of the outer edge, or none exists, there is no dip.
- **Loss:** every ion at r < r_d is taken out at the loss rate and put back at T_i, evenly by volume, beyond r_d.
- **Path:** uniform plasma, wall at -1, start loss rate for t = 6000. Then lower the rate by at most 7% per step, each step t = 3000, to the target. Stay there for t = 5000, read the second half. A cut in one step can throw the dip out: that is known and not what is asked.
- **Report:** V = wall minus mean potential of the outer half (by volume); D/L = (r_d - R)/30; share of time with a dip; both seeds.
- **Pass:** dip in more than half of the time, V within 0.04 and D/L within 0.06 of the sealed solver value.

## P4 and P5: round disc and strip
Hydrogen mass 1 u, n0 = 3.5e14 m^-3, T_e 20 eV, T_i 0.1 eV, T_em 2.5 eV. c_s = sqrt(eT_e/m_i), v_T = sqrt(eT_e/m_e).
- **Box:** wall at x = 0, mirror at x = 50 mm. Sideways: from the middle of the emitter to a mirror.
- **P4 disc (r, z):** emitter r < 4 mm, second plate around it, mirror at r = 5.5 mm; second plate held 55 V below the emitter. **P5 strip (x, y):** emitter |y| < 5 mm, second plate 1.5 mm wide on each side (mirror at 6.5 mm), held 40 V below the emitter.
- The wall potential goes over from one plate to the other linearly across 1 mm, beginning at the emitter's edge. The pair floats together: the sum of all charge that arrives and leaves sets its level.
- **Emission:** only from the emitter, 2 electrons for each electron that hits it from the hot population. Electrons that come back do not emit. The second plate emits nothing.
- **Collisions, redraw from a Maxwellian:** electrons at 8 v_T/(100 mm), to T_e, only at x > 12.5 mm; ions at 12 c_s/(100 mm), to T_i, everywhere.
- **An ion that reaches a plate** comes back as an ion-electron pair (T_i, T_e) at a random place with x > 12.5 mm.
- **Held ion:** in front of the emitter, below the lower of the two rims of the dip in its own column (energy along x + potential), nearer than the place where that level is reached again.
- **Side loss:** held ions that cross the emitter's edge outward minus inward, per held ion and per ion collision rate.
| | run | length | pass |
|---|---|---|---|
| P4 | disc as above, start from any state with a dip | 4 us, read the last 2 | V within 4 V and side loss within 15% of the sealed value |
| P5a | strip, exit open | 5 us, read the last 1 | dip kept, V below -8 V |
| P5b | same start, but every ion that crosses y = 5 mm at x < 12.5 mm is turned back (y mirrored, v_y reversed) | 6 us, read the last 1 | V above -3 V |
P5 passes only as a pair. It asks for the cause: only the ions' way out differs.
## Deliver
A table per point with seed, steps, limits reached, numbers, pass or not; the hash of that table written before unsealing; then the comparison.

## Order and cost (8 cores in all, nothing else running)
P1 first (12 us plane runs, cheap), then P2 and P3, then P4 and P5 (2D, several hours each). Write only in your own folder, for example `verify/018_codex_unified_rule/`.
