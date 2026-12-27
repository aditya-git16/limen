# One steady kinetic solver for plane, cylinder and sphere
Sprint 017, PROVISIONAL. Code: `rks.py` (densities), `flightr.c` (ion flights), `gum.py` (Poisson loop), `branch.py` (follows the dip state). d = 0, 1, 2 is the only shape switch.
Units: lengths λ_D, speeds v_T = √(T_e/m_e), voltages T_e/e, densities the hot reservoir's. Wall at r = R, plasma edge at S = R + L, φ(S) = 0.
## 1. Equations
**Poisson.** (1/r^d) d/dr (r^d dφ/dr) = n_h + n_em − n_i.

**Electrons, no collisions.** Energy E = v²/2 − φ and angular momentum ℓ = r v_t are kept. For Λ = ℓ²/2 the motion along r runs in the barrier U(r) = Λ/r² − φ. With a Maxwellian the share of Λ at radius r is known exactly, F(z) with z = Λ/(T r²): sphere 1 − e^(−z), cylinder erf √z, plane no classes.
For each Λ the incoming hot electrons that reach r are those above B_o(r) = max of U between r and S. Those that come back are the ones that do not pass B_i(r) = max of U between R and r. So
n_h(r) = e^φ Σ_Λ w_Λ(r) [erfc √(B_o − U) − ½ erfc √(max(B_i, B_o) − U)],
and the same with inside and outside exchanged, temperature T_em and birth at R, for the emitted ones. Fluxes to the wall follow from the highest barrier on the whole way. Closed orbits beyond the potential minimum are filled with the reservoir's Maxwellian (`fill=1`) or left empty (`fill=0`); the comparison is in section 4.

**Ions, collisions at rate ν_i.** Between two collisions an ion flies in φ/m_i + ℓ²/(2r²), taken as linear inside a cell, so each cell is crossed exactly. Its weight decays with ν_i, plus ν_loss inside the dip (R < r < r_d, where φ(r_d) = φ(R)). This gives a matrix R_jk: time spent in cell j by an ion that starts in cell k from a Maxwellian of T_i. With the start rate s:
n = R s, s = ν_i n + (lost + wall-hitting ions, given back evenly per volume beyond r_d). Total ion number fixed.

**Wall.** Floating: J_em,out + Γ_i = Γ_h.
## 2. Solution
Given φ all densities follow without iteration. Then one nonlinear Poisson step in which ions answer as e^(−δφ/2T_i) and hot electrons as e^(δφ). This answer only guides the path: at δφ = 0 the exact densities satisfy Poisson. Mixing of the last six steps (Anderson) speeds it up. Stop: rms δφ < 2·10⁻⁴ T_e and current balance < 2·10⁻³.
**No number is fitted, no run is read** when `branch.py` starts from its own generic dip.
## 3. Why curvature matters: the force budget
Steady ion momentum along r, summed over the ions between the dip and radius r:
−n_i dφ/dr = m_i ν_t n_i u + (1/r^d) d(r^d P_rr)/dr − d P_tt/(r) (friction, then pressure with inertia inside P_rr = m_i n_i⟨v_r²⟩, then sideways pressure); ν_t = ν_i, plus ν_loss inside the dip; u < 0 towards the wall.
In the plane the pressure term is small and the friction gives the rise of the potential: that is the old law, f = 2 and 3.736. In a converging flow the ions speed up and heat along r, and the term reaches up to half of the friction, with the opposite sign. Read from saved runs at K = 16 (sprint 016, `budget.py`), in T_e:
| shape | friction | pressure and inertia |
|---|---|---|
| plane | drives the rise | −0.01 to +0.03 |
| cylinder | +0.37 to +0.47 | −0.06 to −0.08 |
| sphere | +0.57, +0.72 | −0.24, −0.37 |

The friction-only law left this out and missed three locked tests. The solver has it exactly, because it follows the orbits.
## 4. Checks
See LOG.md (2026-12-27). Unit checks against exact formulas; six saved runs; mesh, flights and fill in `conv.txt`.
## 5. What is left out
Waves and particle noise; electron collisions (the runs of this box have none); time dependence. So it gives which states exist, not how long a state lives.
