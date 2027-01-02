# Sheath selection at emitting electrodes by a trapped-ion balance (OpenRSI-Physics PC-1760)

**Aditya Anand**

*Indian Institute of Technology Delhi, New Delhi, India*

28 December 2026

## Abstract

The fate of a virtual cathode depends on how rapidly the surrounding boundaries remove ions formed by charge exchange. We obtain a criterion for persistence by comparing removal and supply in the limiting configuration of the potential well. For a floating wall with positive zero-loss potential $V_0$, the ratio of these rates is $C=\nu_{\mathrm{loss}}\nu_{\mathrm{i}} L^2/[c_{\mathrm{s}}^2(eV_0/T_{\mathrm{e}})]$ in the friction-limited regime. A planar calculation gives distinct thresholds for a dip ($C>2$) and for a negative wall potential relative to the outer half of the gap ($C>3.736$). Kinetic calculations give dip limits of 4.2–7.0 for the cylinders and 7.2–9.6 for the spheres studied. For a plane started from a uniform plasma, a time-dependent model predicts which sheath forms in 10 of 10 particle simulations. An independent particle code met 5/7 forecasts in the first campaign, missing both curved walls, and 4/4 runs on new curved walls in the second. Above the calculated limit the same parameters can support either sheath. The criterion constrains existence and leaves branch selection dependent on preparation.

**Keywords** emissive sheath, virtual cathode, inverse sheath, ion trapping, charge exchange, particle-in-cell simulation, bistability

## 1. Introduction

Divertors, Hall thrusters, emissive probes and cathodes can all return electrons to the surrounding plasma. At a floating surface the current must vanish. Once the emitted flux exceeds the flux that can escape, the electric field must return some of the emitted electrons. The location of this retarding field determines whether the plasma accelerates ions towards the surface or repels them.

Figure 1(a) illustrates the two possibilities. In the space-charge-limited (SCL) sheath of Hobbs and Wesson [1], slow emitted electrons accumulate just outside the wall. Their space charge produces a local minimum in potential, the virtual cathode. An electron leaving the wall must surmount an energy barrier $e(V_{\mathrm{w}}-\phi_{\min})$. Beyond the minimum the potential rises towards the plasma, which lies above the wall. In an inverse sheath the wall itself lies above the plasma. The fall from the wall to the plasma retards the emitted electrons even in the absence of an extended well.

The distinction is particularly important in a neutral gas. Charge exchange transfers the charge of a fast ion to a slow neutral. An ion formed near the minimum can lack the energy to reach either rim. As these cold ions accumulate, their positive charge compensates the emitted electron charge. Campanell and Umansky [2] showed in 2016 that this process can replace the classical sheath by an inverse sheath. Johnson and Campanell [3] subsequently calculated the filling time.

![Figure 1. mechanism](figures/fig1_mechanism.png)

**Figure 1.** (a) Planar Vlasov–Poisson profiles averaged over 6–12 $\mu$s. The shaded interval next to the wall extends to the return of the A4 profile to $V_{\mathrm{w}}$. The outer half defines the reference for each profile. A9 retains a shallow undershoot on the plasma side of the barrier. (b)–(d) Emitters (blue) with prescribed ion removal. Dashed outer boundaries mark the gap $L$. (e), (f) Strip and disc beside conductors (grey) at $V_{\mathrm{w}}-\Delta V$. Red arrows indicate lateral escape schematically.

The planar filling mechanism leaves open the effect of a finite ion escape path. We address PC-1760 by separating the existence of a dip, the sign of the floating potential and the dependence of the final state on its preparation.

## 2. Physical mechanism and kinetic selection criterion

Consider a floating wall that emits electrons of temperature $T_{\mathrm{em}}$ into a gap of length $L$, filled with plasma of electron temperature $T_{\mathrm{e}}$ and sound speed $c_{\mathrm{s}}$. Ions collide with the gas at the rate $\nu_{\mathrm{i}}$ and are removed from the dip at the rate $\nu_{\mathrm{loss}}$ per trapped ion. The potential of the wall relative to the plasma is $V=V_{\mathrm{w}}-\bar{\phi}_{\mathrm{pl}}$, with $\bar{\phi}_{\mathrm{pl}}$ the mean over the outer half of the gap. Ions with insufficient energy to cross the barrier remain trapped until heating or transport removes them. Their number satisfies

$$
\frac{\mathrm{d}N}{\mathrm{d}t}=S-R .
\tag{1}
$$

At rest capture $S$ equals removal $R$ on either branch. The useful comparison is between the rates available as the dip approaches the full length $L$. For $c_{\mathrm{s}}=(T_{\mathrm{e}}/m_{\rm i})^{1/2}$ the friction-limited speed is $eV_0/(m_{\rm i}\nu_{\mathrm{i}} L)$. Dividing by $L$ gives the replacement rate per ion. The ratio of removal to replacement is

$$
C=\frac{\nu_{\mathrm{loss}}\,\nu_{\mathrm{i}}\,L^2}{c_{\mathrm{s}}^2\,(eV_0/T_{\mathrm{e}})},\qquad V_0>0 .
\tag{2}
$$

$V_0$ is the potential at which the same wall floats without ion loss. For a wall of secondary yield $\gamma$ the current balance gives $eV_0=T_{\mathrm{em}}\ln\gamma$. A dip can last only if

$$
C>C_{\mathrm{end}} ,
\tag{3}
$$

where the limit $C_{\mathrm{end}}$ is calculated for the geometry at hand. Table 1 states the resulting selection.

**Table 1.** Selection of the sheath at a floating emitting wall. $V_0$ is the potential of the wall relative to the plasma in the absence of ion loss, $V$ that with ion loss, and $C_{\mathrm{end}}$ the limiting value of $C$ in the given geometry.

| Condition | Sheath | Wall potential |
| --- | --- | --- |
| $V_0>0$ and $C<C_{\mathrm{end}}$ | inverse sheath; a potential dip fills with ions | $V\simeq V_0>0$ |
| $V_0>0$, $C>C_{\mathrm{end}}$, dip present | space-charge-limited sheath if $V<0$; dip in front of a positive wall if $V>0$ | $V(C)$, kinetic solution |
| $V_0>0$, $C>C_{\mathrm{end}}$, inverse state also possible | bistable: the history of the wall selects the branch | $V(C)$ or $V_0$ |
| $V_0\le0$ (weak emission) | $C$ is not defined; the wall is not above the plasma even without ion loss | – |

The derivation assumes $\nu_{\mathrm{i}} L/c_{\mathrm{s}}\gtrsim1$ (1.5–6 here). When collisions are rare, the supply is limited by capture itself. In the opposite limit the drift slows as $\nu_{\mathrm{i}}$ increases. We write $K=(\nu_{\mathrm{i}} L/c_{\mathrm{s}})^2$. The rate $\nu_{\mathrm{loss}}$ acts on energetically bound ions in the secondary-emission simulations, on ions inside the dip in the radial model and on the trapped population crossing an edge in the finite geometries.

### 2.1. Plane

Let the ions be cold and of uniform density $n$, with loss for $x<D$ and uniform return for $x>D$. Friction balances the electric force, and continuity determines the flux $\Gamma$,

$$
m_{\mathrm{i}}\nu_{\mathrm{i}}\Gamma=-ne\frac{\mathrm{d}\phi}{\mathrm{d}x},\quad
\Gamma=\begin{cases}-\nu_{\mathrm{loss}} n x, & \!x\le D\\[2pt] -\nu_{\mathrm{loss}} n D\,\dfrac{L-x}{L-D}, & \!x>D .\end{cases}
\tag{4}
$$

The dip extends from the wall to the first return to the wall potential at $x=D$. The barrier that returns the surplus of the emission has the same height with and without a dip, so that the bottom of the dip lies $V_0$ below the wall. With $y=x/L$ and $d=D/L$, integration gives

$$
\frac{\phi-V_{\mathrm{w}}}{V_0}=
\begin{cases}
-1+\dfrac{C}{2}\,y^2, & y\le d\\[8pt]
-1+C\left[\dfrac{d}{2}-\dfrac{d\,(1-y)^2}{2(1-d)}\right], & y>d .
\end{cases}
\tag{5}
$$

This solution holds outside the thin layer of emitted electrons, whose outer side is $y=0$. The dip ends where $\phi=V_{\mathrm{w}}$, at

$$
d^2=\frac{2}{C},
\tag{6}
$$

which lies inside the gap only for $C>2$. The wall is at the mean potential of the outer half of the gap when

$$
20d^2-16d+1=0,\qquad d=\frac{4+\sqrt{11}}{10},
\tag{7}
$$

that is, at

$$
C=\frac{200}{(4+\sqrt{11})^2}=3.736 .
\tag{8}
$$

For $2<C<3.736$ a dip exists in front of a wall that still floats above the plasma. The first limit does not depend on where beyond the dip the lost ions are returned. The second depends on it and on the region used as reference for the plasma (table 2).

**Table 2.** Dependence of the planar limits on the region over which the plasma potential is read. The existence limit $C=2$ is common to all rows.

| Reference region for $\bar{\phi}_{\mathrm{pl}}$ | $a$ | $D/L$ at $V=0$ | $C$ at $V=0$ |
| --- | --- | --- | --- |
| Symmetry plane | 1 | 1.000 | 2.000 |
| Outer quarter | 0.75 | 0.864 | 2.681 |
| Outer half (used here) | 0.5 | 0.732 | 3.736 |
| Whole gap | 0 | 0.500 | 8.000 |

### 2.2. Curvature and lateral loss

For cylindrical and spherical collectors, radial convergence changes the momentum flux. We continue the steady kinetic solution until $D/L=0.90$, the operational limit for distinguishing a dip from the reservoir. For a strip or disc, the lower neighbouring conductor tilts the well. Iterating Poisson's equation with collisional ion trajectories gives the outflow across the edge and hence $\nu_{\mathrm{loss}}$ without a prescribed escape length.

## 3. Computational models and verification protocol

**Table 3.** Physical and numerical parameters of the particle simulations in the five geometries. Lengths and times of the radial code are normalised to $\lambda_{\mathrm{D}}$ and $\omega_{\mathrm{pe}}^{-1}$ of the reservoir plasma. The plane was also run in the radial code (plane I of table 5: $T_{\mathrm{em}}/T_{\mathrm{e}}=0.15$, 39 999 ions, otherwise as the cylinder).

|  | Plane (A1–A10) | Cylinder J | Sphere K | Strip | Disc |
| --- | --- | --- | --- | --- | --- |
| *Plasma and emission* |  |  |  |  |  |
| Plasma density $n_0$ | $3.5\times10^{14} \mathrm{m^{-3}}$ | 1 | 1 | $3.5\times10^{14} \mathrm{m^{-3}}$ | $3.5\times10^{14} \mathrm{m^{-3}}$ |
| Electron temperature $T_{\mathrm{e}}$ | 20 eV | 1 | 1 | 20 eV | 20 eV |
| Debye length $\lambda_{\mathrm{D}}$ | 1.78 mm | 1 | 1 | 1.78 mm | 1.78 mm |
| Ion species | H$^+$ | H$^+$ | H$^+$ | H$^+$ | H$^+$ |
| Ion temperature $T_{\mathrm{i}}/T_{\mathrm{e}}$ | 0.005 | 0.01 | 0.01 | 0.005 | 0.005 |
| Emitted temperature $T_{\mathrm{em}}/T_{\mathrm{e}}$ | 0.075–0.20 | 0.15 | 0.25 | 0.125 | 0.125 |
| Emission | yield 1.4–2.2 | constant flux$^{a}$ | constant flux$^{a}$ | yield 2 | yield 2 |
| *Gas, geometry and ion loss* |  |  |  |  |  |
| Ion collisions $\nu_{\mathrm{i}} L/c_{\mathrm{s}}$ | 1.5 (A8: 3.0) | 3.5 | 3.5 | 6.0 | 6.0 |
| Gap $L$ | 50 mm | $30\,\lambda_{\mathrm{D}}$ | $30\,\lambda_{\mathrm{D}}$ | 50 mm | 50 mm |
| Wall dimension | – | $R=7\,\lambda_{\mathrm{D}}$ | $R=7\,\lambda_{\mathrm{D}}$ | half width 5 mm | radius 5; 4 mm |
| Neighbouring conductor | none | none | none | $-0.5$ to $-40$ V$^{b}$ | $-40$; $-55$ V$^{b}$ |
| Outer boundary | symmetry plane | reservoir | reservoir | symmetry plane | symmetry plane |
| Loss of trapped ions | $\nu_{\mathrm{loss}}/\nu_{\mathrm{i}}=0.08$–$0.70$ | $-7$% per stage | $-7$% per stage | lateral outflow | lateral outflow |
| *Numerics* |  |  |  |  |  |
| Cell size | 62.5 $\mu$m$^{c}$ | $0.05\,\lambda_{\mathrm{D}}$ (wall) | $0.05\,\lambda_{\mathrm{D}}$ (wall) | 125 $\mu$m | 125 $\mu$m |
| Time step | 5 ps$^{c}$ | $0.05\,\omega_{\mathrm{pe}}^{-1}$ | $0.05\,\omega_{\mathrm{pe}}^{-1}$ | 8 ps | 8 ps |
| Number of ions | 120 per cell$^{c}$ | 79 999 | 142 723 | 64 per cell | 64 per cell$^{d}$ |
| Simulated time | 12 $\mu$s | 3000–5000 per stage$^{e}$ | 3000–5000 per stage$^{e}$ | 5–7 $\mu$s | 4–5 $\mu$s |
| Averaging window | 6–12 $\mu$s | 2nd half of stage | 2nd half of stage | last 1–2 $\mu$s | last 1–2 $\mu$s |
| Random seeds | 1701–1710 | $1740+i$ (stage $i$) | $1780+i$ (stage $i$) | 11, 41–44 | 31–33 |

$^{a}$ $n_0(T_{\mathrm{e}}/m_{\mathrm{e}})^{1/2}$. $^{b}$ Potential relative to the emitter; exposed width 1.5 mm. $^{c}$ A6 and A9: 83.3 $\mu$m, 6.67 ps, 160 per cell. $^{d}$ At half the disc radius. $^{e}$ First stage 6000.

Table 3 specifies the particle-in-cell (PIC) calculations. The radial solver conserves angular momentum between collisions and iterates the electrostatic field at zero wall current, with a target rms change of $2\times10^{-4}\,T_{\mathrm{e}}/e$. On the plane we evolve the Vlasov–Poisson equations in time so that the emitted electron stream can excite ion waves. For the radial descents a dip must satisfy $D/L<0.90$ for more than half the averaging window.

We fixed the forecasts and tolerances before the corresponding particle runs and recorded their SHA-256 fingerprints. Each test listed in table 10 retains its original score. A separate implementation by Codex used the written specification without access to the first code or sealed predictions. The written specification and accompanying rule summary disclosed the first disc result (P4) and the strip open and closed voltages (P5), making those two comparisons partly blind while P1–P3 and the second curved-wall campaign (P2v2, P3v2) were fully blind.

## 4. Results

### 4.1. Plane and self-excited ion waves

![Figure 2. phase diagram](figures/fig2_phase_diagram.png)

**Figure 2.** (a) Wall potential scaled by $V_0=T_{\mathrm{em}}\ln\gamma/e$. The solid black curve is the outer-half average of equation (5) with sign reversed. Shading refers to that model. The dashed line continues the inverse solution. Bars give temporal standard deviations. The two Codex seeds at each of A4 and A9 nearly coincide. (b), (c) Kinetic limits and descending loss brackets at individual curvatures. Blue and green strips show the predicted inverse and dip-accessible regions at each sampled wall. The short black mark at zero curvature denotes the analytical limit 2. Plane I is intermittent, and its symbols show the last majority-dip stage and the next stage.

**Table 4.** Ten planar settings: forecast of the time-dependent kinetic solver, particle simulation and closed form, equation (5). The standard deviation in time over the averaging window is given in brackets. The tolerance on $V$ is the larger of 0.4 V and 15%; the one value outside it is set in bold.

|  | $T_{\mathrm{em}}$ | $\gamma$ | $\nu_{\mathrm{loss}}/\nu_{\mathrm{i}}$ | $\nu_{\mathrm{i}} L/c_{\mathrm{s}}$ | $C$ | Kinetic solver | Particle simulation | Closed form |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
|  | [eV] |  |  |  |  | $V$ [V] | $V$ [V] | $V$ [V] |
| A1 | 1.5 | 2.0 | 0.50 | 1.5 | 21.6 | $-4.87$ | $-4.95$ (0.36) | $-1.97$ |
| A2 | 2.0 | 1.6 | 0.35 | 1.5 | 16.8 | $-2.78$ | $-3.02$ (0.32) | $-1.43$ |
| A3 | 2.0 | 2.2 | 0.25 | 1.5 | 7.1 | $-1.70$ | $-1.71$ (0.63) | $-0.87$ |
| A4 | 3.0 | 1.6 | 0.60 | 1.5 | 19.1 | $-4.55$ | $-4.53$ (0.29) | $-2.42$ |
| A5 | 3.0 | 2.2 | 0.70 | 1.5 | 13.3 | $-5.26$ | $-5.24$ (0.26) | $-2.91$ |
| A6 | 4.0 | 2.0 | 0.50 | 1.5 | 8.1 | $-3.01$ | $-3.15$ (0.22) | $-1.89$ |
| A7 | 1.5 | 1.4 | 0.15 | 1.5 | 13.4 | $-1.55$ | $\mathbf{-2.30}$ (0.38) | $-0.62$ |
| A8 | 3.0 | 1.8 | 0.12 | 3.0 | 12.2 | $-2.51$ | $-2.57$ (0.14) | $-1.99$ |
| A9 | 4.0 | 2.0 | 0.08 | 1.5 | 1.3 | $+3.40$ | $+3.13$ (0.16) | $+2.77$ |
| A10 | 3.0 | 2.2 | 0.15 | 1.5 | 2.9 | $+2.61$ | $+2.37$ (0.16) | $+0.46$ |

The two vertical lines in figure 2(a) separate two physical events. At $C=2$ the dip edge reaches the end of the gap. The wall remains above the mean plasma potential until the area of the profile above $V_{\mathrm{w}}$ in the outer half compensates the area below it. This occurs at $C=3.736$. In the intervening band a positive wall can support a dip. A10 illustrates why the distinction matters. Its wall is positive, but the saved particle record shows no open dip.

At larger $C$ the particle points lie systematically below the friction curve. The emitted electron stream excites ion waves whose mean force increases the potential rise from the minimum. In the planar descent the wave contribution spans 0.043–$0.111\,T_{\mathrm{e}}/e$, compared with 0.010–0.020 on the cylinder and at most 0.005 on the sphere. The steady calculation for plane I met only 1 of 8 stages and was withdrawn. The time-dependent calculation captures the additional rise. In table 4 both models give 10 of 10 signs, but the voltage tolerance is met in 9 of 10 cases by the time-dependent solver and 1 of 10 by the closed form.

All ten simulations started from a uniform plasma. For this start the time-dependent solver also predicted which sheath forms. It gave a dip for A1–A8 and none for A9 and A10, and the particle simulations agreed in 10 of 10 cases. A10 lies above the planar limit, where the criterion alone admits a dip. This selection result applies to the plane and to this start. On curved walls the forecasts of the final branch failed (section 4.3).

### 4.2. Curvature and the loss of the dip

![Figure 3. curved physics](figures/fig3_curved_physics.png)

**Figure 3.** Loss descents on cylinder J and sphere K, read from right to left. (a), (b) Floating potential. (c), (d) Dip width. Filled symbols denote stages with a distinct dip for more than half the averaging window. Open symbols include intermittent stages, with $D/L=1$ assigned when no dip is detected. Dashed lines mark the calculated limits. (e) Signed contributions to the potential rise in separate runs at $K=16$. Each column has its own scale. Red bars indicate cancellation of part of the rise.

**Table 5.** Descents in ion loss at six walls ($L=30\,\lambda_{\mathrm{D}}$). $C_{\mathrm{end}}$ is the limit of the steady kinetic solver; the interval of loss gives the last $C$ at which the potential dip was present and the first at which it was absent. Agreement is quoted as the largest deviation (walls H, B, S) or the rms deviation (J, K) of $V$ in $T_{\mathrm{e}}/e$ and of $D/L$.

| Wall | $K$ | $R/L$ | $T_{\mathrm{em}}/T_{\mathrm{e}}$ | $eV_0/T_{\mathrm{e}}$ | $C_{\mathrm{end}}$ | Dip lost between $C$ | Runs | Agreement with the solver ($V$; $D/L$) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Plane I | 12.25 | – | 0.15 | 0.199 | 2.32 | intermittent below 5.4 | 1 | steady solver: 1 of 8 stages (section 4.1) |
| Cylinder H | 12.25 | 0.10 | 0.25 | 0.252 | 7.0 | 8.33 and 7.74 | 2 | 0.01; 0.015 (3 stages) |
| Cylinder J | 12.25 | 0.233 | 0.15 | 0.155 | 4.24 | 8.08 and 7.52 | 1 | rms 0.010; 0.037 (14 of 15 stages) |
| Sphere B | 9 | 0.33 | 0.20 | 0.193 | 7.2 | 8.28 and 7.70 | 2 | 0.02; 0.03 (1 stage) |
| Sphere S | 16 | 0.17 | 0.20 | 0.179 | 7.7 | 12.19 and 11.33 | 2 | 0.04; 0.045 (10 stages) |
| Sphere K | 12.25 | 0.233 | 0.25 | 0.242 | 9.55 | 10.83 and 10.07 | 1 | rms 0.011; 0.023 (18 of 18 stages) |

At a given loss rate an inward ion stream accelerates as it converges. Figure 3(e) shows the consequence for the potential. Radial pressure and inertia subtract $0.239$ and $0.368\,T_{\mathrm{e}}/e$ in the two spherical runs. More loss is then required to sustain a given rise. The friction law meets the voltage and width tolerances together at only 4 of 15 cylindrical stages and none of 18 spherical stages.

Read from right to left, the kinetic curves in figure 3(a)–(d) show the dip widening as the wall potential rises. The voltage can cross zero while the minimum is still distinct from the reservoir. For sphere K, 18 of 18 scored stages meet both tolerances, with rms errors of $0.011\,T_{\mathrm{e}}/e$ and 0.023 in $D/L$. Cylinder J meets 14 of 15, with errors of $0.010\,T_{\mathrm{e}}/e$ and 0.037.

The separation of the open circles from the blue limits in figure 2(b),(c) measures how early the dip disappears. The predicted limits span 4.2–7.0 on cylinders and 7.2–9.6 on spheres (table 5). No resting dip was found below $0.85\,C_{\mathrm{end}}$ on any of the six walls. Nevertheless, sphere S lost its dip 53% above the limit in both seeds. Cylinder J lost it between $1.77$ and $1.91\,C_{\mathrm{end}}$, missing the prescribed upper bound of $1.8\,C_{\mathrm{end}}$. The combined descent test was inconclusive. These observations support a provisional floor and rule out identification of $C_{\mathrm{end}}$ with the switching point.

### 4.3. Coexistence and sensitivity to preparation

![Figure 4. bistability](figures/fig4_bistability.png)

**Figure 4.** Two preparations of a planar plasma with $\gamma=1.15$, $T_{\mathrm{em}}=5$ eV and $\nu_{\mathrm{loss}}=3\nu_{\mathrm{i}}$. (a) Potential averaged over the final 4 $\mu$s. (b) Wall potential during the full evolution. Shading marks the reference region in (a) and averaging window in (b). The initial density perturbations were 1% for the dip and 10% for the inverse preparation.

**Table 6.** Bistability. Final wall potential $V$ from a start with a potential dip and from a start in the inverse state. Plane: noise-free solver, $T_{\mathrm{em}}=5$ eV, $\nu_{\mathrm{loss}}=3\nu_{\mathrm{i}}$, 8 $\mu$s. Sphere: particle simulations, $K=16$, $R/L=0.17$, $T_{\mathrm{em}}/T_{\mathrm{e}}=0.2$.

| Setting | Start with dip | Inverse start |
| --- | --- | --- |
| Plane, $\gamma=1.20$ | not run | $+1.08$ V$^{a}$ |
| Plane, $\gamma=1.15$ | $-10.76$ V | $+0.81$ V$^{a}$ |
| Plane, $\gamma=1.10$ | $-10.26$ V | $+0.54$ V$^{b}$ |
| Sphere, $C=18.6$ | $-0.072\,T_{\mathrm{e}}/e$ | $+0.18\,T_{\mathrm{e}}/e$ |
| Sphere, $C=13.0$ | $-0.008\,T_{\mathrm{e}}/e$ | $+0.18\,T_{\mathrm{e}}/e$ |

$^{a}$ After an initial ion density ripple of 10%. $^{b}$ After a ripple of 1%; a ripple of 10% leads to $-10.26$ V.

Once the extended dip fills, the sink acting on bound ions has little population to remove. An inverse sheath can therefore persist even where a prepared dip sustains a large loss flux. Figure 4 shows this feedback at $\gamma=1.15$. The two solutions approach $-10.76$ and $+0.81$ V without particle noise. The separation persists throughout the final averaging interval.

These pairs were identified retrospectively. Two incorrectly prepared starts led to refutation of the first noise-free forecast. The second was inconclusive. At $\gamma=1.10$ an initial density ripple of 1% leaves the inverse state intact, whereas 10% leads to the negative branch. The spherical pairs in table 6 establish the same sensitivity to history. Forecasts of the final branch after a loop, a fine descent and release from a solver state were all refuted.

### 4.4. Lateral escape at strips and discs

![Figure 5. finite electrodes](figures/fig5_finite_electrodes.png)

**Figure 5.** (a) Open and reflecting ion boundaries for the strip and disc. The strip continuations start at $t=0$. Diamonds mark independent strip means over the indicated windows on the second code's clock. (b) Strip means, full sampled voltage ranges and lateral loss over the windows in table 8. Shading identifies sampled biases. The inset compares the 4 mm disc forecast (square), particle result (circle) and second code (diamond). (c) Strip histories and final averaging interval. (d) Mean potential over 3–5 $\mu$s. The heavy contour marks $\phi=V_{\mathrm{w}}$. At $x=0$ the strip ends at $y=5$ mm and the bias varies linearly across the grey joint to $y=6$ mm.

**Table 7.** Lateral escape of trapped ions. Upper part: the same emitter with its lateral ion exit open and closed. Lower part: forecast and simulation of a disc not simulated before; brackets give the forecast with a second set of ion orbits and with half the cell size.

| $\Delta V=40$ V | Exit open | Exit closed |
| --- | --- | --- |
| Strip, half width 5 mm: $V$ [V] | $-14.5$ | $-0.3$ |
| Strip: depth of the axial well [V] | 0.96 | 1.84 |
| Disc, radius 5 mm: $V$ [V] | $-31.5$ | $-1.0$ |
| Disc, 4 mm, $\Delta V=55$ V | Solver | Simulation |
| $V$ [V] | $-44.47$ | $-44.77$ |
|  | ($-44.36$, $-44.78$) |  |
| Lateral loss rate $/\nu_{\mathrm{i}}$ | 2.09 (2.08, 2.17) | 2.13 |

The field in figure 5(d) provides an escape path that a normal profile alone cannot reveal. At $y=0$ the mean potential has a minimum of $-0.72$ V relative to the strip at $x=0.75$ mm. At this height the potential falls towards the neighbour as $y$ increases. An ion confined in the normal direction can follow this lateral gradient out of the well. Reflecting ions at the edge interrupts the flux while retaining the bias.

In figure 5(a) the matched strip runs share the initial state and seed. Closure raises the wall from $-14.5$ to $-0.3$ V. The axial well actually deepens from 0.96 to 1.84 V, measured from its lower rim. The independent code gives 0.94 and 2.61 V. The intervention removes the large voltage drop to the plasma while leaving local confinement intact. Two finer forecasts of the final state failed. The disc rises from $-31.5$ to $-1.0$ V with different seeds for the two paths and incomplete relaxation of the closed case (table 7). With the exit closed, neither emitter reached a settled inverse state within the simulated time. Both walls rose to about the plasma potential, below $V_0\simeq+1.7$ V.

Transferring a strip escape length to a disc predicted $0.50$–$0.67\,\nu_{\mathrm{i}}$ instead of $1.16\,\nu_{\mathrm{i}}$. The disc confines ions predominantly in an annulus, shortening the escape path. For a new disc of radius 4 mm at 55 V, the self-consistent calculation predicted $-44.47$ V and $2.09\,\nu_{\mathrm{i}}$. The particle calculation gave $-44.77$ V and $2.13\,\nu_{\mathrm{i}}$, and the independent calculation gave $-44.81$ V and $2.26\,\nu_{\mathrm{i}}$ (inset, figure 5b). This comparison tests the open disc alone.

### 4.5. Oscillations during the strip transition

**Table 8.** Strip of 10 mm width beside a neighbour lower by $\Delta V$. Averages over 5–7 $\mu$s (last row 3–5 $\mu$s). $x_{\mathrm{r}}$ is the distance at which the mean axial potential is back at the wall value.

| $\Delta V$ [V] | $V$ [V] | Time with $V>0$ | $\nu_{\mathrm{loss}}/\nu_{\mathrm{i}}$ | $x_{\mathrm{r}}$ [mm] |
| --- | --- | --- | --- | --- |
| 0.5 | $-0.07$ | 70% | 0.000 | 25 |
| 3 | $-2.94$ | 25% | 0.027 | 12 |
| 6 | $-5.11$ | 0 | 0.047 | 8 |
| 10 | $-8.28$ | 0 | 0.059 | 9 |
| 40 | $-14.5$ | 0 | 0.23 | 4 |

Increasing the bias steepens the lateral gradient. In figure 5(b) the loss per trapped ion increases while the mean wall potential falls. Averages obscure the behaviour at 3 V. The trace in panel (c) repeatedly crosses the plasma potential and spends 25% of the last 2 $\mu$s above it (table 8). The proposed switch between 0.5 and 3 V was therefore inconclusive.

At 6 and 10 V the wall stays negative over the observation window as ions accumulate and drain away. Only 10 V was forecast. Its mean is $-8.28$ V and no half-microsecond average exceeds zero. The loss of $0.0588\,\nu_{\mathrm{i}}$ falls below the estimated $0.09$–$0.13\,\nu_{\mathrm{i}}$. The 6–10 V range describes one strip and one seed per bias over 7 $\mu$s.

### 4.6. Independent kinetic verification

**Table 9.** Verification by a second, separately written particle code. Radial tests required a dip during more than half the observation interval for each seed. First campaign: five of seven points within tolerance. The second campaign met all four tests on new walls. $V$ in volts for plane, strip and disc and in $T_{\mathrm{e}}/e$ for cylinder and sphere; two values belong to two random seeds.

| Point | Quantity | Tolerance | Forecast | Second code | Within |
| --- | --- | --- | --- | --- | --- |
| *First campaign* |  |  |  |  |  |
| P1a, plane (A4) | $V$ | $\pm0.6825$ | $-4.55$ | $-4.53$, $-4.55$ | yes |
| P1b, plane (A9) | $V$ | $\pm0.51$ | $+3.40$ | $+3.15$, $+3.19$ | yes |
| P2, cylinder J, $C=8.7$ | $V$; $D/L$ | $\pm0.04$; $\pm0.06$ | $-0.0492$; 0.661 | $-0.079$, $-0.090$; 0.519, 0.594 | no |
| P3, sphere K, $C=16.7$ | $V$; $D/L$ | $\pm0.04$; $\pm0.06$ | $-0.0552$; 0.748 | $-0.156$, $-0.154$; 0.749, 0.750 | no |
| P4, disc 4 mm, 55 V | $V$; $\nu_{\mathrm{loss}}/\nu_{\mathrm{i}}$ | $\pm4$; $\pm15\%$ | $-44.47$; 2.09 | $-44.81$; 2.26 | yes |
| P5a, strip, exit open | $V$ | $<-8$, dip kept | negative | $-14.16$ | yes |
| P5b, strip, exit closed | $V$ | $>-3$ | near zero | $-0.35$ | yes |
| *Second campaign* |  |  |  |  |  |
| P2v2, cylinder, $R=6\,\lambda_{\mathrm{D}}$ | $V$; $D/L$ | $\pm0.04$; $\pm0.06$ | $-0.1737$; 0.577 | $-0.1788$, $-0.1764$; 0.546, 0.560 | yes |
| P3v2, sphere, $R=8\,\lambda_{\mathrm{D}}$ | $V$; $D/L$ | $\pm0.04$; $\pm0.06$ | $-0.1713$; 0.588 | $-0.1695$, $-0.1693$; 0.580, 0.582 | yes |

![Figure 6. cross code](figures/fig6_cross_code.png)

**Figure 6.** Sealed radial profiles and independent particle calculations with 80 000 ions. (a) Cylinder at $C=15.5$. (b) Sphere at $C=22.4$. Symbols show the wall and every sixteenth interior point for each seed. Shading marks the volume-weighted reference region. (c), (d) Particle potential minus interpolated solver potential. The quoted errors apply at the wall. The largest deviations near the reservoir occur within $0.3\,\lambda_{\mathrm{D}}$ of the boundary.

Campaign 1 met 5/7 forecasts in three of five geometries (table 9). The independent planar values reproduce both signs in figure 2(a). The strip moved from $-14.16$ to $-0.35$ V. Both curved tests failed. Cylinder J missed the voltage by 0.030 and $0.041\,T_{\mathrm{e}}/e$ and the width by 0.142 and 0.067 against a tolerance of 0.06. Sphere K missed the voltage by 0.101 and $0.099\,T_{\mathrm{e}}/e$ against $0.04\,T_{\mathrm{e}}/e$.

The first specification allowed two readings of the outer half. Weighting the outer half of the radial interval by volume differs from selecting half the volume. Re-evaluation of saved profiles shifts the sphere voltage by $-0.108\,T_{\mathrm{e}}/e$ and the cylinder voltage by $-0.034\,T_{\mathrm{e}}/e$ with scatter $0.030\,T_{\mathrm{e}}/e$. The cylindrical width is independent of the voltage reference and remains unexplained. The original scores stand.

Campaign 2 fixed the reference at $r\ge R+L/2$. Figure 6 compares the sealed profiles with the second code at two new radii. The curves nearly coincide through the minima. The residual panels resolve both the difference near the dip edge and a narrow reservoir feature. All four runs passed (4/4). The wall errors were 0.0051 and $0.0027\,T_{\mathrm{e}}/e$ on the cylinder and 0.0017 and $0.0019\,T_{\mathrm{e}}/e$ on the sphere. The respective width errors were 0.031 and 0.017, and 0.008 and 0.006.

After the first campaign was scored, Codex, which also wrote the second code, audited the comparison and its consistency. This was not an external review, and it excluded source code and literature. Confirmation extends to the blind planar points P1a and P1b and the partly blind strip voltage intervention (P5) and disc point (P4). The new radial states are independently reproduced but were not part of this audit. Neither radial test measures the floor.

## 5. Comparison with published studies

The planar filling result of Campanell and Umansky [2, 3] follows at $C=0$ for positive $V_0$. An equipotential surrounding wall [4] also blocks steady lateral escape, but the combined collector can have insufficient emission for positive $V_0$. Previous trapped-ion balances [10, 8, 11] describe capture from the gas. Here friction limits resupply. The current through a biased cathode [5] and hysteresis in a filament discharge [9] involve different electrical boundary conditions. The gradual probe transition of Jílek *et al* [7] lacks a measured loss rate. For the argon probe [6] no steady state was obtained at the printed ionisation rate. Neither probe provides a quantitative test of the floor.

## 6. Range of validity and open questions

Table 1 distinguishes admissible states from the path by which a wall reaches them. The model assumes an unmagnetised plasma, $T_{\mathrm{i}}\ll T_{\mathrm{e}}$, constant collision frequency and either constant emission or emission proportional to incident flux. For $V_0\le0$ the ratio is undefined. No separate classifier was tested there. The planar forecasts become unreliable below $eV_0\simeq0.03\,T_{\mathrm{e}}$. Waves alone can sustain a negative wall at $T_{\mathrm{em}}/T_{\mathrm{e}}=0.05$ and near yield 1.2 for $T_{\mathrm{em}}/T_{\mathrm{e}}=0.125$. Such states lie outside the friction criterion.

The radial calculations prescribe loss. Only the finite emitters resolve the exit, with one seed per configuration. Finite records leave the branch lifetimes, the upper boundary of coexistence and the long-time stability of the strip unresolved.

For the curved walls, forecast states at large $C$ had been iterated only to $(1$–$2)\times10^{-3}\,T_{\mathrm{e}}/e$. When they were solved again to the strict tolerance, $V$ changed by at most $0.02\,T_{\mathrm{e}}/e$ and the rms errors became 0.008–$0.010\,T_{\mathrm{e}}/e$ for the sphere, with 18 of 18 stages, and 0.014–$0.015\,T_{\mathrm{e}}/e$ for the cylinder, with 13–14 of 15; the limit of sphere K rises from 9.55 to at most 10.3.

## 7. Conclusion

The limiting ion balance separates the onset of a potential dip from the reversal of the wall voltage. In the planar friction model the first occurs at $C=2$ and the second at $C=3.736$. Ion waves determine much of the additional planar voltage drop. Radial convergence instead raises the loss required to maintain the dip. At a finite emitter the neighbouring conductor controls that loss through the lateral field. The resulting criterion restricts the accessible sheaths, while the coexisting solutions show why a forecast of the final branch requires information about the preparation. For a plane started from a uniform plasma the outcome was predicted in 10 of 10 cases.

## Acknowledgments

The author defined the research scope, physical objectives, and verification standards (forecasts locked with SHA-256 fingerprints before execution, causal knock-out controls, adversarial auditing, and independent second-code replication), directed the research program, provided primary literature, and decided on major modeling and manuscript revisions. Under the author's direction, AI research and coding agents (Claude Code, Codex, and Antigravity) executed the literature retrieval, analytical calculations, solver implementation, particle simulations, independent second-code verification, figure generation, and manuscript drafting. The author takes full responsibility for the scientific content and integrity of the work.

## Data availability

Configurations, random seeds, forecasts with their fingerprints, solver and simulation outputs and the scripts that produce all figures are kept in the project repository and will be made available with the publication.

## Note on sources

References [1] and [10] are cited after [3] and [8], respectively, and [9] after its abstract. The remaining works were consulted directly, [3], [4], [5] and [11] in the versions deposited with OSTI and [8] as arXiv:1911.06424.

## References

[1] Hobbs G D and Wesson J A 1967 Heat flow through a Langmuir sheath in the presence of electron emission *Plasma Phys.* **9** 85–87. <https://doi.org/10.1088/0032-1028/9/1/410>

[2] Campanell M D and Umansky M V 2016 Strongly emitting surfaces unable to float below plasma potential *Phys. Rev. Lett.* **116** 085003. <https://doi.org/10.1103/PhysRevLett.116.085003>

[3] Johnson G R and Campanell M D 2019 Analysis of the transition time between the space-charge-limited and inverse regimes *Plasma Phys. Rep.* **45** 69–85. <https://doi.org/10.1134/S1063780X19010033>

[4] Johnson G R and Campanell M D 2021 Effects of emitting surfaces and trapped ions on the sheath physics and current flow in multidimensional plasma systems *Plasma Sources Sci. Technol.* **30** 015003. <https://doi.org/10.1088/1361-6595/abcc7b>

[5] Idema Z L and Campanell M D 2026 Theory of the thermionic current beyond the traditional space charge limit enabled by trapped ions in the virtual cathode *Phys. Plasmas* **33** 070901. <https://doi.org/10.1063/5.0335982>

[6] Morales Crespo R, Muñoz Serrano E and Simón Lora M 2026 Transition from the space-charge-limited regime to the inverse sheath regime in a thermionic emissive probe *Plasma* **9** 29. <https://doi.org/10.3390/plasma9030029>

[7] Jílek Z, Čaloud J, Zikán P, Obrusník A and Trunec D 2022 PIC/MC calculation of current–voltage characteristic of emissive probe *Plasma Sources Sci. Technol.* **31** 035014. <https://doi.org/10.1088/1361-6595/ac3342>

[8] Baalrud S D, Scheiner B, Yee B T, Hopkins M M and Barnat E 2020 Interaction of biased electrodes and plasmas: sheaths, double layers, and fireballs *Plasma Sources Sci. Technol.* **29** 053001. <https://doi.org/10.1088/1361-6595/ab8177>

[9] Sengupta M and Campanell M 2025 Sheath transitions in a cylindrical filament discharge: axisymmetric 1D3V PIC-MCC simulations *J. Appl. Phys.* **137** 173304. <https://doi.org/10.1063/5.0253368>

[10] Forest C and Hershkowitz N 1986 Steady-state ion pumping of a potential dip near an electron collecting anode *J. Appl. Phys.* **60** 1295–1299. <https://doi.org/10.1063/1.337299>

[11] Kraus B F and Raitses Y 2018 Floating potential of emitting surfaces in plasmas with respect to the space potential *Phys. Plasmas* **25** 030701. <https://doi.org/10.1063/1.5018335>

## Appendix. Pre-registered forecast record

The planar test required at least 9 of 10 signs and 8 of 10 voltages within tolerance. The descent test required simultaneous agreement within $0.04\,T_{\mathrm{e}}/e$ and 0.06 in $D/L$ at a minimum of 80% of qualifying stages after the first. Its other criteria were absence of a resting dip below $0.85\,C_{\mathrm{end}}$ and survival down to $1.8\,C_{\mathrm{end}}$. The independent comparisons retain their original scores in table 9.

The independent seeds were 1801 and 1802 for each plane, 1821 and 1822 for J, 1831 and 1832 for K, 1841 for the disc and 1851 for both strip runs. The second campaign used 1921 and 1922 for the cylinder and 1931 and 1932 for the sphere. The specification disclosed the first strip and disc results. The disc loss tolerance was $0.3135\,\nu_{\mathrm{i}}$.

**Table 10.** Record of the forecasts of the final stage of the work and of the three earlier tests of the friction law, all fixed before the corresponding simulations, with their outcome under the criteria set in advance. Earlier stages produced about 60 further forecast files, some of them refuted, which are not listed.

| Subject | Forecast | Outcome |
| --- | --- | --- |
| Friction law, curved walls | thresholds from friction alone (three tests) | missed in all three; law abandoned |
| Sphere, sudden steps | states at $C=18.6$, 13.0 and 7.5 | missed: 2 of 3 states; the dip at 13.0 was lost after the loss was halved at once |
| Sphere, small steps | state at $C=13$ reached in small steps | met: $V=-0.034$, $-0.027$, $-0.008\,T_{\mathrm{e}}/e$ |
| Branch, four walls, loop | final state after a closed path in $C$ | refuted: 9 of 16 states |
| Branch, four times the ions | spontaneous transitions are caused by particle noise | not decided: 2 states kept, 2 left |
| Branch, four walls, fine steps | final state after a descent | refuted: 4 of 9 states |
| Branch, start from the solver | solver states persist after release | refuted: 1 of 8 states kept |
| End of the dip, three walls | dip lost within $-10$ to $+25\%$ of $C_{\mathrm{end}}$ | met by its rule: 2 of 3 walls (H, B) |
| End, repeated with new seeds | the same | H ($+15\%$) and B ($+11\%$) repeated; S without a dip at the start, void |
| End, sphere S, two seeds | the same | missed: dip lost 53% above $C_{\mathrm{end}}$ in both |
| Plane I, cylinder J, sphere K | $V$ and $D/L$ along the descent; floor; end below $1.8\,C_{\mathrm{end}}$ | K: all met. J: all but the end (1.77–1.91). I: steady solver fails. As a whole not decided |
| Plane A1–A10 | sign and value of $V$ | met: 10 of 10 signs, 9 of 10 values |
| Strip, exit closed | $V$ rises to the plasma potential | met; two finer criteria on the final state missed |
| Disc, exit closed | the same; loss from an effective length | rise met; loss 1.16 against 0.50–0.67, refuted |
| Disc, 4 mm, 55 V | $V$, loss rate, dip on the axis | met |
| Strip, $\Delta V=0.5$ and 3 V | dip lost at 0.5 V, kept at 3 V | not decided: met at 0.5 V, missed at 3 V |
| Strip, $\Delta V=10$ V | wall stays below the plasma | met; loss 0.0588 against 0.09–0.13 |
| Plane, 5 eV, noise-free | persistence of the inverse state (two tests) | refuted (starts wrongly prepared); not decided |
| Argon probe, printed ionisation rate | ion density more than triples and no steady state is reached (two starts) | met for both starts |
| Campaign 1 | seven points | 5/7 passed (table 9) |
| Campaign 2 | two walls, two seeds each | 4/4 passed (table 9) |
