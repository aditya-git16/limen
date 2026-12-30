# limen

Which sheath forms at a strongly electron-emitting surface in a plasma: space-charge-limited (SCL) or inverse?

This repository holds the solution to [PC-001760](https://openrsi.foundation/openrsi-physics/commons/p/PC-001760/) of the OpenRSI Physics Commons, with the code and data behind it.

A selection criterion for strongly emitting walls, tested in five geometries, with the planar outcome predicted in 10 of 10 cases.

**Read it here: [submission/PC001760_SUBMISSION.pdf](submission/PC001760_SUBMISSION.pdf)** (also as [Markdown](submission/PC001760_SUBMISSION.md))

## Result

For a floating wall that would sit above the plasma if no ions were lost ($V_0>0$), a potential dip can last only if

$$C=\frac{\nu_{\rm loss}\,\nu_{\rm i}\,L^2}{c_{\rm s}^2\,(eV_0/T_{\rm e})}>C_{\rm end}.$$

- **Below $C_{\rm end}$** trapped ions fill the dip and the sheath is inverse.
- **Above it** a dip can last. An inverse state can exist at the same settings, and the history of the wall decides between them.
- **Plane:** $C_{\rm end}=2$, and the wall lies below the plasma above $C=3.736$ (closed form). Started from a uniform plasma, a time-dependent kinetic solver predicted which sheath forms in 10 of 10 particle runs, and the wall voltage in 9 of 10.
- **Curved walls:** 4.2 to 7.0 for the cylinders and 7.2 to 9.6 for the spheres studied (kinetic solver).
- **Strips and discs:** the ion loss follows from the sideways field of the neighbouring conductor.

A separately written particle code met 5 of 7 forecasts in its first campaign, missing both curved walls, and 4 of 4 runs on new curved walls in its second.

**Limits.** The criterion holds where friction limits the ion supply ($\nu_{\rm i}L/c_{\rm s}$ of about 1 or more; 1.5 to 6 tested). Above the limit, which sheath appears has been predicted only for a plane started from a uniform plasma. On curved walls such forecasts failed, and for strips the test was undecided. With the ion exit closed, strip and disc rose to about the plasma potential but did not settle in an inverse state. The result is therefore partial. Dips were lost at 1.05 to 1.91 times the calculated limit on the curved walls. All tests are simulations; there is no comparison with a dedicated experiment.

## Method

1. A balance between ion supply and ion loss in the largest possible dip gives $C$.
2. Kinetic solvers give the limit and the wall potential for planes, cylinders, spheres, strips and discs.
3. Forecasts were fixed by SHA-256 fingerprint before the particle runs and scored once. Table 10 of the solution lists the forecasts of the final stage with their misses; about 60 forecast files from earlier stages, some of them refuted, are not listed.
4. A second code, written by another AI agent (Codex) from a written specification, repeated points in all five shapes. There has been no external review yet.

## Contents

| Path | What it is |
|---|---|
| `submission/` | the solution (PDF, LaTeX, Markdown), its figures and the script that draws them |
| `reproduce/` | solvers, particle codes, forecasts, scores and the data behind the figures; see [its README](reproduce/README.md) |
| `log.md` | work log: what was tried, what failed, what held |
| `trace/` | redacted `pc-trace/1` AI trajectory (`session.jsonl`, `manifest.json`) spanning 2026-12-22 to 2026-12-28 |
| `sim/`, `work/src/` | first 1D and 2D particle codes and tests |

## Reproduce

Python 3 with NumPy and Matplotlib, and a LaTeX installation:

```sh
ROOT="$PWD/reproduce" python submission/figures/figs.py   # redraws all six figures from saved data
python reproduce/check_locks.py                           # checks the forecasts against their fingerprints
```

## Sources

The full list with DOIs is in the [reference section](submission/PC001760_SUBMISSION.md#references). Works that were cited without opening the original are named there under "Note on sources".

## Author

Aditya Anand, Indian Institute of Technology Delhi. The use of AI agents is described in the Acknowledgments of the solution.
