# Code and data

The folder names are those of the working project, so the scripts and the fingerprints still fit.

| Path (below `work/sprint_017_full_solution/`) | Content | In the solution |
|---|---|---|
| `s7_plane/` | ten planar forecasts, time-dependent kinetic solver (`solver/`), particle code (`pic/`) | Table 4 |
| `s1_radial/` | steady solver for cylinder and sphere (`rks.py`, `gum.py`, `flightr.c`), particle code (`pic/`), scores | Table 5, Figure 3 |
| `s3_noisefree/` | two resting states without particle noise | Table 6, Figure 4 |
| `s2_strip/`, `s5_disc/` | 2D particle runs for strip and disc | Tables 7 and 8, Figure 5 |
| `s6_solver/` | steady solver for strip and disc | Table 7 |
| `s6_morales/` | argon probe at the printed ionisation rate | Section 5 |
| `rule/`, `packet/`, `attack/` | the rule as fixed, the specifications for the second code with the sealed forecasts, the comparison with a friction-only rival | Section 4.6 |
| `LOCKS.log` | time and SHA-256 fingerprint of the forecast files of the final stage | Table 10 |

`verify/018_codex_unified_rule/` and `verify/019_codex_radial_v2/` hold the second code, its raw logs and its scores (Table 9). `work/sprint_016_complete_solution/` holds one earlier strip run used in Figure 5.

In each folder `FORECAST_*.md` was written before the runs, `judge_*.py` scores them and `judge_*.txt` is the score.

## What differs from the working copy

- The name of the local project folder was replaced by `/path/to/limen`. Six locked files are affected, so their fingerprints differ; `check_locks.py` names them. Set the path before running them.
- The `.npz` files keep only the arrays the figures use, with unchanged values. `r40.npz` is complete.
- Compiled programs, particle checkpoints (about 4 GB) and the second code's superseded trial runs are left out. Lines for them in the two `SHA256SUMS` files therefore have no file here. Runs that continue from a checkpoint cannot be restarted from this folder alone.

## Running the solvers

The C files were built with Apple clang on macOS (`-O3 -mcpu=native`); `s6_solver/gions.c` also needs OpenMP. `verify/019_codex_radial_v2/run.sh` builds and runs the second code for the radial walls. Seeds are in the run scripts and in the appendix of the solution.
