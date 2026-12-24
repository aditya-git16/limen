"""Judges, after the blind test is recorded: the repeats (entry 051), the leak-rule margin (entry 058) and the 2018 baseline (entry 052). Refuses to run before blind_table.json exists."""
import json
from judge import simulated, verdict, table
assert table.exists(), "record the predictions first"; P = json.load(open(table)); T = (("1", "1"), ("2.5", "25"), ("4", "4")); right = base = 0; vs = vb = n = 0
def pair(tag, q): return [simulated(tag, q, s) for s in ("scl", "inv")]
for t, f in T:
    for q in (.4, 1.2):
        A = {k: pair(f"trap_t{f}{k}", q) for k in ("", "r2", "v05", "v2")}; D = {k: verdict(*a, .5) for k, a in A.items()}; print(f"Tem {t} ratio {q:g}: " + " | ".join(f"{k or 'first'} {a[0]['wall']:.2f} / {a[1]['wall']:.2f} {D[k]}" for k, a in A.items()))
        settled = lambda a: abs(a["drift"]) < .5
        move = [abs(A[k][i]["wall"] - A[""][i]["wall"]) for k in ("v05", "v2") for i in (0, 1) if settled(A[k][i]) and settled(A[""][i])]; print(f"   repeat {'same' if D['r2'] == D[''] else 'CHANGED: inconclusive'}; margin {'PASS' if D['v05'] == D['v2'] == D[''] and all(m < 1 for m in move) else 'FAIL'} (largest move {max(move, default=float('nan')):.2f} V)")
        E = [P[f"{t} {'.4' if q == .4 else '1.2'} {s}"] for s in ("scl", "inv")]; right += sum(e["wall"] * s["wall"] > 0 for e, s in zip(E, A[""])); base += sum(s["wall"] > 0 for s in A[""])
        if D[""] in ("agree", "differ"): n += 1; vs += verdict(*E, .5) == D[""]; vb += D[""] == "agree"
print(f"BASELINE: sign of wall, equations {right} of 12, baseline {base} of 12 | starts, equations {vs} of {n}, baseline {vb} of {n} | equations beat baseline: {right > base and vs >= vb}")
