"""Blind test, entries 030 and 044. 'judge.py predict' prints the twelve predictions and nothing from the simulations. 'judge.py open' needs that table saved first, then compares.
Compared: wall minus main plasma (mean potential of the outer half). Prediction: mean of the last 2 us. Simulation: mean wall over 11.5 to 14 us, minus the main plasma of its last 0.5 us profile."""
import sys, json; from pathlib import Path
import numpy as np
here = Path(__file__).resolve().parent; sims = here.parent / "003/out"; table = here / "blind_table.json"
def predicted(f, last=2e-6):
    H = np.load(f)["H"]; k = H[:, 0] > H[-1, 0] - last; j = H[k]; h = len(j) // 2; return dict(end=float(H[-1, 0] * 1e6), wall=float(j[:, 1].mean()), drift=float(j[h:, 1].mean() - j[:h, 1].mean()), bad=float((j[:, 7] >= 120).mean()), ratio=float(j[:, 8].mean()))
def simulated(tag, q, start):
    z = np.load(sims / f"{tag}_g1.5_q{q:g}_{start}.npz"); H, x, p = z["H"], z["x"], z["phi"]; T = H[:, 0] * 1e6; w = lambda a, b: H[(T >= a) & (T < b), 1].mean(); m = x > .5 * x[-1]; return dict(wall=float(w(11.5, 14) - p[m].mean()), drift=float(w(11.5, 14) - w(9, 11.5)))
def verdict(a, b, limit): return "not settled" if max(abs(a["drift"]), abs(b["drift"])) >= limit else "agree" if abs(a["wall"] - b["wall"]) < 1 else "differ" if abs(a["wall"] - b["wall"]) > 2 else "between"
if __name__ == "__main__":
    if sys.argv[1] == "test": print("model kA", predicted(here / "kA.npz", 1e-6)); [print("simulation", t, s, simulated(t, 0, s)) for t in ("noleak_t4", "noleak_t1") for s in ("scl", "inv")]; sys.exit()
    keys = [(t, q, s) for t in ("1", "2.5", "4") for q in (".4", "1.2") for s in ("scl", "inv")]; name = lambda t, q, s: f"blind_t{t}_q{q}_{'scl' if s == 'scl' else 'inv45'}.npz"
    if sys.argv[1] == "predict":
        P = {" ".join(k): predicted(here / name(*k)) for k in keys}; assert all(p["end"] > 7.85 for p in P.values()), "a prediction is not finished"; assert not table.exists(), "already recorded"
        for k, p in P.items(): print(f"Tem {k:12s} wall {p['wall']:7.2f} V  drift {p['drift']:+.2f}  unconverged {100 * p['bad']:.0f}%  density ratio {p['ratio']:.2f}")
        json.dump(P, open(table, "w"), indent=1)
    if sys.argv[1] == "open":
        P = json.load(open(table)); hit = 0; same = counted = 0; S = {}
        for k in keys: s = S[k] = simulated(f"trap_t{k[0].replace('.', '')}", float(k[1]), k[2]); p = P[" ".join(k)]; ok = abs(p["wall"] - s["wall"]) < 1 and p["bad"] <= .1; hit += ok; print(f"Tem {' '.join(k):12s} equations {p['wall']:7.2f}  simulation {s['wall']:7.2f}  difference {p['wall'] - s['wall']:+.2f}  sim drift {s['drift']:+.2f}  unconverged {100 * p['bad']:.0f}%  {'hit' if ok else 'MISS'}")
        for t in ("1", "2.5", "4"):
            for q in (".4", "1.2"): a = verdict(*[P[f"{t} {q} {s}"] for s in ("scl", "inv")], .5); b = verdict(*[S[(t, q, s)] for s in ("scl", "inv")], .5); use = b in ("agree", "differ"); counted += use; same += use and a == b; print(f"Tem {t} ratio {q}: starts, equations: {a}; simulation: {b}{'' if use else ' (left out)'}")
        print(f"WALL {hit} of 12 (mark 10) | STARTS {same} of {counted} counted (mark 5 of 6)")
