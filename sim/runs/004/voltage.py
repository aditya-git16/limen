"""Given a measured ion density and ion wall flux: which potential do Poisson, kinetic electrons and a floating wall give? Usage: voltage.py TAG [min ratio] [start]"""
import sys, json, time; from pathlib import Path
import numpy as np
from scipy.linalg import solve_banded
sys.path.insert(0, str(Path(__file__).resolve().parent)); from electrons import electrons, QE, ME, AMU, here
E0, N0 = 8.8541878e-12, 3.5e14
def potential(x, ni, wi, g, tem, te, nue, rule, far, phi, tol=.02, it=600, mix=.3, wref=0., gain=.02):
    """ni at cell centres, mean 1. phi: first guess, main plasma (outer half) near 0. Returns phi, ne, current closure, last change, iterations."""
    N = len(x) - 1; dx = x[1] - x[0]; k = QE * N0 * dx * dx / E0; scale = wi / max(wi, wref); node = lambda y: np.concatenate(([1.5 * y[0] - .5 * y[1]], (y[1:] + y[:-1]) / 2, [y[-1]])); I = node(ni); D = -phi[0]; m = x > .5 * x[-1]; old = None
    for i in range(it):
        _, ne, nc, bal = electrons(x, phi, g, nue, wi, te, tem, rule, far); En = node(ne); M = np.zeros((3, N + 1)); M[1] = -2 - k * En / te; M[0, 1:] = 1; M[2, :-1] = 1; M[1, 0] = 1; M[0, 1] = 0; M[2, N - 1] = 2
        b0 = -k * I; b1 = k * En * (1 - phi / te); b0[0] = -D; b1[0] = 0; y0, y1 = solve_banded((1, 1), M, b0), solve_banded((1, 1), M, b1); al = -y0[m].mean() / y1[m].mean(); new = y0 + al * y1; err = abs(new - phi).max(); phi = phi + mix * (new - phi)
        if err < tol and abs(bal - 1) * scale < .05: break
        if err < 1: D += np.clip(gain * (bal - 1) * scale, -.2, .2)          # too few electrons collected: the wall rises
    return phi, ne * al, bal, err, i + 1
if __name__ == "__main__":
    tag = sys.argv[1]; lo = float(sys.argv[2]) if len(sys.argv) > 2 else 0; who = sys.argv[3] if len(sys.argv) > 3 else "scl"; hi = float(sys.argv[4]) if len(sys.argv) > 4 else 99; mix = float(sys.argv[5]) if len(sys.argv) > 5 else .3; D = json.load(open(here.parent / f"003/out/{tag}.json")); o = D["opt"]; vt = np.sqrt(QE * o["te"] / ME)
    for r in D["runs"]:
        if r["start"] != who or r["ratio"] < lo or r["ratio"] > hi: continue
        z = np.load(here.parent / f"003/out/{tag}_g{r['gamma']:g}_q{r['ratio']:g}_{who}.npz"); x, p, n = z["x"], z["phi"], z["ni"]; ni = (n[1:] + n[:-1]) / 2; k = ni.mean(); m = x > .5 * x[-1]; p = p - p[m].mean(); t = time.time()
        guess = p[0] * .6 * np.exp(-x / 6e-3); guess -= guess[m].mean()                                    # a plain wrong guess, no dip, wall 40% too high
        f, ne, bal, err, it = potential(x, ni / k, r["hit_i"] * vt / k, r["gamma"], o["tem"], o["te"], o["nue"] * vt / .1, int(o.get("rule", 1)), o["far"] * 1e-3, guess, mix=mix, gain=.1)
        print(f"{tag} leak {r['ratio']:<4} wall: simulation {p[0]:6.2f} equations {f[0]:6.2f} | dip depth {p[0] - p.min():.2f} / {f[0] - f.min():.2f} | dip edge | current {bal:.2f} change {err:.3f} steps {it} {time.time() - t:.0f}s", flush=True)
