"""Steady state from the three equations together: ion balance, electron balance with a floating wall, and Poisson. No fitted number and no particle simulation.
Usage: solve.py OUT iterations start.npz gamma ratio tem [key=value]. The start only supplies the first guess for the potential. 'swap' in keys starts from another run on purpose."""
import sys, json, time; from pathlib import Path
import numpy as np
from scipy.linalg import solve_banded
sys.path.insert(0, str(Path(__file__).resolve().parent)); from electrons import ions, electrons, QE, ME, AMU
E0 = 8.8541878e-12; N0 = 3.5e14
def trap(x, phi, margin):                              # out to where the potential regains the wall value; none unless the plasma rises above the wall by the margin
    up = np.flatnonzero(phi[1:] >= phi[0]); j = up[0] + 1 if len(up) else 0
    return x[j] if j > 1 and phi[1:].max() - phi[0] >= margin else 0.
def step(x, phi, D, p, mix):
    N = len(x) - 1; dx = x[1] - x[0]; w = trap(x, phi, p["margin"])
    _, ni, wi, leak, held = ions(x, phi, w, p["nui"], p["ratio"] * p["nui"], p["ti"], p["mi"] * AMU, p["xinj"] or None)
    _, ne, nc, bal = electrons(x, phi, p["gamma"], p["nue"], wi, p["te"], p["tem"], p["rule"], p["far"])
    node = lambda y: np.concatenate(([1.5 * y[0] - .5 * y[1]], (y[1:] + y[:-1]) / 2, [y[-1]])); I, En = node(ni), node(ne); k = QE * N0 * dx * dx / E0; T = p["te"]
    M = np.zeros((3, N + 1)); M[1] = -2 - k * En / T; M[0, 1:] = 1; M[2, :-1] = 1; M[1, 0] = 1; M[0, 1] = 0; M[2, N - 1] = 2           # electrons answer a change of potential as exp(change / Te)
    b0 = -k * I; b1 = k * En * (1 - phi / T); b0[0] = -D; b1[0] = 0; y0, y1 = solve_banded((1, 1), M, b0), solve_banded((1, 1), M, b1)
    m = x > .5 * x[-1]; al = -y0[m].mean() / y1[m].mean(); new = y0 + al * y1                       # zero field at the midplane; electron amount such that the main plasma (outer half) averages 0 V
    return phi + mix * (new - phi), bal, abs(new - phi).max(), w, wi, held, ni, ne * al, al
if __name__ == "__main__":
    out, it, start = sys.argv[1], int(sys.argv[2]), sys.argv[3]; g, q, tem = map(float, sys.argv[4:7]); o = dict(te=20., ti=.1, mi=1., nui=3., nue=8., rule=1, far=2e-3, margin=0., xinj=0., mix=.2); o.update({k: float(v) for k, v in (a.split("=") for a in sys.argv[7:])})
    cs = np.sqrt(QE * o["te"] / AMU / o["mi"]); vt = np.sqrt(QE * o["te"] / ME); p = dict(o, gamma=g, ratio=q, tem=tem, nui=o["nui"] * cs / .1, nue=o["nue"] * vt / .1); z = np.load(start); x, phi = z["x"], z["phi"].copy(); phi -= phi[x > .5 * x[-1]].mean(); D = -phi[0]; H = []; t = time.time()
    for i in range(it):
        phi, bal, err, w, wi, held, ni, ne, al = step(x, phi, D, p, o["mix"]); D += .15 * np.clip(bal - 1, -1, 1); H.append((D, phi.min(), bal, err, w * 1e3, wi / cs, held.sum() * (x[1] - x[0]) * 1e3, al))
        if i % 10 == 9: print(f"{out} step {i + 1} [{time.time() - t:.0f}s] wall {-D:.2f} min {phi.min():.2f} current {bal:.2f} change {err:.2f} V trap {w * 1e3:.1f} mm ion flux {wi / cs:.3f} held {H[-1][6]:.2f} electrons x{al:.3f}", flush=True)
        np.savez(Path(__file__).parent / f"{out}.npz", x=x, phi=phi, ni=ni, ne=ne, H=np.array(H))
