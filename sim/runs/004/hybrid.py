"""Ions move in time; electrons take their steady kinetic density for each potential; the wall floats. No fitted number.
Usage: hybrid.py OUT us start.npz gamma ratio tem [key=value]. The start gives the first potential and ion density only."""
import sys, time; from pathlib import Path
import numpy as np
from scipy.linalg import solve_banded
sys.path.insert(0, str(Path(__file__).resolve().parent)); from electrons import electrons, QE, ME, AMU
from solve import trap
from voltage import potential
if __name__ == "__main__":
    out, dur, start = sys.argv[1], float(sys.argv[2]) * 1e-6, sys.argv[3]; g, q, tem = map(float, sys.argv[4:7]); o = dict(te=20., ti=.1, mi=1., nui=3., nue=8., rule=1, far=2e-3, margin=0., xinj=0., np=2e5, every=50., seed=1., lag=.3, copies=1., smooth=1.); o.update({k: float(v) for k, v in (a.split("=") for a in sys.argv[7:])})
    import electrons as EL; EL.THREADS = int(o.get("threads", 1))
    r = np.random.default_rng(int(o["seed"])); cs = np.sqrt(QE * o["te"] / AMU / o["mi"]); vt = np.sqrt(QE * o["te"] / ME); p = dict(o, gamma=g, tem=tem, nue=o["nue"] * vt / .1); nui = o["nui"] * cs / .1; nul = q * nui; vti = np.sqrt(QE * o["ti"] / AMU / o["mi"])
    z = np.load(start); x = z["x"]; o["guess"] = 1; L = x[-1]; dx = x[1]; N = len(x) - 1; phi = z["phi"] - z["phi"][x > .5 * L].mean(); n0 = (z["ni"][1:] + z["ni"][:-1]) / 2; n0 /= n0.mean(); P = int(o["np"]); X = (np.searchsorted(np.cumsum(n0) / N, r.random(P)).clip(0, N - 1) + r.random(P)) * dx; Vv = vti * r.standard_normal(P)
    wi = .35 * cs
    assert "X" in z or out.startswith("h"), "starting file has no real ions"
    if "X" in z: X, Vv, wi = z["X"].copy(), z["V"].copy(), float(z["wi"]); K = int(o["copies"]); X = np.repeat(X, K) + (r.random(len(X) * K) - .5) * dx * (K > 1); X = np.where(X < 0, -X, np.where(X > L, 2 * L - X, X)); Vv = np.repeat(Vv, K); P = len(X); n0 = np.bincount(np.minimum((X / dx).astype(int), N - 1), minlength=N) * N / P     # the very ions the simulation starts from
    dt = 1e-9; H = []; t0 = time.time(); acc = np.zeros(N); av = (z["ni"][1:] + z["ni"][:-1]) / 2; av = av / av.mean(); every = int(o["every"]); hits = 0; steps = int(dur / dt); qm = QE / AMU / o["mi"]
    slow = phi.copy(); keep = every * 1. / o["avg"] if o.get("avg") else 1.     # the simulation decides about the leak from a potential averaged over avg ns; without avg: the momentary one (version 1)
    for s in range(1, steps + 1):
        c = np.minimum((X / dx).astype(int), N - 1); Vv += -(phi[c + 1] - phi[c]) / dx * qm * dt; X += Vv * dt; b = X > L; X[b] = 2 * L - X[b]; Vv[b] *= -1
        a = np.flatnonzero(X <= 0); hits += len(a); X[a] = L * r.random(len(a)); Vv[a] = vti * r.standard_normal(len(a)); a = np.flatnonzero(r.random(P) < nui * dt); Vv[a] = vti * r.standard_normal(len(a))
        w = trap(x, slow, p["margin"])
        if w and nul: f = np.flatnonzero(X < w); e = .5 / qm * Vv[f] ** 2 + np.interp(X[f], x, slow); f = f[(e < slow[0]) & (r.random(len(f)) < nul * dt)]; lo = max(w, o["xinj"]); X[f] = lo + (L - lo) * r.random(len(f)); Vv[f] = vti * r.standard_normal(len(f))
        acc += np.bincount(np.minimum((X / dx).astype(int), N - 1), minlength=N)
        if s % every == 0:
            av += o["lag"] * (acc * N / P / every - av); acc[:] = 0; wi += min(1., every * 1e-9 / 2.5e-7) * (hits / P * L / (every * dt) - wi); hits = 0; phi, ne, bal, err, it = potential(x, av, max(wi, .002 * cs), g, tem, p["te"], p["nue"], int(p["rule"]), p["far"], phi, tol=.05, it=120, wref=.2 * cs, gain=.1, mix=.2)
            slow = slow + min(1., keep) * (phi - slow) if keep < 1 else phi
            H.append((s * dt, phi[0], phi.min(), bal, err, w, wi / cs, it, av[(x[1:] > 3e-3) & (x[1:] < 5e-3)].mean() / av[x[1:] > .04].mean()))
            if s % 100 == 0: h = H[-1]; print(f"{out} {s * dt * 1e6:.1f} us [{time.time() - t0:.0f}s] wall {h[1]:.2f} dip {h[1] - h[2]:.2f} current {bal:.2f} misfit {err:.2f} V trap {w * 1e3:.1f} mm ion flux {h[6]:.3f} density ratio {h[8]:.2f} (solver steps {it})", flush=True); np.savez(Path(__file__).parent / f"{out}.npz", x=x, phi=phi, ni=av, ne=ne, H=np.array(H))
