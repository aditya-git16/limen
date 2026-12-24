"""Electron density from the potential alone, no fitted number. Redraws at rate nu_e (Maxwellian Te), births spread evenly, emission = yield x counted arrivals.
Counting: rule 1 counts emitted electrons after a redraw or once past xfar; rule 2 only after a redraw. 'balance' = (arrivals - emission + returns) / ion wall flux: 1 if the wall current closes."""
import sys, json; from pathlib import Path
import numpy as np
from statistics import NormalDist
sys.path.insert(0, str(Path(__file__).resolve().parent)); from ions import ions, QE, ME, AMU, here
def follow(X, Vv, W, J, nJ, x, phi, nu, dt, cut, xfar=None):
    N = len(x) - 1; dx = x[1] - x[0]; L = x[-1]; a = np.diff(phi) / dx * QE / ME; R = np.zeros((N, nJ)); hit = np.zeros(nJ); far = np.zeros(nJ); T = np.zeros(len(X), bool); w0 = W.max()
    q = np.exp(-nu * dt); r = (1 - q) / nu
    while len(X):
        c = np.minimum((X / dx).astype(int), N - 1); np.add.at(R, (c, J), W * r); W = W * q; Vv = Vv + a[c] * dt; X = X + Vv * dt; b = X > L; X[b] = 2 * L - X[b]; Vv[b] *= -1
        if xfar: T |= X > xfar
        o = X <= 0; np.add.at(hit, J[o], W[o]); np.add.at(far, J[o & T], W[o & T]); k = ~o & (W > cut * w0); X, Vv, W, J, T = X[k], Vv[k], W[k], J[k], T[k]
    return R, hit, far
THREADS = 1; FINE = [48, 300, 1e-11]; slow = follow; last = {}                                # last density, as the first guess for the next call
import ctypes; _c = ctypes.CDLL(str(Path(__file__).resolve().parent / "libfollow2.dylib")).follow; _d = np.ctypeslib.ndpointer(float, flags="C"); _i = np.ctypeslib.ndpointer(np.int64, flags="C"); _l, _f = ctypes.c_long, ctypes.c_double
_c.argtypes = [_l, _d, _d, _d, _i, _l, _l, _f, _d, _f, _f, _f, _f, _d, _d, _d, _l]; _c.restype = None
def follow(X, Vv, W, J, nJ, x, phi, nu, dt, cut, xfar=None):
    N = len(x) - 1; dx = x[1] - x[0]; R, hit, far = np.zeros((N, nJ)), np.zeros(nJ), np.zeros(nJ)
    _c(len(X), X.astype(float), Vv.astype(float), W.astype(float), J.astype(np.int64), nJ, N, dx, np.diff(phi) / dx * QE / ME, nu, dt, cut, xfar or 1e9, R, hit, far, THREADS); return R, hit, far
def electrons(x, phi, gamma, nue, wi, te=20., tem=1., rule=1, xfar=2e-3, nv=None, ne=None):
    nv, ne = nv or FINE[0], ne or FINE[1]
    """wi: ion wall flux for mean density 1, so births = wi. Returns centres, n (mean 1), cold part, balance."""
    N = len(x) - 1; dx = x[1] - x[0]; L = x[-1]; u = np.linspace(-4.5, 4.5, nv); g = np.exp(-u ** 2 / 2); g /= g.sum(); u = u * np.sqrt(QE * te / ME)      # evenly spaced speeds with Maxwellian weights, so the fast tail is kept
    R, hit, _ = follow((np.repeat(np.arange(N), nv) + .5) * dx, np.tile(u, N), np.tile(g, N), np.repeat(np.arange(N), nv), N, x, phi, nue, 1.5e-11, 1e-3)
    v = np.sqrt(-2 * np.log((np.arange(ne) + .5) / ne) * QE * tem / ME); C, back, far = follow(np.full(ne, 1e-9), v, np.full(ne, 1. / ne), np.zeros(ne, int), 1, x, phi, nue, FINE[2], 1e-4, xfar if rule == 1 else None)
    C, back, far = C[:, 0], back[0], far[0]; n = last.get(N, np.ones(N)); em = 0.; b = np.full(N, wi / L)
    K = nue * (R + np.outer(C, hit) * gamma / (1 - gamma * far)); src = K @ b / nue
    for _ in range(3000):                              # n = (K n + src) / its mean
        m = K @ n + src; m /= m.mean(); d = abs(m - n).max(); n = m
        if d < 1e-7: break
    last[N] = n; s = nue * n + b; A = hit @ s * dx; em = gamma * A / (1 - gamma * far); return (np.arange(N) + .5) * dx, n, C * em / dx, (A + back * em - em) / wi
if __name__ == "__main__":
    for tag in sys.argv[1:]:
        D = json.load(open(here.parent / f"003/out/{tag}.json")); o = D["opt"]; cs = np.sqrt(QE * o["te"] / AMU / o["mi"]); vt = np.sqrt(QE * o["te"] / ME); nui = o["nui"] * cs / .1
        for r in D["runs"]:
            if r["start"] != "scl" or not r["wtrap"]: continue
            z = np.load(here.parent / f"003/out/{tag}_g{r['gamma']:g}_q{r['ratio']:g}_scl.npz"); x, p = z["x"], z["phi"]; mid = lambda y: (y[1:] + y[:-1]) / 2; h, c = mid(z["nh"]), mid(z["nc"]); k = (h + c).mean()
            wi = r["hit_i"] * vt / k; xc, m, mc, bal = electrons(x, p, r["gamma"], o["nue"] * vt / .1, wi, o["te"], o["tem"], int(o.get("rule", 1)), o["far"] * 1e-3); m, mc = m * k, mc * k; b = xc < r["wtrap"]
            f = lambda y: " ".join(f"{y[(xc >= a * 1e-3) & (xc < (a + 1) * 1e-3)].mean():.2f}" for a in range(8))
            print(f"{tag} leak {r['ratio']:<4} V {-p.min():.1f} | electrons in trap: simulation {(h + c)[b].mean():.3f} model {m[b].mean():.3f} | emitted part {c[b].mean():.3f} / {mc[b].mean():.3f} | wall current closes to {bal:.2f}\n    sim   {f(h + c)}\n    model {f(m)}", flush=True)
