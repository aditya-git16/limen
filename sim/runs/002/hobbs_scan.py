"""Gate B: collisionless sheath with a floating emitting wall. At what yield does the wall field vanish?"""
import sys, json; from concurrent.futures import ThreadPoolExecutor; from pathlib import Path
here = Path(__file__).resolve().parent; sys.path.insert(0, str(here.parent.parent / "src"))
import numpy as np
from scipy.optimize import fsolve
from scipy.integrate import quad
from scipy.special import erf, erfcx
from pic import *
th = 1 / 20.
def h(y, g, d): z = np.maximum(d - y, 0); return np.exp(-y) * (1 + erf(np.sqrt(z))) / 2 + g * np.exp(-d) * erfcx(np.sqrt(z / th)) / (2 * np.sqrt(th))
def eqs(g, d, r, M=None):
    e = 1e-5; h0 = h(0, g, d); Mf = (1 - g) * np.exp(-d) * np.sqrt(r / 2 / np.pi) / h0
    V = quad(lambda y: (1 + 2 * y / Mf ** 2) ** -.5 - h(y, g, d) / h0, 0, d, limit=200)[0]
    return Mf, V, 1 / Mf ** 2 + (h(e, g, d) - h(0, g, d)) / e / h0
def theory(r):
    g, d = fsolve(lambda p: eqs(p[0], p[1], r)[1:], (.8, .62)); M = 1.05 * eqs(g, d, r)[0]
    g1, d1 = fsolve(lambda p: (eqs(p[0], p[1], r)[0] - M, eqs(p[0], p[1], r)[1]), (g, d))
    d0 = fsolve(lambda d: eqs(0, d[0], r)[0] - M, 2.3)[0]
    return dict(marginal=(g, d), primary=(g1, d1), M=M, zero=d0)
if __name__ == "__main__":
    (here / "out").mkdir(exist_ok=True); (here / "out/hobbs_scan.json").touch()
    dx, dt, ppc, L = 1e-4, 5e-12, 200, .05; T = {r: theory(r) for r in (400, 1836)}; print(json.dumps(T))
    def one(job):
        r, dg = job; t = T[r]; g, d = t["primary"]; g += dg; M = t["M"]; mi = r * ME; cs = np.sqrt(QE * 20 / mi); vt = np.sqrt(QE * 20 / ME)
        if dg < -.5: g, d = 0., t["zero"]
        s = Run(L, dx, dt, ppc, OPEN, mi=mi, gamma=g, seed=1760 + int(1e3 * abs(dg) + 100 * (dg < 0)), cap=2.5); S = s.S; S.rule = 2; S.fbk = dt / 5e-9; r0 = [0]; S.vinj = M * cs * dt / s.dx
        S.rate_i = s.n0 * M * cs * dt / s.w; S.rate_e = s.n0 * vt / h(0, g if g else 0, d) / np.sqrt(2 * np.pi) * dt / s.w
        if g: S.rate_e = s.n0 * vt / h(0, *t["primary"]) / np.sqrt(2 * np.pi) * dt / s.w
        s.fill(drift=-S.vinj, cold_ions=True); tr = L / (M * cs); H = [(o["t"], o["wall"], o["ew"], o["dip"], s.arr["E"][s.N] * S.volt / s.dx, o["nh"][-40:-5].mean(), o["ni"][-40:-5].mean()) for o in (s.go(tr / 40) for _ in range(240))]; a, b = s.go(tr), s.go(tr); x = b["x"]; e = (x > .7 * L) & (x < .8 * L)
        phi = (a["phi"] + b["phi"]) / 2; edge = phi[e].mean()
        return dict(r=r, g=g, dg=dg, ew=(a["ew"] + b["ew"]) / 2, drop=(edge - phi[0]) / 20, H=H, drift=b["wall"] - a["wall"], net=b["net"], edge_n=b["ni"][e].mean(), **s.limits())
    jobs = [(r, round(.005 * j, 3)) for r in (1836, 400) for j in range(-6, 7)] + [(1836, -1), (400, -1)]
    with ThreadPoolExecutor(6) as p: R = list(p.map(one, jobs))
    json.dump(dict(theory=T, runs=R), open(here / "out/hobbs_scan.json", "w"), indent=1, default=float)
    for r in (400, 1836):
        q = sorted([o for o in R if o["r"] == r and o["dg"] > -.5], key=lambda o: o["g"]); E = np.array([o["ew"] for o in q]); G = np.array([o["g"] for o in q]); D = np.array([o["drop"] for o in q])
        print(r, "field", E.round(1), "drops", D.round(4), "zero", [round(o["drop"], 3) for o in R if o["r"] == r and o["dg"] < -.5], "vs", round(T[r]["zero"], 3))
        i = [k for k in range(len(E) - 1) if E[k] * E[k + 1] < 0]
        if i: k = i[0]; f = E[k] / (E[k] - E[k + 1]); print("  critical yield %.4f (theory %.4f)  drop %.4f (theory %.4f)" % (G[k] + f * (G[k + 1] - G[k]), T[r]["primary"][0], D[k] + f * (D[k + 1] - D[k]), T[r]["primary"][1]))
    json.dump(dict(theory=T, runs=R), open(here / "out/hobbs_scan.json", "w"), indent=1, default=float)
