"""Gates C-E: Campanell & Umansky 2016 slab. Prepare at yield 0.94, then step to 1.5 with and without cold ions near the wall.
Emission counts wall arrivals; emitted electrons count only after a redraw or after passing FAR mm.
Usage: collapse_far.py dx_um dt_ps ppc seed prep_us FAR"""
import sys, json, time; from concurrent.futures import ThreadPoolExecutor; from pathlib import Path
here = Path(__file__).resolve().parent; sys.path.insert(0, str(here.parent.parent / "src"))
import numpy as np
from pic import *
dx, dt, ppc, seed, prep, far = [float(a) for a in sys.argv[1:7]]; only = sys.argv[7:]; tag = f"dx{dx:g}_dt{dt:g}_p{ppc:g}_s{seed:g}_far{far:g}"
L = .1; vt = np.sqrt(QE * 20 / ME); cs = np.sqrt(QE * 20 / AMU); t0 = time.time()
base = Run(L / 2, dx * 1e-6, dt * 1e-12, int(ppc), gamma=.94, nue=8 * vt / L, nui=3 * cs / L, seed=int(seed)); base.S.rule = 1; base.S.xfar = far * 1e-3 / base.dx; base.fill()
def show(name, o, s): d = describe(o); print(f"[{time.time() - t0:5.0f}s] {name:10s} t={s.t * 1e6:6.2f}us {d['state']:9s} wall {d['wall']:7.2f} dip {d['dip']:.2f} I {d['I']:.2f} R {d['R']:.2f} net {o['net']:+.4f}", flush=True); return d
hist = []; keep = here / f"out/start_{tag}.npz"; keep.parent.mkdir(exist_ok=True); keep.touch()
for k in range(round(prep / .5)): o = base.go(.5e-6); d = show("prep 0.94", o, base); hist.append(d["wall"])
base.save(keep); np.savez(here / f"out/prep_{tag}.npz", hist=hist, **{k: o[k] for k in ("x", "phi", "ni", "nh", "nc")})
Z = 1.5e-3 / base.dx
cases = {"D": {}, "E_none": dict(zone_e=Z, zone_i=Z, zone_b=Z)}; cases = {k: v for k, v in cases.items() if not only or k in only}; length = {"D": 4 * prep / 5, "E_none": 7 * prep / 5}
def case(name):
    s = base.clone(gamma=1.5, **cases[name]); s.t = 0; T, W, D, prof = [], [], [], []
    for k in range(200): o = s.go(.5e-9); T.append(s.t); W.append(o["wall"]); D.append(o["dip"])
    while s.t < length[name] * 1e-6:
        o = s.go(10e-9); T.append(s.t); W.append(o["wall"]); D.append(o["dip"])
        if len(T) % 25 == 0: prof.append(np.array([o["phi"], o["ni"], o["nh"] + o["nc"]]))
    f = s.go(.5e-6); d = show(name, f, s); T, W, D = map(np.array, (T, W, D)); sm = np.convolve(W[200:], np.ones(5) / 5, "same"); tt = T[200:]
    cross = {v: (float(tt[2:-2][sm[2:-2] > v][0]) * 1e6 if (sm[2:-2] > v).any() else None) for v in (-15, -10, -5)}
    w = lambda a, b, y: float(y[(T > a * 1e-9) & (T <= b * 1e-9)].mean())
    r = dict(name=name, eff_yield=f["em1"] / f["hit_e1"], final=d, cross_us=cross, dip_4ns=w(3.5, 4.5, D), dip_20_50=w(20, 50, D), wall_50ns=w(45, 55, W), **s.limits())
    np.savez(here / f"out/{name}_{tag}.npz", T=T, W=W, D=D, prof=np.array(prof), **{k: f[k] for k in ("x", "phi", "ni", "nh", "nc")}); print(json.dumps(r, default=float), flush=True); return r
with ThreadPoolExecutor(2) as p: R = list(p.map(case, cases))
json.dump(dict(args=sys.argv[1:], results=R, prep=hist, prep_limits=base.limits()), open(here / f"out/collapse_{tag}.json", "w"), indent=1, default=float)
