"""Is the low inverse barrier caused by how incoming electrons are counted? Same collapsed state, four counting rules.
min: lowest instantaneous node within 2 mm. mean: the same on a 20 ns running mean. far1, far2: wall arrivals, emitted ones only after redraw or passing 1 or 2 mm."""
import sys, json; from concurrent.futures import ThreadPoolExecutor; from pathlib import Path
here = Path(__file__).resolve().parent; sys.path.insert(0, str(here.parent.parent / "src"))
import numpy as np
from pic import *
start, us, outdir = sys.argv[1], float(sys.argv[2]), Path(sys.argv[3]); ppc = int(sys.argv[4]) if len(sys.argv) > 4 else 150; names = sys.argv[5:] or ["min", "mean", "far1", "far2"]
L = .1; vt = np.sqrt(QE * 20 / ME); cs = np.sqrt(QE * 20 / AMU)
def one(name):
    s = Run(L / 2, 62.5e-6, 4e-12, ppc, gamma=1.5, nue=8 * vt / L, nui=3 * cs / L, seed=1); S = s.S
    if name.startswith("far"): S.rule = 1; S.xfar = float(name[3:]) * 1e-3 / s.dx
    if name == "hot": S.rule = 2                      # every arrival except emitted electrons never redrawn; no distance
    s.load(start); s.t = 0
    if name == "mean": S.smo = s.dt / 20e-9; s.arr["phis"][:] = s.arr["phi"]
    H = []
    while s.t < us * .75e-6: o = s.go(us * 25e-9); H.append((s.t, o["wall"], o["dip"], o["em1"], o["hit_e1"], o["hit_c1"], o["hit_i1"]))
    o = s.go(us * .25e-6); d = describe(o); i = s.arr["xi"][:S.ni] * s.dx; v = s.arr["vi"][:S.ni] * s.dx / s.dt
    ti = [float(s.mi * v[(i > a) & (i < b)].var() / QE) for a, b in ((0, 1e-3), (1e-3, 5e-3), (.04, .05))]
    r = dict(rule=name, final=d, eff_yield=o["em1"] / o["hit_e1"], counted=o["elig1"] / o["hit_e1"], net=o["net"], hit_i=o["hit_i1"], ti=ti, **s.limits())
    np.savez(outdir / f"rule_{name}.npz", H=H, **{k: o[k] for k in ("x", "phi", "ni", "nh", "nc")})
    print(f"{name:5s} wall {d['wall']:.2f} dip {d['dip']:.3f} I {d['I']:.3f} xmin {d['xmin'] * 1e3:.2f} R {d['R']:.2f} {d['state']} | emitted/arriving {r['eff_yield']:.3f} counted/arriving {r['counted']:.3f} ions {r['hit_i']:.4f} net {r['net']:+.4f} Ti {np.round(ti, 2)} code {r['code']}", flush=True); return r
with ThreadPoolExecutor(4) as p: R = list(p.map(one, names))
json.dump(R, open(outdir / ("rules.json" if len(names) == 4 else "rules_" + "_".join(names) + ".json"), "w"), indent=1, default=float)
