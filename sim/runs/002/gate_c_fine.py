"""Gate C, missing yields at half the plan spacing and step (gate F). Usage: gate_c_fine.py us outdir [ppc]"""
import sys, json; from concurrent.futures import ThreadPoolExecutor; from pathlib import Path
here = Path(__file__).resolve().parent; sys.path.insert(0, str(here.parent.parent / "src"))
import numpy as np
from pic import *
us, outdir = float(sys.argv[1]), Path(sys.argv[2]); ppc = int(sys.argv[3]) if len(sys.argv) > 3 else 200
L = .1; vt = np.sqrt(QE * 20 / ME); cs = np.sqrt(QE * 20 / AMU)
def one(g):
    s = Run(L / 2, 25e-6, 1.25e-12, ppc, gamma=g, nue=8 * vt / L, nui=3 * cs / L, seed=176001).fill(); H = []
    for k in range(12):
        o = s.go(us / 12 * 1e-6); d = describe(o); H.append((s.t, d["wall"], o["ew"], d["dip"]))
        print(f"yield {g} t {s.t * 1e6:.2f} wall {d['wall']:.2f} field {o['ew']:.0f} dip {d['dip']:.3f} {d['state']} code {s.S.status}", flush=True)
    np.savez(outdir / f"gate_c_fine_{g}.npz", H=H, **{k: o[k] for k in ("x", "phi", "ni", "nh", "nc")}); return dict(gamma=g, hist=H, final=d, **s.limits())
with ThreadPoolExecutor(4) as p: R = list(p.map(one, (0., .88)))
json.dump(R, open(outdir / "gate_c_fine.json", "w"), indent=1, default=float)
