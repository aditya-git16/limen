"""Driver for pic2d.c. Potentials in volts relative to the emitter plate (potential 0)."""
import ctypes as C, hashlib, subprocess
from pathlib import Path
import numpy as np
QE, ME, EPS0, AMU = 1.602176634e-19, 9.1093837e-31, 8.8541878128e-12, 1.66053907e-27
_h = Path(__file__).resolve().parent; _l = _h / f"libpic2d_{hashlib.sha256((_h / 'pic2d.c').read_bytes()).hexdigest()[:8]}.dylib"
if not _l.exists(): subprocess.run(["cc", "-O3", "-mcpu=native", "-ffp-contract=fast", "-shared", "-fPIC", "-DACCELERATE_NEW_LAPACK", "-framework", "Accelerate", "-o", str(_l), str(_h / "pic2d.c")], check=True)
lib = C.CDLL(str(_l)); i64, dbl, PD, PV = C.c_int64, C.c_double, C.POINTER(C.c_double), C.c_void_p; F = lambda n, t: [(k, t) for k in n.split()]
COUNT = "hit_ea hit_eb hit_ca hit_cb hit_ia hit_ib em tagged out_a out_b out_side out_far"; NODE = "phi ex ey rho phil aphi ani ane ub"
class Sim(C.Structure): _fields_ = F("nx ny ne ni cap nchunk", i64) + F("e i cold tag", PV) + F("ae ai volt pe pi vte vti vem gamma sml xout yout ysrc", dbl) + F("phi ex ey rho phil aphi ani ane g ub cosm fwd", PD) + F("cb qb vb qa", dbl) + [("s", C.c_uint64 * 16)] + F(COUNT + " steps status", i64) + F("sum_tag sum_vb vmax resid flux carry gamb xrep vset", dbl) + F("hold fixb", i64) + [("st", PV)] + F("acold trap xb cur", PD) + F("cpeak xel", dbl) + [("fs", dbl * 16), ("lev", PD), ("refl", i64), ("nrefl", i64), ("pad_", dbl)]
P = C.POINTER(Sim)
for n, a in dict(run=[P, i64, i64], setup=[P], solve=[P], deposit=[P], fill=[P, i64], seed_rng=[P, C.c_uint64], mark=[P]).items(): getattr(lib, n).argtypes = a; getattr(lib, n).restype = i64 if n == "run" else None
class Run2D:
    def __init__(s, lx, ly, h, dt, ppc, w=None, plate=False, n0=3.5e14, te=20., tem=2.5, ti=.1, mi=1., gamma=0., nue=0., nui=0., seed=1, xout=10e-3, side=1e-3, cap=3.5):
        """w: half width of the emitter (None: the whole wall emits). plate: the rest is a second plate floating by itself, joined over 1 mm."""
        S = s.S = Sim(); nx, ny = round(lx / h), round(ly / h); s.h, s.dt, s.n0, s.ppc, s.te, s.mi, s.tem = h, dt, n0, ppc, te, mi, tem; s.w = n0 * h * h / ppc; s.shape = (nx + 1, ny + 1); G = (nx + 1) * (ny + 1); S.nx, S.ny, S.cap = nx, ny, int(cap * nx * ny * ppc) + 5000
        S.volt = QE * s.w / EPS0; S.ae, S.ai = (q / m * S.volt * (dt / h) ** 2 for q, m in ((-QE, ME), (QE, mi * AMU))); v = lambda T, m: np.sqrt(QE * T / m) * dt / h; S.vte, S.vem, S.vti = v(te, ME), v(tem, ME), v(ti, mi * AMU); S.gamma = gamma; S.pe, S.pi = 1 - np.exp(-nue * dt), 1 - np.exp(-nui * dt); S.sml = dt / 1e-7
        s.a = {k: np.zeros(G) for k in NODE.split()} | {k: np.zeros((ny + 1) ** 2) for k in ("cosm", "fwd")} | {"acold": np.zeros(G), "trap": np.zeros(7 * (ny + 1)), "xb": np.zeros(ny + 1), "lev": np.zeros(ny + 1), "cur": np.zeros(8), "st": np.zeros(S.cap, np.uint8)} | {"g": np.zeros(ny + 1), "e": np.zeros((S.cap, 4)), "i": np.zeros((S.cap, 4)), "cold": np.zeros(S.cap, np.uint8), "tag": np.zeros(S.cap, np.uint8)}
        for k, a in s.a.items(): setattr(S, k, a.ctypes.data if k in ("e", "i", "cold", "tag", "st") else a.ctypes.data_as(PD))
        s.t = 0.; s.geometry(w, plate, xout, side); lib.seed_rng(S, seed)
    def geometry(s, w, plate, xout=10e-3, side=1e-3, joint=0.):
        """joint: how far beyond the strip's edge the middle of the 1 mm joint lies. 0: as in runs/006, the joint starts 0.5 mm inside the strip. 0.5e-3: it starts at the edge, so the whole strip has one potential."""
        S = s.S; y = np.arange(S.ny + 1) * s.h; S.ysrc = 1e9 if w is None else w / s.h; S.yout = 1e9 if w is None else (w + side) / s.h; S.xout = xout / s.h; s.a["g"][:] = np.clip((y - w - joint) / 1e-3 + .5, 0, 1) if plate else 0; lib.setup(S); return s
    def share(s): 
        """After a change of plates: put the wall charge where the present field needs it, so that both plates start at the same voltage."""
        S = s.S; g = s.a["g"]; lib.deposit(S); tot = -s.a["rho"].sum(); S.qb = 0; lib.solve(S); S.qb = -S.vb * S.cb; S.qa = tot - S.qb; lib.solve(S)
    def fill(s): lib.fill(s.S, s.S.nx * s.S.ny * s.ppc); s.a["phil"][:] = s.a["phi"]; return s
    def save(s, f): S = s.S; np.savez(f, e=s.a["e"][:S.ne], i=s.a["i"][:S.ni], cold=s.a["cold"][:S.ne], h=s.h, ny=S.ny, nx=S.nx, phil=s.a["phil"])
    def count(s, how=1): s.S.hold = how; assert abs(s.S.ysrc - round(s.S.ysrc)) < 1e-9, "the strip must end on a node"; lib.mark(s.S); return s
    def dump(s, f):
        """Everything needed to go on exactly where this run stopped."""
        S = s.S; np.savez(f, **{k: s.a[k][:n] for k, n in (("e", S.ne), ("i", S.ni), ("cold", S.ne), ("tag", S.ni), ("st", S.ni))}, phil=s.a["phil"], rho=s.a["rho"], phi=s.a["phi"], ex=s.a["ex"], ey=s.a["ey"], xb=s.a["xb"], rng=np.array(S.s[:], np.uint64), q=[S.qa, S.qb, S.vb, S.carry], t=s.t, nx=S.nx, ny=S.ny, h=s.h)
    def resume(s, f):
        """Same settings first (constructor, geometry, options), then this."""
        z = np.load(f); S = s.S; assert (int(z["nx"]), int(z["ny"]), float(z["h"])) == (S.nx, S.ny, s.h); S.ne, S.ni = len(z["e"]), len(z["i"])
        for k in ("e", "i", "cold", "tag", "st", "phil", "rho", "phi", "ex", "ey", "xb"): s.a[k][:len(z[k])] = z[k]
        S.s[:] = [int(v) for v in z["rng"]]; S.qa, S.qb, S.vb, S.carry = map(float, z["q"]); s.t = float(z["t"]); return s
    def load(s, f):
        z = np.load(f); S = s.S; r = np.random.default_rng(7); k0, k1 = S.ny / int(z["ny"]), int(z["nx"]); assert k1 == S.nx and float(z["h"]) == s.h
        k = round(k0); w = float(z["ny"]); assert k == k0      # a start uniform along y may be repeated k times, every second copy mirrored
        for n, c in (("e", "ne"), ("i", "ni")):
            a = z[n]; m = len(a); setattr(S, c, k * m)
            for q in range(k): b = a.copy(); b[:, 1], b[:, 3] = (q + 1) * w - a[:, 1] if q % 2 else q * w + a[:, 1], -a[:, 3] if q % 2 else a[:, 3]; b[:, 1] = np.clip(b[:, 1], 1e-9, S.ny - 1e-9); s.a[n][q * m:(q + 1) * m] = b
        s.a["cold"][:S.ne] = np.tile(z["cold"], k); lib.deposit(S); S.qa = -s.a["rho"].sum(); s.a["phil"][:] = s.a["phi"]; return s
    def go(s, time, every=10):
        S = s.S; n = round(time / s.dt); c0 = {k: getattr(S, k) for k in COUNT.split()}; S.steps = 0; S.sum_tag = S.sum_vb = 0
        for k in ("aphi", "ani", "ane", "acold", "trap", "cur"): s.a[k][:] = 0
        S.cpeak = 0; S.fs[:] = [0, 0, 1e300, -1e300] * 4
        code = lib.run(S, n, every); m = max(1, S.steps); s.t += n * s.dt; o = {k: getattr(S, k) - v for k, v in c0.items()}; nd = np.full(s.shape, 1. / s.ppc); nd[[0, -1]] *= 2; nd[:, [0, -1]] *= 2
        e = s.a["e"][:S.ne][s.a["cold"][:S.ne] == 1]; c = np.histogram(e[:, 0], np.arange(S.nx + 1))[0] / (S.ny * s.ppc); o["cold"] = c.max(); o["cold_limit"] = EPS0 * s.tem / QE / (4 * s.h ** 2) / s.n0      # emitted density per row of cells (N0) and the value at which the cell is half its Debye length
        if S.hold: js = min(S.ny, round(S.ysrc)); o["ncold"] = (s.a["acold"] / m).reshape(s.shape) * nd; o["cold_local"] = o["ncold"].max(); o["cold_peak"] = S.cpeak / s.ppc; o["trap"] = s.a["trap"].reshape(7, -1).copy(); o["trap"][0] /= n; f = np.array(S.fs[:]).reshape(4, 4); f[:, 0] /= m; f[:, 1] = np.maximum(f[:, 1] / m - f[:, 0] ** 2, 0) ** .5; o["fast"] = f * S.volt      # strip, neighbour, lowest point, depth of the well: mean, spread, smallest, largest
        o["cur"] = s.a["cur"].copy(); o["qa"], o["qb"] = S.qa, S.qb
        o.update(t=s.t, code=code, phi=(s.a["aphi"] / m).reshape(s.shape) * S.volt, ni=(s.a["ani"] / m).reshape(s.shape) * nd, ne=(s.a["ane"] / m).reshape(s.shape) * nd, held=S.sum_tag / m, vb=S.sum_vb / m * S.volt, resid=S.resid, vmax=S.vmax); return o
