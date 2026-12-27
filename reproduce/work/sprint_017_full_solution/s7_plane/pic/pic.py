"""Driver for pic.c: builds the code, sets units, starts, clones and measures runs.
Code units: length dx, time dt, charge one macroparticle (w real particles per m^2)."""
import ctypes as C, hashlib, os, subprocess
from pathlib import Path
import numpy as np

QE, ME, EPS0 = 1.602176634e-19, 9.1093837e-31, 8.8541878128e-12
AMU = 1.66053907e-27
_here = Path(__file__).resolve().parent
lib_path = _here / f"libpic_{hashlib.sha256((_here / 'pic.c').read_bytes()).hexdigest()[:8]}.dylib"   # never replaces a library in use
if not lib_path.exists():
    subprocess.run(["cc", "-O3", "-mcpu=native", "-ffp-contract=fast", "-shared", "-fPIC", "-o", str(lib_path), str(_here / "pic.c")], check=True)
lib = C.CDLL(str(lib_path))
i64, dbl, PD, PB, PI = C.c_int64, C.c_double, C.POINTER(C.c_double), C.POINTER(C.c_uint8), C.POINTER(C.c_int64)
F = lambda names, t: [(n, t) for n in names.split()]


class Sim(C.Structure):
    _fields_ = (F("N mode rule win nh nc ni cap", i64) + F("xh vh xc vc xi vi", PD) + F("fc mi", PB) + F("bg", PD)
                + F("ae ai volt pe pi vte vti vem gamma xfar zone_e zone_i zone_b rate_e rate_i vinj sig1 sig2 res carry1 carry2 carry_e carry_i", dbl)
                + [("s", C.c_uint64 * 4)] + F("nlim_c nlim_e clim vol max_c max_e max_ve max_vi max_res q0", dbl)
                + F("phi E re rc ri aphi ae_ ac_ ai_ work", PD) + F("dead", PI) + F("wl wr", dbl)
                + F("hit_e1 hit_c1 hit_i1 em1 elig1 hit_e2 hit_c2 hit_i2 em2 elig2 births red_e red_i in_birth in_red_e in_red_i lost_trapped born_in born_out", i64)
                + F("sum_dip sum_ew zone_count", dbl) + F("steps status xm1 xm2", i64) + F("pl zone_l", dbl) + F("side", i64) + F("smo fbk", dbl) + F("phis phil", PD) + F("sml", dbl) + F("gate", i64) + F("wtrap sum_wtrap", dbl) + F("capt capb esc", i64) + F("dmax dv xinj", dbl))


HALF, OPEN, FULL, PERIODIC = range(4)
P = C.POINTER(Sim)
for name, args, res in [("run", [P, i64], i64), ("deposit_all", [P], None), ("seed_rng", [P, C.c_uint64], None), ("half_back", [P], None),
                        ("fill_gauss", [P, PD, i64, dbl, dbl], None), ("fill_uniform", [P, PD, i64, dbl], None), ("clear_tags", [P], None),
                        ("energy", [P, PD, PD], None), ("well", [P, PD, dbl, dbl, dbl, dbl, PI], None)]:
    getattr(lib, name).argtypes, getattr(lib, name).restype = args, res
PART = "xh vh xc vc xi vi".split()
NODE = "bg phi E re rc ri aphi ae_ ac_ ai_ phis phil".split()


class Run:
    def __init__(s, length, dx, dt, ppc, mode=HALF, n0=3.5e14, te=20., tem=1., ti=.1, mi=AMU, gamma=0., nue=0., nui=0., seed=1, window=2e-3, cap=3.0):
        S = s.S = Sim(); N = s.N = round(length / dx); s.dx, s.dt, s.n0, s.te, s.ppc, s.mi = length / N, dt, n0, te, ppc, mi
        dx = s.dx; s.w = n0 * dx / ppc
        S.N, S.mode, S.win, S.cap = N, mode, min(N - 1, round(window / dx)), int(cap * N * ppc) + 5000
        k = QE * QE * s.w / EPS0 * dt * dt / dx
        S.ae, S.ai, S.volt = -k / ME, k / mi, QE * s.w * dx / EPS0
        u = dt / dx; v = lambda T, m: np.sqrt(QE * T / m) * u
        S.vte, S.vem, S.vti, S.gamma = v(te, ME), v(tem, ME), v(ti, mi), gamma
        S.pe, S.pi = 1 - np.exp(-nue * dt), 1 - np.exp(-nui * dt)
        S.xfar, S.clim = 1e9, 1.0
        s.nlim = EPS0 * tem / QE / (4 * dx * dx) / n0                # cold density at which dx = half its Debye length
        S.nlim_c, S.nlim_e = s.nlim * ppc, (0.2 / dt) ** 2 * EPS0 * ME / QE ** 2 / n0 * ppc
        s.arr = {}
        for n in PART: s._new(n, np.zeros(S.cap))
        for n in ("fc", "mi"): s._new(n, np.zeros(S.cap, np.uint8))
        for n in NODE: s._new(n, np.zeros(N + 2))
        s._new("work", np.zeros(16 * (N + 2))); s._new("dead", np.zeros(S.cap, np.int64))
        lib.seed_rng(S, seed)
        s.t = 0.0

    def _new(s, n, a):
        s.arr[n] = a; setattr(s.S, n, a.ctypes.data_as(dict(Sim._fields_)[n]))

    def fill(s, drift=0., cold_ions=False):
        S = s.S; n = s.N * s.ppc; S.nh = S.ni = n
        lib.fill_uniform(S, S.xh, n, s.N); S.xi[0]; s.arr["xi"][:n] = s.arr["xh"][:n]       # neutral pairs
        lib.fill_gauss(S, S.vh, n, S.vte, 0.); lib.fill_gauss(S, S.vi, n, 0. if cold_ions else S.vti, drift)
        lib.deposit_all(S); return s

    def clone(s, **kw):
        o = object.__new__(Run); o.__dict__.update(s.__dict__); o.S = Sim.from_buffer_copy(s.S); o.arr = {}
        for n, a in s.arr.items(): o._new(n, a.copy())
        for k, v in kw.items(): setattr(o.S, k, v)
        return o

    def save(s, path):
        n = dict(xh=s.S.nh, vh=s.S.nh, xc=s.S.nc, vc=s.S.nc, fc=s.S.nc, xi=s.S.ni, vi=s.S.ni, mi=s.S.ni)
        np.savez(path, t=s.t, sig=[s.S.sig1, s.S.sig2, s.S.res, s.S.q0], rng=list(s.S.s), **{k: s.arr[k][:m] for k, m in n.items()})

    def load(s, path):
        z = np.load(path)
        for k in ("xh", "vh", "xc", "vc", "fc", "xi", "vi", "mi"): s.arr[k][:len(z[k])] = z[k]
        s.S.nh, s.S.nc, s.S.ni = len(z["xh"]), len(z["xc"]), len(z["xi"]); s.S.sig1, s.S.sig2, s.S.res, s.S.q0 = z["sig"]
        for k in range(4): s.S.s[k] = int(z["rng"][k])
        s.arr["fc"][:s.S.nc] |= s.arr["xc"][:s.S.nc] > s.S.xfar
        lib.deposit_all(s.S); return s

    def go(s, time):
        """Advance; return time averages over the interval."""
        S = s.S; n = max(1, round(time / s.dt))
        for a in ("aphi", "ae_", "ac_", "ai_"): s.arr[a][:] = 0
        c0 = {k: getattr(S, k) for k in ("hit_e1", "hit_c1", "hit_i1", "em1", "elig1")}
        S.sum_dip = S.sum_ew = 0; S.steps = 0
        S.side = 0; S.sum_wtrap = 0; S.capt = S.capb = S.esc = 0; code = lib.run(S, n); m = max(1, S.steps); s.t += m * s.dt
        f = s.n0 * np.sqrt(QE * s.te / ME) * m * s.dt / s.w                                 # counts per N0 vT
        out = {k: (getattr(S, k) - v) / f for k, v in c0.items()}
        nd = np.full(s.N + 1, 1. / s.ppc); nd[[0, -1]] *= 2
        out.update(t=s.t, code=code, phi=s.arr["aphi"][:s.N + 1] / m, nh=s.arr["ae_"][:s.N + 1] / m * nd, nc=s.arr["ac_"][:s.N + 1] / m * nd,
                   ni=s.arr["ai_"][:s.N + 1] / m * nd, dip=S.sum_dip / m, ew=S.sum_ew / m * S.volt / s.dx)
        out["side"] = S.side / f; out["wtrap"] = S.sum_wtrap / m * s.dx; out.update({k: getattr(S, k) / f for k in ("capt", "capb", "esc")})
        out["wall"] = out["phi"][0]; out["x"] = np.arange(s.N + 1) * s.dx
        out["net"] = out["hit_i1"] + out["em1"] - out["hit_e1"] - out["hit_c1"]
        return out

    def limits(s):
        S = s.S
        return dict(cold_max=S.max_c / s.ppc, cold_allowed=s.nlim, vmax_dt_dx=max(S.max_ve, S.max_vi), charge_residual=S.max_res / (s.N * s.ppc), code=S.status)


def describe(o):
    """Classify a time-averaged profile (plan 002 definitions). Volts."""
    x, phi = o["x"], o["phi"]; near = x <= 2e-3 + 1e-9; j = int(np.argmin(phi[near])); b = phi[j]
    at = lambda z: np.interp(z, x, phi)
    q = o["ni"] - o["nh"] - o["nc"]; in5 = x <= 0.5e-3 + 1e-9
    d = dict(wall=phi[0], dip=phi[0] - b, xmin=x[j], R=at(1e-2) - b, I=phi[0] - at(5e-4), qnear=np.trapezoid(q[in5], x[in5]) * 1e3)
    if 0 < j and d["dip"] > .1 and d["R"] >= 5: d["state"] = "SCL"
    elif d["I"] > 0 and np.max(np.diff(phi[in5])) <= .03 and d["qnear"] < 0 and d["R"] < 5: d["state"] = "inverse"
    elif d["dip"] <= .1 and d["R"] >= 5: d["state"] = "classical"
    else: d["state"] = "other"
    return d
