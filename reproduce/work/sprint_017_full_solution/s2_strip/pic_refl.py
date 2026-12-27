"""Sprint 017: copy of sprint 016 track12 pic_side2/3.py with library pic4r (pic4 plus an ion mirror at the strip's edge, option refl) and a restart that begins new records. Original text:
pic_side.py with the library copy pic6 (6 chunks instead of 16; nothing else changed). Copy of track8 pic_strip.py with two options more: side = half width of the neighbour in mm (10), g = yield (1.5). Nothing else changed.
Strip beside a separate silent plate with the patched code (entry 098). strip2.py OUT width_mm scl|inv45 us [ppc=64 seed=11 xrep=12.5 xel=xrep nui=1 vset=none follow=4 from=FILE_end.npz]
Against runs/006/strip.py: lost ions return, and electrons are redrawn, only at x > xrep mm; the 1 mm joint starts at the strip's edge; all held ions are counted by column; emitted density is saved cell by cell and judged afterwards; held ions are followed in groups for follow us; the charge given to each conductor is saved. from= goes on with a run that has stopped."""
import sys, time, json; from pathlib import Path
import numpy as np
def load_any(s, f):
    """Run2D.load for any width: tile the start as Run2D.load does (every second copy mirrored), then keep the columns that fit. Identical to it when the width is a whole number of copies."""
    z = np.load(f); S = s.S; w = float(z["ny"]); k = int(np.ceil(S.ny / w - 1e-9)); assert int(z["nx"]) == S.nx and float(z["h"]) == s.h
    for n, c in (("e", "ne"), ("i", "ni")):
        A, K = [], []
        for q in range(k):
            b = z[n].copy(); a = z[n]; b[:, 1], b[:, 3] = (q + 1) * w - a[:, 1] if q % 2 else q * w + a[:, 1], -a[:, 3] if q % 2 else a[:, 3]; b[:, 1] = np.clip(b[:, 1], 1e-9, k * w - 1e-9); m = b[:, 1] < S.ny; A.append(b[m]); K.append(z["cold"][m] if n == "e" else m[m])
        a = np.concatenate(A); setattr(S, c, len(a)); s.a[n][:len(a)] = a
        if n == "e": s.a["cold"][:len(a)] = np.concatenate(K)
    lib.deposit(S); S.qa = -s.a["rho"].sum(); s.a["phil"][:] = s.a["phi"]; return s
here = Path(__file__).resolve().parent; sys.path.insert(0, str(here / "pic4r")); from pic2d import *
out, W, start, us = sys.argv[1], float(sys.argv[2]) * 1e-3, sys.argv[3], float(sys.argv[4]); O = dict(a.split("=") for a in sys.argv[5:]); t0 = time.time(); f = Path("/path/to/limen/sim/runs") / f"006/start_{start}_t2.5.npz"
z = np.load(f); h = float(z["h"]); ppc = int(O.get("ppc", 64)); vt, cs = np.sqrt(QE * 20 / ME), np.sqrt(QE * 20 / AMU); nui = 3 * cs / .1 * float(O.get("nui", 1)); w = W / 2; seed = int(O.get("seed", 11)); dt = h / 1.25e-4 * 8e-12
s = Run2D(.05, w + float(O.get('side', 10)) * 1e-3, h, dt, ppc, tem=2.5, gamma=float(O.get('g', 1.5)), nue=8 * vt / .1, nui=nui, seed=seed); load_any(s, f); s.geometry(w, True, joint=.5e-3); s.share(); S = s.S; S.xrep = float(O.get("xrep", 12.5)) * 1e-3 / h; S.xel = float(O.get("xel", O.get("xrep", 12.5))) * 1e-3 / h; H, F, P = [], [], []; HIT = []; NI = []   # true hits per record (strip: hot, emitted, ions; neighbour: hot, emitted, ions) and ion density per record

if "vset" in O: S.fixb = 1; S.vset = float(O["vset"]) / S.volt
s.count(1)
S.refl = int(O.get("refl", 0))      # sprint 017: 1 = held ions are turned back at the strip edge
if "from" in O:
    s.resume(Path(O["from"])); s.t = 0.; lib.mark(S)      # sprint 017: goes on from the end state of an earlier run; all records start new here
NAMES = "t wall neighbour dip held redraw born to_strip edge flight cold_local resid a_hot b_hot a_back b_back a_ion b_ion a_emit b_emit qa qb cold_peak top ends".split(); far = s.shape[0] // 2; mid = max(1, round(w / 2 / h)); ten = round(1e-2 / h); ni, ne, nc = [], [], []; every = round(float(O.get("follow", 4)) * 10); Q = []; far10 = round(12.5e-3 / h); js = round(w / h)
for k in range(round(us * 10)):
    if k == 0 or (round(us * 10) - k) % every == 0: s.a["st"][:S.ni] = s.a["st"][:S.ni] & 1; s.a["st"][:S.ni] |= s.a["st"][:S.ni] << 1; group = max(1, int((s.a["st"][:S.ni] & 2).sum() // 2)); since = s.t          # the ions held now are followed as a group; the last group gets the full time
    parts = []
    for _ in range(10):
        g = s.go(1e-8); g["left"] = int((s.a["st"][:S.ni] & 2).sum() // 2) / group; parts.append(g); u = g["phi"]; v = u[far:].mean(); Q.append((s.t, -v, g["vb"] - v, u[1:far10, :mid].mean(1).min(), g["trap"][0, :js].sum() / ppc, s.t - since, g["left"], *g["fast"].ravel(), g["cold_local"])); assert g["code"] == 0, g["code"]
    o = dict(parts[-1])
    for q in ("phi", "ni", "ne", "ncold", "vb"): o[q] = sum(g[q] for g in parts) / 10
    for q in ("trap", "cur"): o[q] = sum(g[q] for g in parts)
    o["trap"][0] /= 10; o["cold_peak"] = max(g["cold_peak"] for g in parts); o["cold_local"] = o["ncold"].max(); p = o["phi"]; b = p[far:].mean(); q = o["trap"]
    H.append((s.t, -b, o["vb"] - b, p[1:ten, :mid].mean(1).min(), q[0, :js].sum() / ppc, q[1].sum() / ppc, q[2].sum() / ppc, q[3].sum() / ppc, q[4, js] / ppc, q[5].sum() / ppc, o["cold_local"], o["resid"], *(o["cur"] / ppc), o["qa"] / ppc, o["qb"] / ppc, o["cold_peak"], p[-9:].mean() - b, q[6].sum() / ppc))
    HIT.append([sum(g[a] for g in parts) / ppc for a in ("hit_ea", "hit_ca", "hit_ia", "hit_eb", "hit_cb", "hit_ib")]); NI.append(o["ni"].astype(np.float32)); F.append(q[:, :js + 1] / ppc); P.append(p.astype(np.float32)); ni.append(o["ni"].astype(np.float32)); ne.append(o["ne"].astype(np.float32)); nc.append(o["ncold"].astype(np.float32)); assert o["code"] == 0, o["code"]
    if k % 5 == 4 or k == round(us * 10) - 1:
        a = np.array(H[-5:]); g = a[:, 5:10].sum(0) / (a[:, 4].mean() * nui * len(a) * 1e-7 + 1e-12); print(f"{out} refl {S.refl} turned back {S.nrefl} | {s.t * 1e6:.1f} us [{time.time() - t0:.0f}s] strip {a[:, 1].mean():.2f} V, neighbour {a[:, 2].mean():.2f} V, dip {a[:, 3].mean():.2f} V, held {a[:, 4].mean() * (h * 1e3) ** 2:.1f} N0 mm2 | per held ion / nu_i: redraw {g[0]:.2f} born {g[1]:.2f} in flight {g[4]:.2f} to strip {g[2]:.2f} past the edge {g[3]:.2f} | local emitted density {a[:, 10].max():.2f} of {o['cold_limit']:.2f}", flush=True)
        np.savez(here / f"{out}.npz", H=np.array(H), names=NAMES, flows=np.array(F), phi=np.array(P), ni=np.array(ni[-20:]).mean(0), ne=np.array(ne[-20:]).mean(0), ncold=np.array(nc[-20:]).mean(0), h=h, w=w, nui=nui, limit=o["cold_limit"], ppc=ppc, fast=np.array(Q), hits=np.array(HIT), nis=np.array(NI)); ni, ne, nc = ni[-20:], ne[-20:], nc[-20:]
s.dump(here / f"{out}_end.npz"); json.dump(dict(argv=sys.argv[1:], dt=dt, h=h, seed=seed, us=us), open(here / f"{out}.json", "w"))
