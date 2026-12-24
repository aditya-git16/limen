"""Checks of the pic2d patch on a small fast case (20 x 10 mm, 0.25 mm cells). Each line must say ok."""
import sys, time; from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src")); from pic2d import *
h, dt, ppc = .25e-3, 16e-12, 48; vt, cs = np.sqrt(QE * 20 / ME), np.sqrt(QE * 20 / AMU); say = lambda n, ok, t: print(f"{'ok  ' if ok else 'FAIL'} {n}: {t}", flush=True); t0 = time.time()
def make(xrep, vset=None, seed=3, how=1):
    s = Run2D(.02, .01, h, dt, ppc, .005, True, gamma=1.5, nue=8 * vt / .1, nui=3 * cs / .1, seed=seed, tem=4.).geometry(.005, True, joint=.5e-3).fill(); s.S.xrep = xrep / h; s.count(how)
    if vset is not None: s.S.fixb = 1; s.S.vset = vset / s.S.volt
    return s
s = make(.01, -45.); s.go(6e-7); S = s.S; M = S.ny + 1; col = lambda: np.bincount(s.a["i"][:S.ni, 1].astype(int)[s.a["st"][:S.ni]  & 1 == 1], minlength=M)
n0 = col(); o = s.go(3e-7); n1 = col(); f = o["trap"]; exp = f[1] + f[2] - f[3] + f[5] + f[4] - np.append(f[4][1:], 0); w = int(S.ysrc)
say("plate held at its set voltage", abs(o["vb"] + 45) < 1e-6, f"{o['vb']:.6f} V, asked -45"); say("charge balance", o["resid"] < 1e-6, f"{o['resid']:.1e} particles")
say("ledger closes in every column of the strip", np.array_equal((n1 - n0)[:w], exp[:w].astype(int)), f"held {n0.sum()} -> {n1.sum()}; flows: redraw {f[1].sum():.0f}, born {f[2].sum():.0f}, hit strip {f[3].sum():.0f}, past the edge {f[4][w]:.0f}, in flight {f[5].sum():.0f}")
def recount(s):
    """Held ions counted again from the definition, without the C code: column by column, the rims of the well and the energy."""
    S = s.S; P = s.a["phil"].reshape(s.shape); x, y, u, v = s.a["i"][:S.ni].T; a, b = np.minimum(x.astype(int), S.nx - 1), np.minimum(y.astype(int), S.ny - 1); f, g = x - a, y - b; ph = P[a, b] * (1 - f) * (1 - g) + P[a, b + 1] * (1 - f) * g + P[a + 1, b] * f * (1 - g) + P[a + 1, b + 1] * f * g; far, rim = np.zeros(S.ny + 1), np.zeros(S.ny + 1)
    for k in range(S.ny + 1): q = P[1:(round(S.xrep) if S.xrep > 0 else S.nx) + 1, k]; m = q.argmin(); rim[k] = min(0., q[m:].max()); far[k] = 0 if rim[k] - q[m] <= .1 / S.volt else 1 + m + np.argmax(q[m:] >= rim[k])
    return (y < S.ysrc) & (x < far[b]) & (.5 * (u * u + v * v) / S.ai + ph < rim[b]), far, rim * S.volt
mine, xb, _ = recount(s); d = (mine != (s.a["st"][:S.ni] == 1)).sum(); say("held flag agrees with a separate recount", d <= .01 * max(1, mine.sum()), f"{d} of {mine.sum()} differ (the running mean moves one step on)")
say("no ion is born held when ions return at x > 10 mm", f[2].sum() == 0, f"{f[2].sum():.0f}; outer edge of the trap at most {xb[:w].max() * h * 1e3:.2f} mm")
say("whole strip at one potential", np.abs(s.a["phi"].reshape(s.shape)[0, :w + 1]).max() * S.volt < 1e-9, "wall nodes from the middle to the edge are 0")
e = s.a["e"][:S.ne][s.a["cold"][:S.ne] == 1]; say("emitted electrons counted per cell", o["cold_local"] > 0, f"highest cell over the strip {o['cold_local']:.2f} N0, averaged over the whole row {o['cold']:.2f} N0")
s = make(.01, -45.); s.go(1.8e-6); g = s.go(3e-7)["trap"]; say("once steady, redraws make what the edge loses", abs(g[5].sum()) < .05 * g[1].sum() and abs(g[1].sum() - g[4][w]) < .05 * g[1].sum(), f"redraw {g[1].sum():.0f}, edge {g[4][w]:.0f}, in flight {g[5].sum():.0f}")
# both plates floating: the counted currents must be the charge changes, and close
s = make(.01); s.go(6e-7); S = s.S; q0 = S.qa, S.qb; o = s.go(3e-7); c = o["cur"]; da, db = S.qa - q0[0], S.qb - q0[1]; say("currents equal the charge change of each floating plate", abs(c[::2].sum() - da) + abs(c[1::2].sum() - db) < 1e-6, f"strip {c[::2].sum():.3f} and {da:.3f}, neighbour {c[1::2].sum():.3f} and {db:.3f}")
say("floating plates close", abs(da / c[0]) < .02 and abs(db / c[1]) < .1, f"net / hot arrivals: strip {100 * abs(da / c[0]):.2f}%, neighbour {100 * abs(db / c[1]):.2f}% ({abs(c[1]):.0f} hot arrivals there)")
# electrons nearer than xel keep their speeds: at rest, no field, one step
s = Run2D(.02, .01, h, dt, ppc, None, False, nue=8 * vt / .1, seed=9); S = s.S; S.xel = .01 / h; m = 150000; r = np.random.default_rng(1); s.a["e"][:m] = np.c_[r.uniform(1, S.nx - 1, m), r.uniform(1, S.ny - 1, m), np.zeros((m, 2))]; s.a["i"][:m] = s.a["e"][:m]; s.a["cold"][:m] = 1; S.ne = S.ni = m; lib.deposit(S)
x0 = s.a["e"][:m, 0].copy(); red = np.zeros(m, bool)
for _ in range(20): s.a["ex"][:] = s.a["ey"][:] = 0; s.go(dt, 1); red |= s.a["cold"][:m] == 0
say("emitted electrons are redrawn only beyond xel", red[x0 < S.xel - 20].sum() == 0 and abs(red[x0 > S.xel + 20].mean() / (1 - (1 - S.pe) ** 20) - 1) < .1, f"{red[x0 < S.xel - 20].sum()} nearer; beyond {red[x0 > S.xel + 20].mean():.4f} of them, expected {1 - (1 - S.pe) ** 20:.4f}")
# every way across the strip's edge and the trap's edge, with half of the ions redrawn: one step, no field, a made-up potential
s = Run2D(.02, .01, h, dt, ppc, .005, True, tem=4., seed=2).geometry(.005, True, joint=.5e-3); S = s.S; js = int(S.ysrc); m = 60000; r = np.random.default_rng(4); S.pi = .5; S.vti = .4; E = s.a["i"]; E[:m] = np.c_[r.uniform(3, 14, m), r.uniform(js - 2, js + 2, m), r.uniform(-.9, .9, (m, 2))]; S.ne, S.ni = 0, m; lib.deposit(S)
s.a["phil"][:] = np.repeat(np.where(np.arange(S.nx + 1) < 10, -.15 / S.ai, 1. / S.ai), S.ny + 1); s.a["phil"][:S.ny + 1] = 0; s.count(1); s.a["ex"][:] = s.a["ey"][:] = 0; v0, y0, was = E[:m, 2:].copy(), E[:m, 1].copy(), s.a["st"][:m].copy(); n0 = np.bincount(y0[was == 1].astype(int), minlength=S.ny + 1)
g = s.go(dt, 1)["trap"]; n1 = np.bincount(E[:m, 1][s.a["st"][:m] == 1].astype(int), minlength=S.ny + 1); e = g[1] + g[2] - g[3] + g[5] + g[4] - np.append(g[4][1:], 0); into = (y0 >= js) & (E[:m, 1] < js); say("ledger closes for ions crossing the edge while being redrawn", np.array_equal((n1 - n0)[:js], e[:js].astype(int)) and s.S.ni == m, f"{into.sum()} ions came in, {(into & (np.abs(E[:m, 2:] - v0).max(1) > 1e-9)).sum()} of them redrawn in that step, largest column error {np.abs((n1 - n0)[:js] - e[:js]).max():.0f}")
# made-up wells with known rims: the flag set by the C code against the recount and against the answer
s = Run2D(.02, .01, h, dt, ppc, .005, True, tem=4., seed=2).geometry(.005, True, joint=.5e-3); S = s.S; m = 60000; r = np.random.default_rng(5); s.a["i"][:m] = np.c_[r.uniform(0, S.nx, m), r.uniform(0, S.ny, m), r.normal(0, 3 * S.vti, (m, 2))]; S.ne, S.ni = 0, m; X = np.arange(S.nx + 1); S.xrep = 40
def recount(s):
    S = s.S; P = s.a["phil"].reshape(s.shape); x, y, u, v = s.a["i"][:S.ni].T; a, b = np.minimum(x.astype(int), S.nx - 1), np.minimum(y.astype(int), S.ny - 1); f, g = x - a, y - b; ph = P[a, b] * (1 - f) * (1 - g) + P[a, b + 1] * (1 - f) * g + P[a + 1, b] * f * (1 - g) + P[a + 1, b + 1] * f * g; far, rim = np.zeros(S.ny + 1), np.zeros(S.ny + 1)
    for k in range(S.ny + 1): q = P[1:(round(S.xrep) if S.xrep > 0 else S.nx) + 1, k]; n = q.argmin(); rim[k] = min(0., q[n:].max()); far[k] = 0 if rim[k] - q[n] <= .1 / S.volt else 1 + n + np.argmax(q[n:] >= rim[k])
    return (y < S.ysrc) & (x < far[b]) & (.5 * (u * u + v * v) / S.ai + ph < rim[b]), far, rim * S.volt
for name, X0, V0, far, rim in (("recovers above the strip", [0, 8, 16, 80], [0, -1, 1, 9], 12, 0.), ("recovers only to -0.2 V", [0, 8, 16, 80], [0, -1, -.2, -.2], 16, -.2), ("falls all the way", [0, 8, 80], [0, -1, -2], 0, -1 - 32 / 72), ("shallower than the ions are warm", [0, 8, 16, 80], [0, -.08, 0, 0], 0, 0.), ("rises on slowly, below the strip, far beyond the return line", [0, 8, 16, 80], [0, -1, -.2, -.1], 40, -.1625), ("reaches into flat plasma that rises only beyond the return line", [0, 8, 40, 80], [0, -1.2, -1.2, -.5], 0, -1.2), ("starts with a rise", [0, 2, 8, 16, 80], [0, .5, -1, 1, 9], 12, 0.)):
    s.a["phil"][:] = np.repeat(np.interp(X, X0, V0) / S.volt, S.ny + 1); s.count(1); mine, xb, lev = recount(s); d = (mine != (s.a["st"][:m] == 1)).sum(); say(f"well that {name}" if name[0] in "rfs" and "shallower" not in name else "well shallower than the ions are warm", d == 0 and (xb == far).all() and np.allclose(s.a["xb"], far) and np.allclose(s.a["lev"] * S.volt, rim, atol=1e-9), f"{mine.sum()} held, {d} differ; rim {rim} V, far end at cell {far}")
# peak of emitted electrons in one cell, and the quick voltages: against a recount after every single step
s = make(.01); s.go(1.2e-7); S = s.S; bad = low = 0; worst = 0.
for _ in range(25):
    o = s.go(dt, 1); e = s.a["e"][:S.ne][s.a["cold"][:S.ne] == 1]; k = np.bincount(e[:, 0].astype(int) * S.ny + e[:, 1].astype(int)); bad += k.max() != round(o["cold_peak"] * ppc); low = max(low, k.max()); p = s.a["phi"].reshape(s.shape) * S.volt; v = p[S.nx // 2:].mean(); n = round(S.ysrc / 2); q = p[1:round(S.xrep), :n].mean(1); m = q.argmin()
    worst = max(worst, np.abs(o["fast"][:, 0] - [-v, S.vb * S.volt - v, q[m], min(-q[m], q[m:].max() - q[m])]).max())
say("densest cell agrees with a recount after each step", bad == 0, f"{bad} of 25 steps differ; up to {low} electrons in a cell"); say("quick voltages agree with a recount", worst < 1e-9, f"largest difference {worst:.1e} V")
s = Run2D(.02, .01, h, dt, ppc, .005, True, tem=4., seed=2).geometry(.005, True, joint=.5e-3); S = s.S; s.count(1); m = 300; s.a["e"][:m] = np.c_[np.full(m, 5.5), np.full(m, S.ysrc + 6.5), np.zeros((m, 2))]; s.a["cold"][:m] = 1; S.ne, S.ni = m, 0; lib.deposit(S); s.a["ex"][:] = s.a["ey"][:] = 0; k = s.go(dt, 1)["cold_peak"] * ppc; say("a dense cell beside the strip is seen too", round(k) == m, f"{k:.0f} of {m} electrons")
s = make(.01); s.go(1.2e-7); o = s.go(20 * dt, 1); f = o["fast"]; say("spread and range make sense", bool((f[:, 2] <= f[:, 0]).all() and (f[:, 0] <= f[:, 3]).all() and (f[:, 1] <= (f[:, 3] - f[:, 2]) / 2 + 1e-9).all()), f"wall {f[0].round(2)}")
# the followed group only shrinks, and is what is left of the ions held at the start
s = make(.01, -45.); s.go(6e-7); S = s.S; s.a["st"][:S.ni] = (s.a["st"][:S.ni] & 1) * 3; k = [int((s.a["st"][:S.ni] & 2).sum() // 2)] + [(s.go(5e-8), int((s.a["st"][:S.ni] & 2).sum() // 2))[1] for _ in range(6)]; say("a followed group only shrinks", all(np.diff(k) < 0) and not ((s.a["st"][:S.ni] & 3) == 2).any(), f"left {k}")
# single impacts across the joint
s = Run2D(.02, .01, h, dt, ppc, .005, True, gamma=0., tem=4.).geometry(.005, True, joint=.5e-3); S = s.S; worst = 0
for y in (19.5, 20.5, 21.25, 22., 23.75, 24.5, 30.2):
    S.ne = S.ni = 0; S.qa = S.qb = 0; s.a["e"][0] = (.05, y, -.5, 0.); s.a["cold"][0] = 0; S.ne = 1; S.qa = 1.; lib.deposit(S); q = s.go(dt, 1)["cur"]; b = np.interp(y, np.arange(S.ny + 1), s.a["g"]); worst = max(worst, abs(q[1] + b), abs(q[0] + 1 - b))
say("one electron on the joint is shared as the plate voltage is", worst < 1e-2, f"largest error {worst:.1e} of a charge over 7 places")
# stop and go on
import tempfile, os
s = make(.01, seed=5); s.go(1e-7); p = tempfile.mkdtemp() + "/d.npz"; s.dump(p); a1 = s.go(5e-8)["phi"]; r2 = make(.01, seed=5).resume(p); a2 = r2.go(5e-8)["phi"]; os.remove(p); say("a run stopped and resumed goes on exactly", np.array_equal(a1, a2), f"largest difference {np.abs(a1 - a2).max():.1e} V")
s = make(0., None); s.go(6e-7); o = s.go(3e-7); say("with uniform return some ions are born held", o["trap"][2].sum() > 0, f"{o['trap'][2].sum():.0f}"); print(f"{time.time() - t0:.0f} s")
