"""Marks of entry 107. judge_clean.py OUT old_voltage old_voltage_against_the_mirror"""
import sys; from pathlib import Path
import numpy as np
def judge(z, old, old2, show=print):
    N = [str(n) for n in z["names"]]; H = z["H"][-20:]; c = lambda n: H[:, N.index(n)]; half = lambda q: (q[:10].mean(), q[10:].mean()); h, nui, limit = float(z["h"]), float(z["nui"]), float(z["limit"]); t = z["H"][-1, 0] * 1e6; P = z["phi"][-20:]
    # shape from time averages of each half: depth against the strip and against the best recovery inside 12.5 mm, where no ions are put back; back: the potential climbs above the strip's value there
    mid = max(1, round(float(z["w"]) / 2 / h)); ten = round(12.5e-3 / h); prof = [P[a].mean(0)[:, :mid].mean(1) for a in (slice(0, 10), slice(10, 20))]; low = [1 + int(np.argmin(p[1:ten])) for p in prof]
    D = [min(-p[i], p[i:ten].max() - p[i]) for p, i in zip(prof, low)]; back = all(p[i:ten].max() > 0 for p, i in zip(prof, low)); every = np.array([-a[low[1], :mid].mean() for a in P])
    w, b, k = half(c("wall")), half(c("neighbour")), half(c("held")); W = c("wall").mean(); W2 = (c("wall") - c("top")).mean(); down = (W < -2, W2 < -2); I = z["flows"][-20:, 0, :mid].sum(1).mean(); inside = I * (h * 1e3) ** 2 > .05 and I > .1 * c("held").mean(); empty = not inside and (max(k) * (h * 1e3) ** 2 < .05 or not any(down)); flat = empty or max(D) < .3          # ions held only near the edge do not matter once the strip is no longer low
    js = round(float(z["w"]) / h); A = z["H"]; deep = A[:, N.index("wall")] < -2; reach = bool((z["phi"][deep, ten, :js] < 0).any() or A[:, N.index("born")].sum() > 0)          # at any time while the strip was low: the well reached the zone where ions are put back
    peak = A[:, N.index("cold_peak")].max(); thick = max(z["fast"][:, 23].max(), A[:, N.index("cold_local")].max()); noise = 5 * np.sqrt(limit / float(z["ppc"])); born = c("born").sum()
    # quick records: each 10 ns row holds mean, spread, smallest, largest over moments 80 ps apart, for the wall (7), the neighbour (11) the lowest point (15) and the depth of the well against the lower of its rims (19)
    F = z["fast"][-200:]; quick = [np.sqrt((F[:, 8 + 4 * m] ** 2).mean() + F[:, 7 + 4 * m].var()) for m in range(4)]; gone = (F[:, 21] < .3 * np.mean(D)).mean()
    # how long an ion stays held: three estimates from flows, and the time to 1/e of the last followed group
    stay = follow = None; left = 0.
    if not empty:
        g = z["fast"]; g = g[g[:, 0] > g[-1, 0] - g[-1, 5] + 5e-9]; out = g[g[:, 6] < np.exp(-1)]; follow = out[0, 5] * 1e6 if len(out) else np.inf; left = g[-1, 6];
        stay = max(c("held").mean() * 2 / max(min(c("edge").sum() + c("to_strip").sum(), c("redraw").sum() + born, c("ends").sum()), 1e-9), follow)
    q = [abs(sum(c(f"{s}_{n}").sum() for n in ("hot", "back", "ion", "emit"))) / max(abs(c(f"{s}_hot").sum()), 1e-9) for s in "ab"]
    tests = {"wall halves within 0.5 V": abs(w[0] - w[1]) < .5, "neighbour halves within 1 V": abs(b[0] - b[1]) < 1, "wall and neighbour spread under 1 V": max(c("wall").std(), c("neighbour").std()) < 1, "every 80 ps: wall spread under 1.5 V, neighbour under 3 V": quick[0] < 1.5 and quick[1] < 3, "net charge under 2% of hot arrivals, both plates": max(q) < .02,
        "dip halves within 0.2 V, or no dip": bool(flat or abs(D[0] - D[1]) < .2), "dip spread under half its depth, slow and quick, or no dip": bool(flat or max(every.std(), quick[3]) < .5 * np.mean(D)), "dip there in 98% of the 10 ns records, or no dip": bool(flat or gone <= .02),
        "held ions: halves within 5%, spread under 10%, or none": bool(empty or (abs(k[1] / k[0] - 1) < .05 and c("held").std() < .1 * c("held").mean())), "at most 5% of the followed group left at its end": bool(left <= .05), "long enough: 5 stays of a held ion, or 5 redraw times if none": t > 5 * (stay or 1e6 / nui)}
    s = all(tests.values()); dip = min(D) > .3 and inside
    main = ("no answer (not settled)" if not s else "on hold: too many emitted electrons in a cell" if thick > limit or peak > limit + noise else "on hold: the well reached the zone where ions are put back" if reach else "FAILS" if not any(down) else "on hold: a well that does not climb above the strip" if not empty and not back else "FAILS" if not dip else "on hold: depends on the reference" if not all(down) else "STANDS")
    v = "no answer" if not s else "on hold" if main.startswith("on hold") else "stands" if abs(W - old) < 1 and abs(W2 - old2) < 1 else "WITHDRAWN" if abs(W - old) >= 1 and abs(W2 - old2) >= 1 else "depends on the reference"
    show(f"to {t:.1f} us: wall {W:.2f} V (halves {w[0]:.2f}, {w[1]:.2f}), against the mirror {W2:.2f} V; neighbour {b[0]:.2f}, {b[1]:.2f} V; dip {D[0]:.2f}, {D[1]:.2f} V at {low[0] * h * 1e3:.2f}, {low[1] * h * 1e3:.2f} mm, missing in {100 * gone:.1f}% of 10 ns records; spread between 0.1 us records: wall {c('wall').std():.2f}, neighbour {c('neighbour').std():.2f}, dip {every.std():.2f} V; every 80 ps: {quick[0]:.2f}, {quick[1]:.2f}, {quick[3]:.2f} V; net charge {100 * q[0]:.2f}%, {100 * q[1]:.2f}%")
    show(f"held {c('held').mean() * (h * 1e3) ** 2:.1f} N0 mm2, over the inner half {I * (h * 1e3) ** 2:.1f}; longest stay {stay and round(stay, 2)} us (1/e of the group {follow and round(follow, 2)}), group left {100 * left:.0f}%; emitted density, whole run: 10 ns mean {thick:.2f}, limit {limit:.2f}; one moment {peak:.2f}, limit {limit + noise:.2f} N0")
    if not empty: show("per held ion / nu_i: " + ", ".join(f"{n} {c(n).sum() / (c('held').mean() * nui * 2e-6):.3f}" for n in ("redraw", "born", "flight", "to_strip", "edge")))
    for n, ok in tests.items(): show(("  yes " if ok else "  NO  ") + n)
    show(f"main result: {main} | old voltage: {v}"); return main, v
if __name__ == "__main__": judge(np.load(Path(__file__).resolve().parent / f"{sys.argv[1]}.npz"), *map(float, sys.argv[2:4]))
