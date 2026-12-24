"""Gate A: field solver order, plasma frequency, energy, charge; plus speed."""
import sys, time; sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent.parent / "src"))
import numpy as np
from pic import *
err = []
for N in (64, 128, 256):                      # phi'' = -rho with phi = sin(2 pi x)
    r = Run(1., 1. / N, 1e-12, 1, PERIODIC); x = np.arange(N + 1) / N
    r.S.volt = 1 / N ** 2; r.arr["bg"][:N + 1] = (2 * np.pi) ** 2 * np.sin(2 * np.pi * x); lib.deposit_all(r.S)
    err.append([abs(r.arr["phi"][:N + 1] - np.sin(2 * np.pi * x)).max(), abs(r.arr["E"][:N + 1] * N * r.S.volt + 2 * np.pi * np.cos(2 * np.pi * x)).max()])
err = np.array(err); print("orders phi,E:", np.log2(err[:-1] / err[1:]).round(3).tolist())
vt = np.sqrt(QE * 20 / ME); wp = np.sqrt(3.5e14 * QE ** 2 / EPS0 / ME); lam = vt / wp


def oscillate(tth, amp, periods=100, N=256, ppc=512, dt=2e-11):
    """Standing plasma wave of wavelength 2 pi lambda. tth: electron thermal speed / vT (0 = exactly cold)."""
    r = Run(2 * np.pi * lam, 2 * np.pi * lam / N, dt, ppc, PERIODIC, cap=2); S = r.S; n = N * ppc
    x0 = (np.arange(n) + .5) / ppc; S.nh = n; S.q0 = -n
    r.arr["xh"][:n] = (x0 + amp * lam / r.dx * np.sin(2 * np.pi * x0 / N)) % N; r.arr["bg"][:N + 1] = ppc
    lib.fill_gauss(S, S.vh, n, S.vte * tth, 0.); lib.deposit_all(S); lib.half_back(S)
    k = C.c_double(); f = C.c_double(); H = []; T = 2 * np.pi / wp; every = max(1, int(T / dt / 40)); c = np.cos(2 * np.pi * np.arange(N) / N)
    for i in range(int(periods * T / dt) // every):
        lib.run(S, every); lib.energy(S, k, f); H.append(((i + 1) * every * dt, k.value + f.value * abs(S.ae), 2 * (c @ r.arr["phi"][:N]) / N))
    t, tot, a = np.array(H).T; z = np.where(a[1:] * a[:-1] < 0)[0]; tz = t[z] - a[z] * (t[1] - t[0]) / (a[z + 1] - a[z])
    fe = np.pi / (np.polyfit(np.arange(len(tz)), tz, 1)[0]) / (wp * np.sqrt(1 + 3 * tth ** 2)) - 1
    ex = np.ptp(tot) / tot[0]
    print(f"thermal {tth}, amplitude {amp}, dx/debye {r.dx / lam / tth if tth else np.inf:.2f}, {periods} periods: frequency error {fe:.1e}, energy excursion {ex:.1e}, charge residual {S.max_res / n:.0e}")
    return fe, ex


oscillate(0, 1e-3, 10); oscillate(0, 1e-3)          # exactly cold: grid heating is expected
f1, e1 = oscillate(.03, .05); f2, e2 = oscillate(.1, .1)
assert max(abs(f1), abs(f2), e1, e2) < .01, "plasma oscillation gate"
r = Run(.05, 50e-6, 2.5e-12, 200, gamma=.94, nue=8 * vt / .1).fill(); t = time.time(); r.go(5e-9); print(f"{(time.time() - t) / (2000 * 4e5) * 1e9:.2f} ns per particle step", r.limits())
