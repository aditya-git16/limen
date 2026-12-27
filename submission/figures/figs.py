"""Build the six manuscript figures with Python, NumPy, Matplotlib and LaTeX.
Read saved diagnostics only. Run from any directory with the repository intact.
"""

from pathlib import Path
import hashlib
import json
import re
import os
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse, Polygon, Arc, Circle
from matplotlib.colors import BoundaryNorm, ListedColormap

OUT = Path(__file__).resolve().parent
ROOT = Path(os.environ.get("ROOT", OUT.parents[1]))
W = ROOT / "work/sprint_017_full_solution"
RAD = W / "s1_radial"
STR = W / "s2_strip"
DISC = W / "s5_disc"
PL = W / "s7_plane"
OPEN = ROOT / "work/sprint_016_complete_solution/track12_strip_delay/r40.npz"
VERIFY = ROOT / "verify/019_codex_radial_v2"
blind = (ROOT / "verify/018_codex_unified_rule/BLIND_RESULTS_018.md").read_text()
blue, red, green, ink = "#005a99", "#bd4300", "#007861", "#172330"
ice, sand, mint = "#e5f2fb", "#fff0d9", "#e6f4ec"
plt.rcParams.update(
    {
        "text.usetex": True,
        "font.family": "serif",
        "font.serif": ["Computer Modern Roman"],
        "font.size": 9,
        "axes.titlesize": 10,
        "axes.titlelocation": "left",
        "axes.titlepad": 6,
        "axes.linewidth": 0.75,
        "axes.edgecolor": ink,
        "lines.linewidth": 1.25,
        "lines.markersize": 4,
        "xtick.top": True,
        "ytick.right": True,
        "legend.fontsize": 8,
        "legend.frameon": False,
        "legend.handlelength": 1.8,
        "legend.columnspacing": 1.35,
    }
)
for axis in "xy":
    for k, v in dict(
        direction="in",
        labelsize=8,
        **{"minor.visible": True, "major.size": 4, "minor.size": 2},
    ).items():
        plt.rcParams[axis + "tick." + k] = v


def save(f, name):
    for ext in ["pdf", "png"]:
        f.savefig(
            OUT / (name + "." + ext), dpi=300, bbox_inches="tight", pad_inches=0.045
        )
    plt.close(f)


def note(a, x, y, s, color=ink, **kw):
    a.text(x, y, s, ha="center", va="center", fontsize=8, color=color, **kw)


def pointer(a, pt, txt, s, c=ink):
    a.annotate(
        s,
        pt,
        txt,
        ha="center",
        va="center",
        fontsize=8,
        color=c,
        arrowprops=dict(arrowstyle="->", lw=0.75, color=c),
    )


def shade(a, left, r, c):
    a.axvspan(left, r, fc=c, lw=0, zorder=-3)


def zero(a):
    a.axhline(0, color=ink, lw=0.55, zorder=0)


def repeat(n):
    return [
        float(x) for x in re.findall(r"^\|" + n + r"\|\d+\|\d+\|([^|]+)", blind, re.M)
    ]


def profile(path, start):
    with np.load(path) as z:
        t, v = z["H"][:, :2].T
        phi = z["PH"][t > start].mean(0, dtype=float)
    # PH is already referred to the plasma in the stored solver output.
    return np.linspace(0, 50, len(phi)), phi, t, v


def mechanism():
    f = plt.figure(figsize=(7.1, 4.1))
    g = f.add_gridspec(2, 5, height_ratios=[2.1, 1], hspace=0.57, wspace=0.10)
    a = f.add_subplot(g[0, :])
    a.set_title(r"(a) Mean potential normal to the emitting wall ($x=0$)")
    x, p, *_ = profile(PL / "runs/A4_h.npz", 6)
    y, q, *_ = profile(PL / "runs/A9_h.npz", 6)
    i = p.argmin()
    D = x[i + np.where(p[i:] >= p[0])[0][0]]
    shade(a, 0, D, sand)
    shade(a, 25, 50, ice)
    zero(a)
    a.plot(x, p, color=blue)
    a.plot(y, q, color=red)
    a.hlines(p[0], 0, D, ls=":", color=ink, lw=0.8)
    a.plot(0, p[0], "o", color=blue, clip_on=False)
    a.annotate("", (0, -3.85), (D, -3.85), arrowprops=dict(arrowstyle="<->", lw=0.8))
    note(a, D / 2, -3.15, r"Trapped ions, $x<D$")
    note(a, D / 2, -1.95, r"Capture $\nu_{\rm i}$, removal $\nu_{\rm loss}$")
    pointer(a, (x[i], p[i]), (8, -7.65), r"Virtual cathode $\phi_{\min}$")
    pointer(a, (0, q[0]), (8, 2.9), "Inverse sheath (A9)", red)
    pointer(a, (21, np.interp(21, x, p)), (28, -5.6), "SCL sheath (A4)", blue)
    note(a, 37.5, 2.85, r"Outer plasma $x\geq L/2$, reference $\bar\phi_{\rm pl}$")
    a.set(
        xlim=(0, 50),
        ylim=(-8.6, 4.3),
        xlabel=r"$x$ (mm)",
        ylabel=r"$\phi-\bar\phi_{\rm pl}$ (V)",
    )
    for j, title in enumerate(["Plane", "Cylinder", "Sphere", "Strip", "Disc"]):
        electrode(f.add_subplot(g[1, j]), j, title)
    save(f, "fig1_mechanism")


def electrode(a, j, title):
    """Vector engineering views. Dimensions are symbolic, not orbit data."""
    a.axis("off")
    a.set_aspect("equal")
    a.set(xlim=(-1.15, 1.15), ylim=(-1, 1))
    note(a, 0, 1.13, "(" + "bcdef"[j] + ") " + title)
    face, side, metal = "#c9e1ef", "#86b6d0", "#d2d6d9"

    def line(x, y, u, v, ls="-", c=ink):
        a.plot([x, u], [y, v], ls, color=c, lw=0.65, zorder=4)

    def poly(points, fc):
        a.add_patch(Polygon(points, fc=fc, ec=ink, lw=0.7, joinstyle="round"))

    def arrow(start, end, color=ink, both=False):
        a.annotate(
            "",
            end,
            start,
            arrowprops=dict(
                arrowstyle="<->" if both else "-|>",
                lw=0.72 if color == ink else 1.05,
                color=color,
                shrinkA=0,
                shrinkB=0,
                mutation_scale=6 if color == ink else 8,
            ),
        )

    if j == 0:
        # Parallel boundaries, seen obliquely. Dashed boundary is the symmetry plane.
        for x in [-0.78, 0.48]:
            corners = [(x, -0.64), (x + 0.37, -0.37), (x + 0.37, 0.83), (x, 0.56)]
            if x < 0:
                poly([(x - 0.1, -0.65), (x, -0.64), (x, 0.56), (x - 0.1, 0.56)], side)
                poly(corners, face)
            else:
                a.add_patch(Polygon(corners, fill=False, ec=ink, lw=0.7, ls="--"))
        line(-0.78, -0.64, -0.78, -0.94)
        line(0.48, -0.64, 0.48, -0.94)
        arrow((-0.78, -0.81), (0.48, -0.81), both=True)
        note(a, -0.15, -0.64, "$L$")
    elif j in [1, 2]:
        # Cylinder in orthographic projection, sphere with hidden rear equator.
        cx = -0.41
        radius = 0.48
        if j == 1:
            h = 0.51
            b = 0.20
            t = np.linspace(np.pi, 2 * np.pi, 100)
            poly(
                list(zip(cx + radius * np.cos(t), -h + b * np.sin(t)))
                + [(cx + radius, h), (cx - radius, h)],
                face,
            )
            a.add_patch(
                Ellipse((cx, h), 2 * radius, 2 * b, fc="#e5f1f8", ec=ink, lw=0.75)
            )
            a.add_patch(
                Arc(
                    (cx, -h),
                    2 * radius,
                    2 * b,
                    theta1=0,
                    theta2=180,
                    ls="--",
                    lw=0.55,
                    color=blue,
                )
            )
            line(cx, -0.85, cx, 0.86, "-.", blue)
            line(0.92, -0.76, 0.92, 0.76, "--")
        else:
            a.add_patch(Circle((cx, 0), radius, fc=face, ec=ink, lw=0.8))
            for start, ls in [(0, "--"), (180, "-")]:
                a.add_patch(
                    Arc(
                        (cx, 0),
                        2 * radius,
                        0.26,
                        theta1=start,
                        theta2=start + 180,
                        color=blue,
                        lw=0.6,
                        ls=ls,
                    )
                )
            a.add_patch(
                Arc(
                    (cx, 0),
                    2.66,
                    2.66,
                    theta1=-36,
                    theta2=36,
                    color=ink,
                    lw=0.7,
                    ls="--",
                )
            )
        a.plot(cx, 0, "+", color=ink, ms=4, mew=0.65)
        arrow((cx, 0), (cx + radius, 0))
        note(a, cx + 0.23 if j == 1 else cx + 0.05, 0.15 if j == 1 else 0.31, "$R$")
        arrow((cx + radius, 0), (0.92, 0), both=True)
        note(a, 0.49, 0.19, "$L$")
    else:
        # Finite electrodes are flush with the adjoining rails or annulus.
        if j == 3:

            def project(u, v):
                return (u * 0.74 + v * 0.31, -u * 0.175 + v * 0.55)

            for x1, x2, colour in [
                (-1, -0.78, metal),
                (-0.78, -0.64, "white"),
                (-0.64, 0.64, face),
                (0.64, 0.78, "white"),
                (0.78, 1, metal),
            ]:
                poly(
                    [project(x1, -1), project(x2, -1), project(x2, 1), project(x1, 1)],
                    colour,
                )
            line(*project(0, -1.1), *project(0, 1.1), "-.", blue)
            arrow(project(0.24, 0), project(0.94, 0), red)
            arrow(project(-0.24, 0), project(-0.94, 0), red)
        else:
            for r, c in [(1.06, metal), (0.84, "white"), (0.73, face)]:
                a.add_patch(Ellipse((0, 0), 2 * r, 1.18 * r, ec=ink, fc=c, lw=0.72))
            line(0, -0.77, 0, 0.85, "-.", blue)
            for sign in [-1, 1]:
                arrow((sign * 0.32, 0), (sign * 0.985, 0), red)


def planar(C):
    # Integrate the two outer parabolas over the reference interval [1/2,1].
    d = np.sqrt(2 / C)
    u = np.minimum(0.5, 1 - d)
    return 1 - C * (np.maximum(d**3 - 0.125, 0) / 3 + d * (u - u**3 / (3 * (1 - d))))


def phase():
    f = plt.figure(figsize=(7.25, 4.9))
    g = f.add_gridspec(2, 2, width_ratios=[1.55, 1], wspace=0.26, hspace=0.54)
    a = f.add_subplot(g[:, 0])
    a.set_title("(a) Planar selection")
    a.set_xscale("log")
    cut = 200 / (4 + np.sqrt(11)) ** 2
    for left, r, c, s in [
        (0.85, 2, ice, "Inverse\nonly"),
        (2, cut, sand, "Positive\nwall, dip"),
        (cut, 30, mint, "SCL branch\nbistability possible"),
    ]:
        shade(a, left, r, c)
        note(a, np.sqrt(left * r), 2, s)
    for x in [2, cut]:
        a.axvline(x, ls=":", lw=0.8, color=ink)
    a.set(
        xlim=(0.85, 30),
        ylim=(-6, 2.65),
        xlabel=r"Capacity ratio $C$",
        ylabel=r"$V/V_0$",
    )
    a.set_xticks([1, 2, cut, 7, 12, 20, 30], ["1", "2", "3.736", "7", "12", "20", "30"])
    zero(a)
    c = np.geomspace(2 + 1e-8, 30, 600)
    a.plot(c, planar(c), color=ink, label="Friction model")
    a.plot([0.85, 2], [1, 1], color=blue)
    a.plot([2, 30], [1, 1], "--", color=blue, label="Inverse solution")
    data = np.loadtxt(PL / "pts.txt", usecols=(1, 2, 3, 4))
    T, gamma, q, nu = data.T
    v0 = T * np.log(gamma)
    control = q * (1.5 * nu) ** 2 * 20 / v0
    vals = re.findall(
        r"A\d+: V (\S+) \(sd (\S+);.*?solver (\S+) formula (\S+)",
        (PL / "judge_plane.txt").read_text(),
    )
    v, sd, pred, formula = np.array(vals, float).T
    assert (
        len(v) == 10 and (abs(v - pred) <= np.maximum(0.4, 0.15 * abs(pred))).sum() == 9
    )
    a.plot(
        control, pred / v0, "s", mfc="none", mec=green, ms=6.5, label="Vlasov--Poisson"
    )
    a.errorbar(
        control,
        v / v0,
        sd / v0,
        fmt="o",
        color=red,
        ms=3.5,
        lw=0.85,
        capsize=2,
        label=r"PIC $\pm 1\sigma$",
    )
    for i, n in [(3, "P1a"), (8, "P1b")]:
        a.plot(
            [control[i]] * 2,
            np.array(repeat(n)) / v0[i],
            "D",
            ms=8,
            mfc="none",
            mec=ink,
            mew=0.75,
            label="Codex PIC" if i == 3 else None,
        )
    a.legend(
        loc="lower left",
        borderaxespad=0.7,
        frameon=True,
        framealpha=1,
        edgecolor="none",
        fancybox=False,
    )
    pointer(a, (control[6], v[6] / v0[6]), (6.5, -4.1), "A7")
    # Individual cuts avoid interpolation between walls with different K and emission.
    walls = (RAD / "judge_walls.txt").read_text()
    ends = (RAD / "judge_end3.txt").read_text() + (RAD / "judge_end4.txt").read_text()
    for j, group in enumerate([["I", "J", "H"], ["B", "K", "S"]]):
        a = f.add_subplot(g[j, 1])
        a.set_title(["(b) Plane and cylinders", "(c) Spheres"][j])
        for name in group:
            if name in "IJK":
                last, ce = map(
                    float,
                    re.search(
                        "^" + name + r":.*dip down to C (\S+), solver end (\S+)",
                        walls,
                        re.M,
                    ).groups(),
                )
                initial = dict(I=9, J=24, K=40)[name]
                last = initial * 0.93 ** round(np.log(last / initial) / np.log(0.93))
                lost = last * 0.93
            else:
                last, lost, ce = map(
                    float,
                    re.search(
                        "^"
                        + name
                        + ("c" if name == "S" else "a")
                        + r":.*lost between C (\S+) and (\S+) \| solver (\S+)",
                        ends,
                        re.M,
                    ).groups(),
                )
            x = dict(I=0, J=1 / 7, H=1 / 3, B=0.1, K=1 / 7, S=0.2)[name]
            w = [0.042, 0.014][j]
            a.fill_between([x - w, x + w], 0, ce, color=ice)
            a.fill_between([x - w, x + w], ce, 15, color=mint)
            a.hlines(ce, x - w, x + w, color=blue, lw=1.6)
            a.plot(x, last, "o", color=red)
            a.plot(x, lost, "o", mfc="white", mec=red)
            note(a, x, last + 1.05, name)
            if name == "I":
                a.plot(x, 2, "_", color=ink, ms=9)
        a.set(
            xlim=[(-0.055, 0.39), (0.078, 0.222)][j],
            ylim=(0, 15),
            ylabel="$C$",
            xlabel=r"Curvature $\lambda_{\rm D}/R$",
        )
        a.set_yticks([0, 4, 8, 12])
        if not j:
            note(a, 0.166, 12, "Dip possible", green)
            note(a, 0.25, 1.3, "Inverse only", blue)
    f.legend(
        [
            plt.Line2D([], [], color=blue),
            plt.Line2D([], [], marker="o", ls="", color=red),
            plt.Line2D([], [], marker="o", ls="", color=red, mfc="white"),
        ],
        [r"$C_{\rm end}$", "Last dip", "Lost"],
        loc="upper center",
        bbox_to_anchor=(0.748, 0.015),
        ncol=3,
        handlelength=1,
        columnspacing=0.9,
    )
    save(f, "fig2_phase_diagram")


def descent(stage, exponent, control, ce):
    """Reconstruct judge_walls.py's second-half conditional means before rounding."""
    t, u, p = np.loadtxt(
        RAD / f"pic/r/W{stage}.prof.csv",
        delimiter=",",
        skiprows=1,
        usecols=(0, 1, 2),
        unpack=True,
    )
    times = np.unique(t)
    r = 7 * u[t == times[0]]
    mask = r >= 22
    weights = r[mask] ** exponent * np.gradient(r)[mask]
    duration = 6000 if stage[1:] == "0" else (3000 if control > 2 * ce else 5000)
    widths = []
    voltages = []
    for time in times[times > duration / 2]:
        q = p[t == time]
        edge = np.flatnonzero((r > 8.5) & (q > q[0]))
        widths.append((r[edge[0]] - 7) / 30 if len(edge) else 1.0)
        voltages.append(q[0] - np.average(q[mask], weights=weights))
    widths = np.array(widths)
    held = widths < 0.9
    return [
        control,
        held.mean(),
        np.mean(np.array(voltages)[held] if held.any() else voltages),
        widths[held].mean() if held.any() else 1.0,
    ]


def curved():
    f = plt.figure(figsize=(7.25, 5.38))
    gs = f.add_gridspec(3, 2, height_ratios=[1.1, 1, 1.05], hspace=0.59, wspace=0.26)
    for j, (n, ce, temp, high, title) in enumerate(
        [("J", 4.24, 0.15, 24, "Cylinder J"), ("K", 9.55, 0.25, 40, "Sphere K")]
    ):
        row = next(
            line
            for line in (RAD / "judge_walls.txt").read_text().splitlines()
            if line.startswith(n + ":")
        )
        pts = np.array(
            re.findall(r"([\d.]+):([\d.]+)/([+-][\d.]+)/([\d.]+)\(", row), float
        )
        x = high * 0.93 ** np.arange(len(pts))
        assert np.allclose(pts[:, 0], x, atol=0.051)
        raw = np.array([descent(f"{n}{i}", j + 1, c, ce) for i, c in enumerate(x)])
        assert np.all(
            np.abs(raw - pts) <= np.array([0.05001, 0.00501, 0.000501, 0.00501])
        )
        assert np.array_equal(raw[:, 1] > 0.5, pts[:, 1] > 0.5)
        pts = raw
        dip = pts[:, 1] > 0.5
        b = np.genfromtxt(
            RAD / f"br_d{j + 1}_K12.25_R7_Tem{temp}.csv", delimiter=",", names=True
        )
        b = np.sort(b[(b["D_over_L"] > 0) & (b["C"] >= ce - 0.01)], order="C")
        for i, key in enumerate(["V", "D_over_L"]):
            a = f.add_subplot(gs[i, j])
            a.set_xlim(0, high * 1.04)
            shade(a, 0, ce, ice)
            shade(a, ce, high * 1.04, mint)
            a.axvline(ce, color=ink, ls="--", lw=0.85)
            a.plot(b["C"], b[key], color=blue, label="Kinetic solver")
            for m, fc, lab in [(dip, red, "Dip present"), (~dip, "white", "Dip lost")]:
                a.plot(x[m], pts[m, i + 2], "o", ms=3.7, mec=red, mfc=fc, label=lab)
            if not i:
                a.set_title(
                    "("
                    + "ab"[j]
                    + ") "
                    + title
                    + r" $\quad C_{\rm end}="
                    + str(ce)
                    + "$"
                )
                a.set(ylim=(-0.45, 0.33), ylabel=r"$V$ ($T_{\rm e}/e$)")
                zero(a)
                note(a, ce / 2, -0.18, "Inverse", blue, rotation=90)
                note(a, 0.71 * high, 0.19, "Dip possible", green)
                if j == 0:
                    f.legend(
                        *a.get_legend_handles_labels(),
                        loc="lower center",
                        bbox_to_anchor=(0.51, 0.94),
                        ncol=3,
                    )
            else:
                a.set(ylim=(0.31, 1.08), ylabel="$D/L$", xlabel="$C$")
                note(a, ce / 2, 0.55, "Inverse", blue, rotation=90)
                note(a, 0.73 * high, 0.9, "(" + "cd"[j] + ") Dip possible", green)
    panels = gs[2, :].subgridspec(1, 3, wspace=0.22)
    data = np.array(
        [
            [float(x) for x in line.split("|")[2:7]]
            for line in (W / "final/tex/momentum_budget.txt")
            .read_text()
            .splitlines()[1:5]
        ]
    )
    # Three aligned sign-preserving comparisons, with a separate scale for each term.
    labels = [
        r"Plane, $C=6.5$",
        r"Cylinder, $C=9.3$",
        r"Sphere, $C=27$",
        r"Sphere, $C=40$",
    ]
    for i, (col, title, bounds, ticks) in enumerate(
        [
            (0, "(e) Friction", (0, 1.08), [0, 0.4, 0.8]),
            (2, "Radial pressure and inertia", (-0.64, 0.34), [-0.6, -0.3, 0, 0.3]),
            (4, "Waves", (0, 0.14), [0, 0.05, 0.1]),
        ]
    ):
        a = f.add_subplot(panels[0, i])
        a.set_title(title, fontsize=8.4, loc="center", pad=4)
        a.set(xlim=bounds, ylim=(3.55, -0.55))
        a.set_xticks(ticks)
        a.set_yticks(range(4), labels if i == 0 else [""] * 4)
        a.yaxis.set_minor_locator(plt.NullLocator())
        a.tick_params(axis="y", length=0)
        a.axvline(0, color=ink, lw=0.65)
        for k, value in enumerate(data[:, col]):
            c = red if value < 0 else blue
            a.barh(k, value, height=0.32, color=c)
            a.annotate(
                f"${value:.3f}$",
                (value, k),
                xytext=(3 if value > 0 else -3, 0),
                textcoords="offset points",
                ha="left" if value > 0 else "right",
                va="center",
                fontsize=7.3,
            )
        if i == 1:
            a.set_xlabel(r"Contribution to potential rise ($T_{\rm e}/e$)")
    save(f, "fig3_curved_physics")


def bistability():
    f, (a, b) = plt.subplots(
        1, 2, figsize=(7.2, 2.55), sharey=True, gridspec_kw={"wspace": 0.09}
    )
    for n, c in [("E2", blue), ("F2", red)]:
        x, p, t, v = profile(W / f"s3_noisefree/runs/{n}_h.npz", 4)
        a.plot(x, p, color=c)
        b.plot(t, v, color=c)
        mean = v[t > t[-1] - 4].mean()
        note(
            b,
            5.1,
            mean + 1.45,
            ("Dip start" if n == "E2" else "Inverse start") + f"  ${mean:+.2f}$ V",
            c,
        )
    for ax in (a, b):
        zero(ax)
    a.set_title("(a) Mean potential, 4--8 " + r"$\mu$s")
    b.set_title("(b) Floating potential")
    shade(a, 25, 50, ice)
    shade(b, 4, 8, ice)
    a.set(
        xlim=(0, 50),
        ylim=(-13, 4),
        xlabel="$x$ (mm)",
        ylabel=r"$\phi-\bar\phi_{\rm pl}$ or $V$ (V)",
    )
    b.set(xlim=(0, 8), xlabel=r"$t$ ($\mu$s)")
    pointer(a, (15, -0.02), (9, 2), "Inverse", red)
    pointer(a, (15, np.interp(15, *a.lines[0].get_data())), (25, -10), "SCL", blue)
    note(
        b,
        0.57,
        0.5,
        "Identical plasma, emission,\ngas and loss parameters.\nHistory selects the sheath.",
        transform=b.transAxes,
    )
    save(f, "fig4_bistability")


def strip(path):
    z = np.load(path)
    h = dict(zip(z["names"], z["H"].T))
    t = h["t"] * 1e6
    v = h["wall"]
    m = t > t[-1] - 2 + 1e-6
    loss = h["edge"][m].sum() / max(
        h["held"][m].mean() * float(z["nui"]) * m.sum() * 1e-7, 1e-9
    )
    return t, v, v[m], loss


def finite():
    f = plt.figure(figsize=(7.3, 6.3))
    g = f.add_gridspec(3, 2, hspace=0.54, wspace=0.29, height_ratios=[1, 1, 1.03])
    t, v, _, _ = strip(OPEN)
    for j, names in enumerate(
        [(STR / "c40.npz", STR / "f40.npz"), (DISC / "d40.npz", DISC / "d40m.npz")]
    ):
        a = f.add_subplot(g[0, j])
        a.set_title(["(a) Strip, 40 V", "Disc, 40 V"][j])
        if not j:
            a.plot(t - 5, v, color=blue)
            a.axvline(0, color=ink, ls=":", lw=0.8)
        for k, (path, c) in enumerate(zip(names, [blue, red])):
            z = np.load(path)
            h = z["H"]
            a.plot(h[:, 0] * 1e6, h[:, list(z["names"]).index("wall")], color=c)
            if not j:
                a.errorbar(
                    4.5 + k,
                    repeat(["P5a", "P5b"][k])[0],
                    xerr=0.5,
                    fmt="D",
                    mec=ink,
                    mfc="white",
                    ecolor=ink,
                    ms=4,
                )
        zero(a)
        a.set(
            xlim=[(-5, 6.5), (0, 5)][j],
            ylim=[(-22, 6), (-37, 7)][j],
            xlabel=r"$t$ ($\mu$s)",
            ylabel="$V$ (V)",
        )
        note(a, 0.68, 0.9, "Closed: near plasma", red, transform=a.transAxes)
        note(a, 0.68, 0.12 if not j else 0.29, "Open: SCL", blue, transform=a.transAxes)
    x = [0.5, 3, 6, 10, 40]
    runs = [strip(STR / (s + ".npz")) for s in ["a05", "a3", "a6", "a10"]] + [
        strip(OPEN)
    ]
    for j in range(2):
        a = f.add_subplot(g[1, j])
        a.set_xscale("log")
        a.set(xlim=(0.32, 58), xlabel=r"Neighbour bias $\Delta V$ (V)")
        a.set_xticks(x, ["0.5", "3", "6", "10", "40"])
        a.set_title(["(b) Strip voltage and range", "Lateral ion escape"][j])
        for xx, c in zip(x, [ice, sand, sand, mint, mint]):
            shade(a, xx / 1.25, xx * 1.25, c)
        if not j:
            a.set(ylim=(-18, 6), ylabel="$V$ (V)")
            zero(a)
            for xx, (_, _, v, loss) in zip(x, runs):
                a.errorbar(
                    xx,
                    v.mean(),
                    yerr=[[v.mean() - v.min()], [v.max() - v.mean()]],
                    fmt="o",
                    color=blue,
                    capsize=3,
                )
                print("strip", xx, v.mean(), v.min(), v.max(), loss)
            note(a, 0.62, 4, "Plasma")
            note(a, 3, 4, "Oscillatory")
            note(a, 20, 4, "SCL")
        else:
            a.plot(x, [run[-1] for run in runs], "s", color=green)
            a.set(ylabel=r"$\nu_{\rm loss}/\nu_{\rm i}$", ylim=(-0.02, 0.27))
            note(a, 0.36, 0.78, "Disc, 55 V", transform=a.transAxes)
            inset = a.inset_axes([0.13, 0.47, 0.48, 0.2])
            disc = (DISC / "judge_disc2.txt").read_text()
            vals = [
                float(re.search(k + r": V (\S+)", disc)[1]) for k in ["solver", "d55"]
            ] + repeat("P4")
            for i, (value, c, m) in enumerate(
                zip(vals, [green, red, ink], ["s", "o", "D"])
            ):
                inset.plot(value, i, m, color=c, ms=3.2)
            inset.set(
                xlim=(-45, -44.3), ylim=(-0.6, 2.6), yticks=[], xticks=[-44.8, -44.5]
            )
            inset.tick_params(labelsize=7)
            inset.set_xlabel("$V$ (V)", fontsize=7, labelpad=0)
    a = f.add_subplot(g[2, 0])
    a.set_title("(c) Bias dependence of the oscillations")
    for i, c in [(0, green), (1, red), (3, blue)]:
        t, v, *_ = runs[i]
        a.plot(t, v, color=c, lw=1, label=f"${x[i]}$ V")
    shade(a, 5, 7, ice)
    zero(a)
    a.set(xlim=(0, 7), ylim=(-20, 7), xlabel=r"$t$ ($\mu$s)", ylabel="$V$ (V)")
    a.legend(ncol=3, loc="upper left", columnspacing=0.8)
    a = f.add_subplot(g[2, 1])
    strip_field(f, a)
    save(f, "fig5_finite_electrodes")


def strip_field(f, a):
    """Read the full lateral domain of r40; no mirroring or spatial filtering."""
    digest = hashlib.sha256(OPEN.read_bytes()).hexdigest()
    assert f"{digest}  r40.npz" in (OPEN.parent / "bridge_times.log").read_text()
    with np.load(OPEN) as z:
        t = z["H"][:, 0] * 1e6
        field = z["phi"]
        h = float(z["h"]) * 1e3
        edge = float(z["w"]) * 1e3
        assert field.shape == (50, 401, 53) and h == 0.125 and edge == 5
        x = np.arange(field.shape[1]) * h
        y = np.arange(field.shape[2]) * h
        # pic_side2.py stores 100 ns block means, with time at the end of each block.
        np.testing.assert_allclose(t, np.arange(1, 51) * 0.1, atol=1e-7)
        blocks = field[(t > 3 + 1e-7) & (t <= 5 + 1e-7)].astype(float)
        assert len(blocks) == 20
        p = blocks.mean(axis=0)
        wall = z["H"][-20:, list(z["names"]).index("wall")]
        np.testing.assert_allclose(
            -blocks[:, x >= 25].mean(axis=(1, 2)), wall, atol=1e-6
        )
    # pic2d.geometry sets a 1 mm linear joint between the equipotentials.
    np.testing.assert_allclose(p[0], -40 * np.clip(y - edge, 0, 1), atol=1e-6)
    assert np.isclose(p[:, 0].min(), -0.72, atol=0.005)
    assert x[p[:, 0].argmin()] == 0.75 and round(wall.mean(), 2) == -14.47
    print(
        "r40",
        digest,
        "mean V",
        wall.mean(),
        "minimum",
        p[:, 0].min(),
        "at",
        x[p[:, 0].argmin()],
    )
    a.set_title(r"(d) Strip at $\Delta V=40$ V", fontsize=9)
    # Preserve physical distances. The crop is in x alone, after the full-field checks.
    sel = x <= 4.5
    levels = [-40, -20, -10, -5, -2, -1, -0.5, 0, 0.5, 1, 2]
    assert p[sel].min() >= levels[0] and p[sel].max() <= levels[-1]
    palette = ListedColormap(
        [
            "#13375b",
            "#205986",
            "#357fac",
            "#65a2c5",
            "#9ac5db",
            "#c4e0ec",
            "#e1eff4",
            "#fff5dc",
            "#f8d89e",
            "#efb45e",
        ]
    )
    cm = a.contourf(
        y,
        x[sel],
        p[sel],
        levels=levels,
        cmap=palette,
        norm=BoundaryNorm(levels, palette.N),
    )
    a.contour(
        y,
        x[sel],
        p[sel],
        levels=levels[1:-1],
        colors="#375164",
        linewidths=0.4,
        linestyles="solid",
    )
    a.contour(y, x[sel], p[sel], levels=[0], colors=ink, linewidths=1.05)
    a.set_aspect("equal")
    a.set(
        xlabel=r"Lateral distance $y$ (mm)",
        ylabel=r"Normal $x$ (mm)",
        xticks=range(7),
        yticks=range(5),
    )
    for left, r, c in [
        (0, edge, blue),
        (edge, edge + 1, "#a7acb0"),
        (edge + 1, y[-1], ink),
    ]:
        a.plot([left, r], [0, 0], lw=3.2, color=c, solid_capstyle="butt", clip_on=False)
    a.tick_params(bottom=False, which="both")
    cb = f.colorbar(
        cm,
        ax=a,
        pad=0.04,
        ticks=[-40, -10, -2, -0.5, 0, 1, 2],
        fraction=0.05,
        aspect=17,
    )
    cb.ax.minorticks_off()
    cb.ax.tick_params(labelsize=7, length=2)
    cb.set_label(r"$\phi-V_{\rm w}$ (V)", fontsize=8, labelpad=2)


def reference(r, phi, d, R):
    m = d + 1
    weights = np.diff(r**m) / m
    mask = (r[1:] + r[:-1]) / 2 >= R + 15 - 1e-9
    return np.average(((phi[1:] + phi[:-1]) / 2)[mask], weights=weights[mask])


def cross_code():
    key = json.loads((W / "packet/sealed/KEY_RADIAL_V2.json").read_text())
    f, axes = plt.subplots(
        2,
        2,
        figsize=(7.25, 3.4),
        sharex="col",
        sharey="row",
        gridspec_kw=dict(hspace=0.09, wspace=0.1, height_ratios=[2.35, 1]),
    )
    for j, (n, R, seeds, title) in enumerate(
        [
            ("P2_v2", 6, [1921, 1922], "(a) Cylinder"),
            ("P3_v2", 8, [1931, 1932], "(b) Sphere"),
        ]
    ):
        q = key[n]["prediction"]
        r = np.array(q["r"])
        p = np.array(q["phi"])
        p -= reference(r, p, j + 1, R)
        assert abs(p[0] - q["V"]) < 1e-9
        a, b = axes[:, j]
        a.set_title(title + rf" $R={R}\lambda_{{\rm D}}$")
        a.plot(r, p, color=blue, label="Sealed solver")
        for seed, c, m, offset in zip(seeds, [red, green], ["o", "^"], [0, 8]):
            rr, pp = np.loadtxt(
                VERIFY / f"{n}.{seed}.profile.csv",
                delimiter=",",
                skiprows=1,
                usecols=(0, 2),
                unpack=True,
            )
            pp -= reference(rr, pp, j + 1, R)
            idx = np.r_[0, np.arange(4 + offset, len(rr) - 1, 16)]
            a.plot(
                rr[idx],
                pp[idx],
                m,
                ms=3.4,
                mfc="white",
                mec=c,
                mew=0.85,
                label=f"PIC {seed}",
            )
            b.plot(rr, pp - np.interp(rr, r, p), color=c, lw=0.8)
            print(seed, p[0], pp[0], pp[0] - p[0])
        for ax in [a, b]:
            zero(ax)
            shade(ax, R + 15, R + 30, ice)
            ax.axvline(
                R + 15,
                ymin=0,
                ymax=0.82 if ax == a else 0.70,
                color=ink,
                lw=0.75,
                ls=":",
            )
        a.set(xlim=(R, R + 30), ylim=(-0.645, 0.24))
        pointer(a, (R, p[0]), (R + 4, -0.085), "Wall $V$")
        pointer(a, (r[p.argmin()], p.min()), (R + 10, -0.564), "Virtual cathode")
        note(a, R + 22.5, -0.235, r"Outer plasma")
        note(a, R + 22.5, -0.30, r"$r\geq R+L/2$")
        b.set(xlabel=r"$r/\lambda_{\rm D}$", ylim=(-0.075, 0.075))
        note(
            b,
            R + 14,
            0.045,
            ["(c)", "(d)"][j]
            + r" $|\delta V|="
            + ["0.0027$--$0.0051$", "0.0017$--$0.0019$"][j],
        )
        a.legend(
            loc="upper center",
            ncol=3,
            handlelength=1.25,
            columnspacing=0.75,
            fontsize=7.4,
        )
    axes[0, 0].set_ylabel(r"$\phi-\bar\phi_{\rm pl}$ ($T_{\rm e}/e$)")
    axes[1, 0].set_ylabel(r"$\delta\phi$ ($T_{\rm e}/e$)")
    save(f, "fig6_cross_code")


if __name__ == "__main__":
    for plot in [mechanism, phase, curved, bistability, finite, cross_code]:
        print(plot.__name__, flush=True)
        plot()
