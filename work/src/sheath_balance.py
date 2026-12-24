"""Trapped-ion balance model with side loss, finite gap, and two upstream closures.

Implements the Cycle 001 agreed mathematical model for space-charge-limited (SCL)
trapped-ion layer dynamics and separate inverse-sheath existence criteria.
"""

from __future__ import annotations

from dataclasses import dataclass, asdict
import math
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy import constants as C
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize_scalar


E_CHARGE = C.e
M_ELECTRON = C.m_e
EPS0 = C.epsilon_0
E_EXP_102 = math.exp(1.02)


@dataclass(frozen=True)
class DimensionlessSet:
    """Dimensionless parameters derived from physical inputs."""

    Te_eV: float
    Tw_eV: float
    Ti_eV: float
    n_up: float
    lam_cx: float
    p: float
    Gamma_ep: float
    M: float
    Theta: float
    A: float
    k: float
    ell0: float

    def to_dict(self) -> Dict[str, float]:
        return asdict(self)


def compute_dimensionless(
    Te_eV: float,
    Tw_eV: float,
    Ti_eV: float,
    n_up: float,
    lam_cx: float,
    p: float,
) -> DimensionlessSet:
    """Compute dimensionless model parameters from SI/eV physical inputs."""
    Te = Te_eV * E_CHARGE
    Tw = Tw_eV * E_CHARGE
    Ti = Ti_eV * E_CHARGE
    Gamma_ep = n_up * math.sqrt(Te / (2.0 * math.pi * M_ELECTRON))
    M = Gamma_ep / p
    Theta = Ti / Tw
    A = p * math.sqrt(8.0 * math.pi / Theta)
    k = math.sqrt(Te / Tw) / (2.0 * p)
    ell0 = (
        (2.0 ** 1.75)
        * math.sqrt(EPS0)
        * (Tw ** 0.75)
        / (E_CHARGE * ((math.pi * M_ELECTRON) ** 0.25) * math.sqrt(M) * lam_cx)
    )
    return DimensionlessSet(
        Te_eV=Te_eV,
        Tw_eV=Tw_eV,
        Ti_eV=Ti_eV,
        n_up=n_up,
        lam_cx=lam_cx,
        p=p,
        Gamma_ep=Gamma_ep,
        M=M,
        Theta=Theta,
        A=A,
        k=k,
        ell0=ell0,
    )


@dataclass(frozen=True)
class ModelParams:
    """Complete dimensionless parameter set for one geometry/closure configuration."""

    d: int  # 0=plane, 1=cylinder, 2=sphere
    eta: float  # lam_cx / R (0 for plane)
    D: float  # gap in units of lam_cx
    closure: str  # 'R' (fixed density) or 'I' (fixed ion inventory)
    A: float
    k: float
    ell0: float
    Theta: float
    sx: float = 0.0  # sigma * chi
    s: float = 0.0  # leak-area fraction at emitter bias

    def __post_init__(self) -> None:
        if self.d not in (0, 1, 2):
            raise ValueError(f"d must be 0, 1, or 2; got {self.d}")
        if self.d == 0 and abs(self.eta) > 0.0:
            raise ValueError(f"eta must be 0 for d=0; got {self.eta}")
        if self.closure not in ("R", "I"):
            raise ValueError(f"closure must be 'R' or 'I'; got {self.closure}")
        if self.D <= 0.0:
            raise ValueError(f"D must be > 0; got {self.D}")

    def with_overrides(self, **kwargs) -> "ModelParams":
        data = asdict(self)
        data.update(kwargs)
        return ModelParams(**data)

    def to_dict(self) -> Dict[str, object]:
        return asdict(self)


def area_factor(y: float, d: int, eta: float) -> float:
    """a(y) = (1 + eta*y)^d."""
    if d == 0 or eta == 0.0:
        return 1.0
    return (1.0 + eta * y) ** d


def volume_factor(y: float, d: int, eta: float) -> float:
    """V(y) = [(1 + eta*y)^(d+1) - 1] / [(d+1)*eta], or y for a plane."""
    if d == 0 or eta == 0.0:
        return y
    return ((1.0 + eta * y) ** (d + 1) - 1.0) / ((d + 1) * eta)


def u_factor(y: float, params: ModelParams) -> float:
    """Upstream density ratio u(y)."""
    if params.closure == "R":
        return 1.0
    a = area_factor(y, params.d, params.eta)
    VD = volume_factor(params.D, params.d, params.eta)
    Vy = volume_factor(y, params.d, params.eta)
    return VD / (VD - Vy + params.k * a * y)


def q_current(y: float, params: ModelParams) -> float:
    """Transmitted current ratio q(y) = a(y) * u(y)."""
    a = area_factor(y, params.d, params.eta)
    if params.closure == "R":
        return a
    return a * u_factor(y, params)


def q_at_gap(params: ModelParams) -> float:
    """q(D) = a(D) for closure R, or V(D)/(k*D) for closure I."""
    if params.closure == "R":
        return area_factor(params.D, params.d, params.eta)
    VD = volume_factor(params.D, params.d, params.eta)
    return VD / (params.k * params.D)


def g_side(y: float, d: int, eta: float) -> float:
    """Side-loss geometry factor g(y)."""
    if d == 2:
        return y / (1.0 + eta * y)
    return y


def ell_sides(y: float, G: float, params: ModelParams) -> float:
    """Well-side width ell(y, G) in units of lam_cx."""
    q = q_current(y, params)
    if q >= G:
        return 0.0
    return params.ell0 * math.atan(math.sqrt(G / q - 1.0)) / math.sqrt(q)


def rhs_f(y: float, G: float, params: ModelParams) -> float:
    """Dimensionless net trapped-ion rate f(y; G)."""
    q = q_current(y, params)
    if q >= G:
        return float("nan")
    ell = params.ell0 * math.atan(math.sqrt(G / q - 1.0)) / math.sqrt(q)
    gain = params.A * (1.0 - math.exp(-(y + ell)))
    thermal_loss = (1.0 + params.s) * ((q / G) ** (1.0 / params.Theta))
    side_loss = params.sx * g_side(y, params.d, params.eta)
    return gain - thermal_loss - side_loss


def f_at_barrier_limit(y: float, params: ModelParams) -> float:
    """Limit of f(y; G) as G -> q(y)^+: A(1 - exp(-y)) - (1 + s) - sx*g(y)."""
    return (
        params.A * (1.0 - math.exp(-y))
        - (1.0 + params.s)
        - params.sx * g_side(y, params.d, params.eta)
    )


def dN_dy(y: float, params: ModelParams) -> float:
    """Analytic derivative d(q(y)*y)/dy > 0 on [0, D]."""
    d = params.d
    eta = params.eta
    a = area_factor(y, d, eta)
    da = (d * eta * ((1.0 + eta * y) ** (d - 1))) if (d > 0 and eta > 0.0) else 0.0
    m = a * y
    dm = a + y * da
    if params.closure == "R":
        return dm
    VD = volume_factor(params.D, d, eta)
    Vy = volume_factor(y, d, eta)
    W = VD - Vy + params.k * m
    return VD * (dm * (VD - Vy) + a * m) / (W * W)


def dy_dtau(y: float, G: float, params: ModelParams) -> float:
    """RHS of dy/dtau = q(y)*f(y; G) / [d(q*y)/dy]."""
    q = q_current(y, params)
    if q >= G:
        return float("nan")
    return q * rhs_f(y, G, params) / dN_dy(y, params)


def find_q_domain(
    G: float, params: ModelParams, n_scan: int = 400
) -> Dict[str, object]:
    """Characterize the valid domain {y in [0, D] : q(y) < G}.

    For Closure R (monotonic q), there is at most one crossing y1 where q(y1)=G.
    For Closure I with d in {1, 2}, q(y) can be unimodal (peak q_max > q(D)),
    so when q(D) < G < q_max, {q < G} splits into two disconnected intervals:
      - lower connected branch: [0, y1)
      - upper disconnected branch: (y2, D]
    """
    qD = q_at_gap(params)
    if params.closure == "R":
        if params.d == 0 or params.eta == 0.0 or qD < G:
            return {
                "y1": None,
                "y2": None,
                "q_D": qD,
                "q_max": qD,
                "disconnected_upper": False,
            }
        if G <= 1.0:
            return {
                "y1": 0.0,
                "y2": None,
                "q_D": qD,
                "q_max": qD,
                "disconnected_upper": False,
            }
        y1 = min((G ** (1.0 / params.d) - 1.0) / params.eta, params.D)
        return {
            "y1": float(y1),
            "y2": None,
            "q_D": qD,
            "q_max": qD,
            "disconnected_upper": False,
        }

    ys = np.linspace(0.0, params.D, n_scan + 1)
    qs = np.array([q_current(float(y), params) for y in ys])
    idx_max = int(np.argmax(qs))
    qmax = float(qs[idx_max])
    y_pk = float(ys[idx_max])
    if 0 < idx_max < n_scan:
        res = minimize_scalar(
            lambda y: -q_current(y, params),
            bounds=(float(ys[idx_max - 1]), float(ys[idx_max + 1])),
            method="bounded",
            options={"xatol": 1e-14},
        )
        if -float(res.fun) > qmax:
            qmax = -float(res.fun)
            y_pk = float(res.x)

    if G <= 1.0:
        y2 = None
        if qD < G:
            y2 = float(
                brentq(
                    lambda y: q_current(y, params) - G,
                    y_pk,
                    params.D,
                    xtol=1e-14,
                    rtol=1e-14,
                )
            )
        return {
            "y1": 0.0,
            "y2": y2,
            "q_D": qD,
            "q_max": qmax,
            "disconnected_upper": (y2 is not None),
        }

    if qmax < G:
        return {
            "y1": None,
            "y2": None,
            "q_D": qD,
            "q_max": qmax,
            "disconnected_upper": False,
        }

    if abs(qmax - G) < 1e-15:
        y1 = y_pk
    else:
        y1 = float(
            brentq(
                lambda y: q_current(y, params) - G,
                0.0,
                y_pk,
                xtol=1e-14,
                rtol=1e-14,
            )
        )

    y2 = None
    if qD < G and y_pk < params.D:
        if abs(qmax - G) < 1e-15:
            y2 = y_pk
        else:
            y2 = float(
                brentq(
                    lambda y: q_current(y, params) - G,
                    y_pk,
                    params.D,
                    xtol=1e-14,
                    rtol=1e-14,
                )
            )

    return {
        "y1": y1,
        "y2": y2,
        "q_D": qD,
        "q_max": qmax,
        "disconnected_upper": (y2 is not None),
    }


def find_q_cap(G: float, params: ModelParams, n_scan: int = 200) -> Tuple[Optional[float], float]:
    """Find smallest y in [0, D] where q(y) = G, and max_{y in [0,D]} q(y).

    Returns (y_qG_min or None, q_max).
    """
    dom = find_q_domain(G, params, n_scan=max(n_scan, 400))
    return (dom["y1"], float(dom["q_max"]))


def _scan_roots_on_interval(
    y_lo: float,
    y_hi: float,
    G: float,
    params: ModelParams,
    n_scan: int = 2000,
) -> List[Tuple[float, str]]:
    """Find all roots of rhs_f(y, G, params) on [y_lo, y_hi] with endpoint clustering."""
    if y_hi <= y_lo:
        return []
    span = y_hi - y_lo
    u_lin = np.linspace(0.0, 1.0, n_scan + 1)
    eps_end = np.geomspace(1e-11, 1e-2, 80)
    u_all = np.unique(np.concatenate([u_lin, eps_end, 1.0 - eps_end]))
    ys = y_lo + span * u_all
    fs = np.array([rhs_f(float(y), G, params) for y in ys])

    roots: List[Tuple[float, str]] = []
    for i in range(len(ys) - 1):
        f1, f2 = float(fs[i]), float(fs[i + 1])
        if not (math.isfinite(f1) and math.isfinite(f2)):
            continue
        if f1 == 0.0:
            r = float(ys[i])
            st = "stable" if f2 < 0.0 else "unstable"
            if not roots or abs(r - roots[-1][0]) > 1e-11:
                roots.append((r, st))
        elif f1 * f2 < 0.0:
            r = float(
                brentq(
                    lambda y: rhs_f(y, G, params),
                    float(ys[i]),
                    float(ys[i + 1]),
                    xtol=1e-14,
                    rtol=1e-14,
                )
            )
            st = "stable" if (f1 > 0.0 and f2 < 0.0) else "unstable"
            if not roots or abs(r - roots[-1][0]) > 1e-11:
                roots.append((r, st))
    return roots


def find_all_stable_layers(
    params: ModelParams, G: float, n_scan: int = 2000
) -> List[float]:
    """Return all distinct stable layer thicknesses y > 0 across {y in [0, D] : q(y) < G}."""
    dom = find_q_domain(G, params)
    y1 = dom["y1"]
    y2 = dom["y2"]
    stable: List[float] = []

    if y1 is None:
        roots = _scan_roots_on_interval(0.0, params.D, G, params, n_scan=n_scan)
        stable.extend(r for r, st in roots if st == "stable" and r > 1e-12)
    else:
        if float(y1) > 1e-12:
            roots_lo = _scan_roots_on_interval(
                0.0, float(y1) * (1.0 - 1e-12), G, params, n_scan=n_scan
            )
            stable.extend(r for r, st in roots_lo if st == "stable" and r > 1e-12)
        if y2 is not None and float(y2) < params.D * (1.0 - 1e-12):
            y2_lo = float(y2) + 1e-12 * max(params.D - float(y2), 1e-12)
            roots_hi = _scan_roots_on_interval(y2_lo, params.D, G, params, n_scan=n_scan)
            stable.extend(r for r, st in roots_hi if st == "stable" and r > 1e-12)
    return stable


def G_equilibrium(y: float, params: ModelParams) -> Optional[float]:
    """Solve single-valued equilibrium curve G(y) = q / cos^2(theta)."""
    q = q_current(y, params)
    g = g_side(y, params.d, params.eta)

    def res(theta: float) -> float:
        c = math.cos(theta)
        return (
            params.A * (1.0 - math.exp(-(y + params.ell0 * theta / math.sqrt(q))))
            - (1.0 + params.s) * (c ** (2.0 / params.Theta))
            - params.sx * g
        )

    r0 = res(0.0)
    r_hi = res(0.5 * math.pi)
    if r0 > 0.0:
        return None
    if r_hi <= 0.0:
        return None
    if abs(r0) == 0.0:
        return q
    th = brentq(res, 0.0, 0.5 * math.pi, xtol=1e-14, rtol=1e-14)
    c = math.cos(th)
    if c <= 0.0:
        return None
    return q / (c * c)


def find_layer_loss(params: ModelParams, n_scan: int = 4000) -> Tuple[Optional[float], Optional[float]]:
    """Boundary 3: smallest y_c in (0, D) where A(1 - e^-yc) = 1 + s + sx*g(yc), G_c = q(yc)."""
    ys = np.linspace(0.0, params.D, n_scan + 1)
    hcs = np.array([f_at_barrier_limit(float(y), params) for y in ys])
    for i in range(n_scan):
        if hcs[i] <= 0.0 < hcs[i + 1]:
            yc = brentq(
                lambda y: f_at_barrier_limit(y, params),
                float(ys[i]),
                float(ys[i + 1]),
                xtol=1e-14,
                rtol=1e-14,
            )
            return (float(yc), q_current(float(yc), params))
    return (None, None)


def find_all_boundaries_algebraic(
    params: ModelParams,
    n_scan: int = 4000,
) -> Dict[str, Optional[float]]:
    """Compute algebraic boundaries 1-4 and q(D), q_max for a configuration."""
    G_ign = G_equilibrium(0.0, params)
    yc, Gc = find_layer_loss(params, n_scan=n_scan)

    y_end = yc if yc is not None else params.D
    ys = np.linspace(0.0, y_end, n_scan + 1)
    G_vals: List[Optional[float]] = []
    for i, y in enumerate(ys):
        if yc is not None and i == n_scan:
            G_vals.append(Gc)
        else:
            G_vals.append(G_equilibrium(float(y), params))

    valid_y: List[float] = []
    valid_G: List[float] = []
    for y, gval in zip(ys, G_vals):
        if gval is not None and math.isfinite(gval):
            valid_y.append(float(y))
            valid_G.append(float(gval))
        elif len(valid_y) > 0:
            break

    G_fold: Optional[float] = None
    y_fold: Optional[float] = None
    if len(valid_G) >= 3:
        gv = np.array(valid_G)
        yv = np.array(valid_y)
        dg = np.diff(gv)
        for i in range(len(dg) - 1):
            if dg[i] < 0.0 and dg[i + 1] > 0.0:
                res = minimize_scalar(
                    lambda y: G_equilibrium(y, params) or 1e300,
                    bounds=(float(yv[i]), float(yv[i + 2])),
                    method="bounded",
                    options={"xatol": 1e-13},
                )
                y_fold = float(res.x)
                G_fold = float(res.fun)
                break

    G_D: Optional[float] = None
    if yc is None:
        G_D = G_equilibrium(params.D, params)

    _, q_max = find_q_cap(1e9, params, n_scan=400)
    qD = q_at_gap(params)

    return {
        "G_ign": G_ign,
        "G_fold": G_fold,
        "y_fold": y_fold,
        "y_c": yc,
        "G_c": Gc,
        "G_D": G_D,
        "q_D": qD,
        "q_max": q_max,
    }


def classify_algebraic(
    params: ModelParams,
    G: float,
    n_scan: int = 2000,
    high_start_mode: str = "plan",
) -> Dict[str, object]:
    """Classify low-start and high-start outcomes purely from f(y; G).

    high_start_mode:
      - 'plan' (default): exact agreed-plan rule: y0 = D if q(D) < G, else (1 - 1e-6)*y1.
        When q(D) < G < q_max, y0 = D sits on the disconnected upper branch (y2, D];
        if f < 0 throughout (y2, D], the trajectory hits q(y2) = G from above with f < 0,
        reported as 'undefined_barrier_contact'.
      - 'connected': diagnostic start restricted to the connected SCL branch [0, y1)
        whenever q_max >= G.
    """
    if high_start_mode not in ("plan", "connected"):
        raise ValueError(f"Unknown high_start_mode='{high_start_mode}'")

    dom = find_q_domain(G, params, n_scan=400)
    y1 = dom["y1"]
    y2 = dom["y2"]
    qD = float(dom["q_D"])
    q_max = float(dom["q_max"])
    disconnected_upper = bool(dom["disconnected_upper"])
    has_q_cap = y1 is not None
    y_cap = float(y1) if has_q_cap else params.D

    biased_inverse: object = bool(G >= qD) if params.closure == "I" else "undecided"

    # Lower branch [0, y_cap)
    y_lo_hi = y_cap * (1.0 - 1e-12) if has_q_cap else params.D
    if y_lo_hi <= 0.0:
        low_outcome, low_y = "barrier_loss", 0.0
        roots_lo: List[Tuple[float, str]] = []
    else:
        roots_lo = _scan_roots_on_interval(0.0, y_lo_hi, G, params, n_scan=n_scan)
        f0 = rhs_f(0.0, G, params)
        if f0 <= 0.0:
            low_outcome, low_y = "no_layer", 0.0
        else:
            if roots_lo:
                low_outcome, low_y = "steady_layer", roots_lo[0][0]
            else:
                low_outcome = "barrier_loss" if has_q_cap else "gap_full"
                low_y = y_cap

    # High start
    use_upper_disconnected = (high_start_mode == "plan") and disconnected_upper
    if use_upper_disconnected:
        assert y2 is not None
        fD = rhs_f(params.D, G, params)
        if fD > 0.0:
            high_outcome, high_y = "gap_full", params.D
        else:
            y2_lo = float(y2) + 1e-12 * max(params.D - float(y2), 1e-12)
            roots_hi = _scan_roots_on_interval(y2_lo, params.D, G, params, n_scan=n_scan)
            if roots_hi:
                high_outcome, high_y = "steady_layer", roots_hi[-1][0]
            else:
                high_outcome, high_y = "undefined_barrier_contact", float(y2)
    else:
        if y_lo_hi <= 0.0:
            high_outcome, high_y = "barrier_loss", 0.0
        else:
            y_start_hi = (1.0 - 1e-6) * float(y1) if has_q_cap else params.D
            f_hi = rhs_f(y_start_hi, G, params)
            if f_hi > 0.0:
                roots_right = [r for r, _ in roots_lo if r > y_start_hi]
                if roots_right:
                    high_outcome, high_y = "steady_layer", roots_right[0]
                else:
                    high_outcome = "barrier_loss" if has_q_cap else "gap_full"
                    high_y = y_cap
            else:
                roots_left = [r for r, _ in roots_lo if r <= y_start_hi]
                if roots_left:
                    high_outcome, high_y = "steady_layer", roots_left[-1]
                else:
                    high_outcome, high_y = "no_layer", 0.0

    return {
        "low_outcome": low_outcome,
        "low_y": low_y,
        "high_outcome": high_outcome,
        "high_y": high_y,
        "has_q_cap": has_q_cap,
        "y_cap": y_cap,
        "y1": y1,
        "y2": y2,
        "disconnected_upper": disconnected_upper,
        "q_D": qD,
        "q_max": q_max,
        "biased_inverse": biased_inverse,
        "roots": roots_lo,
    }


def integrate_layer(
    params: ModelParams,
    G: float,
    start: str = "low",
    tau_max: float = 2000.0,
    rtol: float = 1e-9,
    atol: float = 1e-12,
    method: str = "Radau",
    y0_override: Optional[float] = None,
    high_start_mode: str = "plan",
) -> Dict[str, object]:
    """Adaptive ODE integration of d(q*y)/dtau = q*f(y; G) up to tau_max.

    Unfinished runs are returned with outcome='unfinished', never reclassified.
    Under high_start_mode='plan', starting at y0=D when q(D) < G < q_max can
    reach the upper q(y2)=G barrier from above with f < 0, returned explicitly
    as outcome='undefined_barrier_contact'.
    """
    if high_start_mode not in ("plan", "connected"):
        raise ValueError(f"Unknown high_start_mode='{high_start_mode}'")

    dom = find_q_domain(G, params, n_scan=400)
    y1 = dom["y1"]
    y2 = dom["y2"]
    qD = float(dom["q_D"])
    disconnected_upper = bool(dom["disconnected_upper"])
    has_q_cap = y1 is not None

    if y0_override is not None:
        y0 = float(y0_override)
    elif start == "low":
        y0 = 0.0
    elif start == "high":
        if high_start_mode == "plan":
            if qD < G:
                y0 = params.D
            else:
                assert y1 is not None
                y0 = (1.0 - 1e-6) * float(y1)
        else:
            y0 = (1.0 - 1e-6) * float(y1) if has_q_cap else params.D
    else:
        raise ValueError(f"Unknown start='{start}'")

    # Branch 1: Upper disconnected branch (y2, D] when q(D) < G < q_max
    if disconnected_upper and y2 is not None and y0 > float(y2):
        y2_f = float(y2)
        if abs(y0 - params.D) < 1e-15:
            fD = rhs_f(params.D, G, params)
            if fD > 0.0:
                return {
                    "outcome": "gap_full",
                    "y_final": params.D,
                    "tau_final": 0.0,
                    "f_final": fD,
                    "dy_dtau_final": dy_dtau(params.D, G, params),
                    "nfev": 1,
                    "y0": y0,
                }

        y2_stop = y2_f + 1e-10 * max(params.D - y2_f, 1e-10)
        if y0 <= y2_stop:
            y_probe = max(y0, y2_f + 1e-12 * max(params.D - y2_f, 1e-12))
            f_probe = rhs_f(y_probe, G, params)
            if f_probe < 0.0:
                return {
                    "outcome": "undefined_barrier_contact",
                    "y_final": y2_f,
                    "tau_final": 0.0,
                    "f_final": f_at_barrier_limit(y2_f, params),
                    "dy_dtau_final": float("nan"),
                    "nfev": 1,
                    "y0": y0,
                }

        def ode_rhs_upper(tau: float, y_arr: np.ndarray) -> List[float]:
            y = float(y_arr[0])
            if y <= y2_f:
                y = y2_f + 1e-13 * max(params.D - y2_f, 1e-13)
            elif y > params.D:
                y = params.D
            return [dy_dtau(y, G, params)]

        def ev_upper_barrier(tau: float, y_arr: np.ndarray) -> float:
            return float(y_arr[0]) - y2_stop

        ev_upper_barrier.terminal = True
        ev_upper_barrier.direction = -1.0

        def ev_gap_upper(tau: float, y_arr: np.ndarray) -> float:
            return float(y_arr[0]) - params.D

        ev_gap_upper.terminal = True
        ev_gap_upper.direction = 1.0

        sol = solve_ivp(
            ode_rhs_upper,
            (0.0, tau_max),
            [y0],
            method=method,
            events=[ev_upper_barrier, ev_gap_upper],
            rtol=rtol,
            atol=atol,
        )

        y_fin = float(sol.y[0, -1])
        tau_fin = float(sol.t[-1])

        if len(sol.t_events[0]) > 0:
            return {
                "outcome": "undefined_barrier_contact",
                "y_final": y2_f,
                "tau_final": float(sol.t_events[0][0]),
                "f_final": f_at_barrier_limit(y2_f, params),
                "dy_dtau_final": float("nan"),
                "nfev": int(sol.nfev),
                "y0": y0,
            }
        if len(sol.t_events[1]) > 0:
            return {
                "outcome": "gap_full",
                "y_final": params.D,
                "tau_final": float(sol.t_events[1][0]),
                "f_final": rhs_f(params.D, G, params),
                "dy_dtau_final": dy_dtau(params.D, G, params),
                "nfev": int(sol.nfev),
                "y0": y0,
            }

        y_clamped = max(y2_stop, min(y_fin, params.D))
        f_fin = rhs_f(y_clamped, G, params)
        dy_fin = dy_dtau(y_clamped, G, params)
        outcome = "steady_layer" if (sol.success and abs(f_fin) < 1e-6 and abs(dy_fin) < 1e-6) else "unfinished"
        return {
            "outcome": outcome,
            "y_final": y_clamped,
            "tau_final": tau_fin,
            "f_final": f_fin,
            "dy_dtau_final": dy_fin,
            "nfev": int(sol.nfev),
            "y0": y0,
        }

    # Branch 2: Lower / single connected branch [0, y1) or [0, D]
    y_qG = float(y1) if has_q_cap else None

    if y0 == 0.0:
        f0 = rhs_f(0.0, G, params)
        if f0 <= 0.0:
            return {
                "outcome": "no_layer",
                "y_final": 0.0,
                "tau_final": 0.0,
                "f_final": f0,
                "dy_dtau_final": 0.0,
                "nfev": 1,
                "y0": y0,
            }

    if not has_q_cap and abs(y0 - params.D) < 1e-15:
        fD = rhs_f(params.D, G, params)
        if fD > 0.0:
            return {
                "outcome": "gap_full",
                "y_final": params.D,
                "tau_final": 0.0,
                "f_final": fD,
                "dy_dtau_final": dy_dtau(params.D, G, params),
                "nfev": 1,
                "y0": y0,
            }

    y_barrier_stop = y_qG * (1.0 - 1e-10) if (y_qG is not None) else params.D + 1.0
    if y_qG is not None and y0 >= y_barrier_stop:
        y_probe = min(y0, y_qG * (1.0 - 1e-12))
        f_hi = rhs_f(y_probe, G, params)
        if f_hi > 0.0:
            return {
                "outcome": "barrier_loss",
                "y_final": y_qG,
                "tau_final": 0.0,
                "f_final": f_hi,
                "dy_dtau_final": dy_dtau(y_probe, G, params),
                "nfev": 1,
                "y0": y0,
            }

    def ode_rhs(tau: float, y_arr: np.ndarray) -> List[float]:
        y = float(y_arr[0])
        if y < 0.0:
            y = 0.0
        if y_qG is not None and y >= y_qG:
            y = y_qG * (1.0 - 1e-13)
        elif y > params.D:
            y = params.D
        return [dy_dtau(y, G, params)]

    def ev_zero(tau: float, y_arr: np.ndarray) -> float:
        return float(y_arr[0])

    ev_zero.terminal = True
    ev_zero.direction = -1.0

    def ev_gap(tau: float, y_arr: np.ndarray) -> float:
        return float(y_arr[0]) - params.D

    ev_gap.terminal = True
    ev_gap.direction = 1.0

    def ev_barrier(tau: float, y_arr: np.ndarray) -> float:
        return float(y_arr[0]) - y_barrier_stop

    ev_barrier.terminal = True
    ev_barrier.direction = 1.0

    events = [ev_zero, ev_barrier] if (y_qG is not None) else [ev_zero, ev_gap]

    sol = solve_ivp(
        ode_rhs,
        (0.0, tau_max),
        [y0],
        method=method,
        events=events,
        rtol=rtol,
        atol=atol,
    )

    y_fin = float(sol.y[0, -1])
    tau_fin = float(sol.t[-1])

    if len(sol.t_events[0]) > 0:
        return {
            "outcome": "no_layer",
            "y_final": 0.0,
            "tau_final": float(sol.t_events[0][0]),
            "f_final": rhs_f(0.0, G, params),
            "dy_dtau_final": 0.0,
            "nfev": int(sol.nfev),
            "y0": y0,
        }
    if len(sol.t_events[1]) > 0:
        if y_qG is not None:
            return {
                "outcome": "barrier_loss",
                "y_final": y_qG,
                "tau_final": float(sol.t_events[1][0]),
                "f_final": f_at_barrier_limit(y_qG, params),
                "dy_dtau_final": float("nan"),
                "nfev": int(sol.nfev),
                "y0": y0,
            }
        return {
            "outcome": "gap_full",
            "y_final": params.D,
            "tau_final": float(sol.t_events[1][0]),
            "f_final": rhs_f(params.D, G, params),
            "dy_dtau_final": dy_dtau(params.D, G, params),
            "nfev": int(sol.nfev),
            "y0": y0,
        }

    y_clamped = max(0.0, min(y_fin, y_barrier_stop if (y_qG is not None) else params.D))
    f_fin = rhs_f(y_clamped, G, params)
    dy_fin = dy_dtau(y_clamped, G, params)

    if sol.success and abs(f_fin) < 1e-6 and abs(dy_fin) < 1e-6:
        outcome = "steady_layer" if y_clamped > 1e-10 else "no_layer"
    else:
        outcome = "unfinished"

    return {
        "outcome": outcome,
        "y_final": y_clamped,
        "tau_final": tau_fin,
        "f_final": f_fin,
        "dy_dtau_final": dy_fin,
        "nfev": int(sol.nfev),
        "y0": y0,
    }


def find_boundaries_by_bisection(
    params: ModelParams,
    G_min: float = 1.001,
    G_max: float = 50.0,
    n_coarse: int = 240,
    rel_tol: float = 1e-4,
    tau_max: float = 2000.0,
    rtol: float = 1e-9,
    atol: float = 1e-12,
) -> Dict[str, Optional[float]]:
    """Find boundaries 1-4 in [G_min, G_max] using ODE time integration ONLY.

    Note: On Closure I cases where q(D) < G < q_max, the physical SCL boundaries
    G_fold and G_c reside on the connected branch [0, y1), so the upper probe
    starts inside [0, y1) via high_start_mode='connected'.
    """
    G_grid = np.geomspace(G_min, G_max, n_coarse)
    low_out = [
        str(
            integrate_layer(
                params, float(G), "low", tau_max=tau_max, rtol=rtol, atol=atol, high_start_mode="connected"
            )["outcome"]
        )
        for G in G_grid
    ]
    hi_out = [
        str(
            integrate_layer(
                params, float(G), "high", tau_max=tau_max, rtol=rtol, atol=atol, high_start_mode="connected"
            )["outcome"]
        )
        for G in G_grid
    ]

    def bisect_transition(g_lo: float, g_hi: float, start: str, pred_left) -> float:
        lo, hi = g_lo, g_hi
        while (hi - lo) / max(lo, 1e-12) > rel_tol:
            mid = 0.5 * (lo + hi)
            out = str(
                integrate_layer(
                    params, mid, start, tau_max=tau_max, rtol=rtol, atol=atol, high_start_mode="connected"
                )["outcome"]
            )
            if pred_left(out):
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    G_ign: Optional[float] = None
    G_fold: Optional[float] = None
    G_c: Optional[float] = None
    G_D: Optional[float] = None

    for i in range(n_coarse - 1):
        if low_out[i] == "no_layer" and low_out[i + 1] != "no_layer":
            G_ign = bisect_transition(float(G_grid[i]), float(G_grid[i + 1]), "low", lambda o: o == "no_layer")
            break

    extra_hi: List[Tuple[float, str]] = []
    for i in range(n_coarse - 1):
        if hi_out[i] == "no_layer" and hi_out[i + 1] == "gap_full":
            sub_G = np.linspace(float(G_grid[i]), float(G_grid[i + 1]), 41)
            for g in sub_G:
                o = str(
                    integrate_layer(
                        params, float(g), "high", tau_max=tau_max, rtol=rtol, atol=atol, high_start_mode="connected"
                    )["outcome"]
                )
                extra_hi.append((float(g), o))

    hi_samples = sorted(
        [(float(g), o) for g, o in zip(G_grid, hi_out)] + extra_hi,
        key=lambda t: t[0],
    )

    for i in range(len(hi_samples) - 1):
        g1, o1 = hi_samples[i]
        g2, o2 = hi_samples[i + 1]
        if o1 == o2:
            continue
        if o1 == "no_layer" and o2 == "steady_layer" and G_fold is None:
            G_fold = bisect_transition(g1, g2, "high", lambda o: o == "no_layer")
        elif o1 == "steady_layer" and o2 == "barrier_loss" and G_c is None:
            G_c = bisect_transition(g1, g2, "high", lambda o: o != "barrier_loss")
        elif o1 == "no_layer" and o2 == "barrier_loss" and G_c is None:
            lo, hi = g1, g2
            g_steady = None
            while (hi - lo) / max(lo, 1e-12) > min(rel_tol, 1e-6):
                mid = 0.5 * (lo + hi)
                out = str(
                    integrate_layer(
                        params, mid, "high", tau_max=tau_max, rtol=rtol, atol=atol, high_start_mode="connected"
                    )["outcome"]
                )
                if out == "steady_layer":
                    g_steady = mid
                    break
                elif out == "no_layer":
                    lo = mid
                else:
                    hi = mid
            if g_steady is not None:
                if G_fold is None:
                    G_fold = bisect_transition(lo, g_steady, "high", lambda o: o == "no_layer")
                G_c = bisect_transition(g_steady, hi, "high", lambda o: o != "barrier_loss")
            else:
                G_c = 0.5 * (lo + hi)
        if o1 == "steady_layer" and o2 == "gap_full" and G_D is None:
            G_D = bisect_transition(g1, g2, "high", lambda o: o == "steady_layer")

    return {
        "G_ign": G_ign,
        "G_fold": G_fold,
        "G_c": G_c,
        "G_D": G_D,
    }


def check_validity_flags(params: ModelParams, G: float, y: float) -> Dict[str, object]:
    """Check the three model validity conditions at a steady layer (y > 0)."""
    a = area_factor(y, params.d, params.eta)
    q = q_current(y, params)
    ell = ell_sides(y, G, params)

    lhs_press = params.Theta * math.log(max(a, 1e-300))
    rhs_bar = math.log(max(G / q, 1.0)) if G > q else 0.0
    flag_ion_pressure = bool(lhs_press > rhs_bar)

    flag_y_lt_ell = bool(y < ell)

    four_ldem_tip = math.sqrt(2.0) * params.ell0 / math.sqrt(q)
    four_ldem_cathode = math.sqrt(2.0) * params.ell0 / math.sqrt(G)
    flag_4ldem = bool(y < four_ldem_tip)
    flag_4ldem_cathode = bool(y < four_ldem_cathode)

    any_flagged = flag_ion_pressure or flag_y_lt_ell or flag_4ldem
    return {
        "flag_ion_pressure": flag_ion_pressure,
        "flag_y_lt_ell": flag_y_lt_ell,
        "flag_4ldem": flag_4ldem,
        "flag_4ldem_cathode": flag_4ldem_cathode,
        "any_flagged": any_flagged,
        "Theta_ln_a": lhs_press,
        "ln_G_over_q": rhs_bar,
        "ell": ell,
        "four_ldem_over_lamcx": four_ldem_tip,
        "four_ldem_cathode_over_lamcx": four_ldem_cathode,
    }


def floating_G_ign(Te_over_Tw: float, Theta: float, ell0: float) -> float:
    """Boundary 7: floating loss-free planar SCL ignition threshold G_ign."""
    lhs_pref = E_EXP_102 * math.sqrt(8.0 * math.pi / Theta)
    rhs_pref = 1.0 + 2.0 / math.sqrt(Te_over_Tw)

    def res(G: float) -> float:
        ell = ell0 * math.atan(math.sqrt(G - 1.0))
        return lhs_pref * (1.0 - math.exp(-ell)) - rhs_pref * (G ** (-1.0 / Theta))

    hi = 2.0
    while res(hi) < 0.0:
        hi *= 2.0
        if hi > 1e15:
            return float("inf")
    return float(brentq(res, 1.0, hi, xtol=1e-14, rtol=1e-14))


def biased_inverse_volume_source(
    s_hat: float,
    G: float,
    params: ModelParams,
) -> Dict[str, object]:
    """Condition 5b: volume-source inverse density q_I."""
    gD = g_side(params.D, params.d, params.eta)
    s_hat_max = G * (1.0 + params.s + params.sx * gD)
    exists = bool(s_hat <= s_hat_max)
    if not exists:
        return {"exists": False, "q_I": None, "s_hat_max": s_hat_max}
    if s_hat <= 0.0:
        return {"exists": True, "q_I": 0.0, "s_hat_max": s_hat_max}

    def res(qI: float) -> float:
        return qI * ((1.0 + params.s) * ((qI / G) ** (1.0 / params.Theta)) + params.sx * gD) - s_hat

    qI = float(brentq(res, 0.0, G, xtol=1e-14, rtol=1e-14))
    return {"exists": True, "q_I": qI, "s_hat_max": s_hat_max}


def G_ign_sensitivity_band(params: ModelParams) -> Dict[str, Optional[float]]:
    """Compute G_ign for ell0 in {0.5, 1, 2}*ell0 and s in {0, 0.1}."""
    out: Dict[str, Optional[float]] = {}
    for s_val, s_tag in [(0.0, "s0"), (0.1, "s0p1")]:
        for mult, m_tag in [(0.5, "half_ell0"), (1.0, "nom_ell0"), (2.0, "double_ell0")]:
            p_mod = params.with_overrides(ell0=params.ell0 * mult, s=s_val)
            out[f"{s_tag}_{m_tag}"] = G_equilibrium(0.0, p_mod)
    return out


def side_loss_velocity_bracket(Theta: float) -> Tuple[float, float]:
    """Bracket v_s / c_i between 1 (thermal) and 0.607*sqrt(2*pi*(1 + 1/Theta)) (Bohm)."""
    return (1.0, 0.607 * math.sqrt(2.0 * math.pi * (1.0 + 1.0 / Theta)))


# ---------------------------------------------------------------------------
# Diagnostic alternative: Closure I with upstream density proportional to 1/a
# throughout (Sengupta & Campanell 2025 Eq. 3 cylindrical 1/r analogue).
# Not part of the agreed-plan primary solver; used solely for sensitivity audit.
# ---------------------------------------------------------------------------


def q_current_inv_a(y: float, params: ModelParams) -> float:
    """Transmitted current under 1/a upstream density throughout: q = D/(D - y + k*y)."""
    if params.closure != "I":
        return q_current(y, params)
    return params.D / (params.D - y + params.k * y)


def dN_dy_inv_a(y: float, params: ModelParams) -> float:
    """Analytic derivative d(q*y)/dy for q = D/(D - y + k*y)."""
    if params.closure != "I":
        return dN_dy(y, params)
    denom = params.D - y + params.k * y
    return (params.D * params.D) / (denom * denom)


def rhs_f_inv_a(y: float, G: float, params: ModelParams) -> float:
    """Dimensionless net trapped-ion rate f(y; G) under 1/a upstream density."""
    q = q_current_inv_a(y, params)
    if q >= G:
        return float("nan")
    ell = params.ell0 * math.atan(math.sqrt(G / q - 1.0)) / math.sqrt(q)
    gain = params.A * (1.0 - math.exp(-(y + ell)))
    thermal_loss = (1.0 + params.s) * ((q / G) ** (1.0 / params.Theta))
    side_loss = params.sx * g_side(y, params.d, params.eta)
    return gain - thermal_loss - side_loss


def classify_algebraic_inv_a(
    params: ModelParams,
    G: float,
    n_scan: int = 1000,
) -> Dict[str, object]:
    """Classify low/high outcomes under Closure I with 1/a upstream density throughout."""
    if params.closure != "I":
        return classify_algebraic(params, G, n_scan=n_scan, high_start_mode="plan")

    qD = 1.0 / params.k
    has_q_cap = False
    y_cap = params.D
    if params.k < 1.0 and qD >= G:
        has_q_cap = True
        y_cap = min(params.D, params.D * (1.0 / G - 1.0) / (params.k - 1.0))

    y_hi = y_cap * (1.0 - 1e-12) if has_q_cap else params.D
    u_lin = np.linspace(0.0, 1.0, n_scan + 1)
    eps_end = np.geomspace(1e-11, 1e-2, 60)
    u_all = np.unique(np.concatenate([u_lin, eps_end, 1.0 - eps_end]))
    ys = y_hi * u_all
    fs = np.array([rhs_f_inv_a(float(y), G, params) for y in ys])

    roots: List[Tuple[float, str]] = []
    for i in range(len(ys) - 1):
        f1, f2 = float(fs[i]), float(fs[i + 1])
        if not (math.isfinite(f1) and math.isfinite(f2)):
            continue
        if f1 == 0.0:
            r = float(ys[i])
            st = "stable" if f2 < 0.0 else "unstable"
            if not roots or abs(r - roots[-1][0]) > 1e-11:
                roots.append((r, st))
        elif f1 * f2 < 0.0:
            r = float(
                brentq(
                    lambda y: rhs_f_inv_a(y, G, params),
                    float(ys[i]),
                    float(ys[i + 1]),
                    xtol=1e-14,
                    rtol=1e-14,
                )
            )
            st = "stable" if (f1 > 0.0 and f2 < 0.0) else "unstable"
            if not roots or abs(r - roots[-1][0]) > 1e-11:
                roots.append((r, st))

    f0 = rhs_f_inv_a(0.0, G, params)
    if f0 <= 0.0:
        low_outcome, low_y = "no_layer", 0.0
    elif roots:
        low_outcome, low_y = "steady_layer", roots[0][0]
    else:
        low_outcome = "barrier_loss" if has_q_cap else "gap_full"
        low_y = y_cap

    y_start_hi = (1.0 - 1e-6) * y_cap if has_q_cap else params.D
    f_hi = rhs_f_inv_a(y_start_hi, G, params)
    if f_hi > 0.0:
        roots_right = [r for r, _ in roots if r > y_start_hi]
        if roots_right:
            high_outcome, high_y = "steady_layer", roots_right[0]
        else:
            high_outcome = "barrier_loss" if has_q_cap else "gap_full"
            high_y = y_cap
    else:
        roots_left = [r for r, _ in roots if r <= y_start_hi]
        if roots_left:
            high_outcome, high_y = "steady_layer", roots_left[-1]
        else:
            high_outcome, high_y = "no_layer", 0.0

    return {
        "low_outcome": low_outcome,
        "low_y": low_y,
        "high_outcome": high_outcome,
        "high_y": high_y,
        "q_D": qD,
        "has_q_cap": has_q_cap,
        "y_cap": y_cap,
    }


def integrate_layer_inv_a(
    params: ModelParams,
    G: float,
    start: str = "low",
    tau_max: float = 2000.0,
    rtol: float = 1e-9,
    atol: float = 1e-12,
    method: str = "Radau",
) -> Dict[str, object]:
    """Adaptive ODE integration under Closure I with 1/a upstream density throughout."""
    if params.closure != "I":
        return integrate_layer(params, G, start, tau_max=tau_max, rtol=rtol, atol=atol, method=method)

    qD = 1.0 / params.k
    has_q_cap = (params.k < 1.0) and (qD >= G)
    y_qG = min(params.D, params.D * (1.0 / G - 1.0) / (params.k - 1.0)) if has_q_cap else None
    y0 = 0.0 if start == "low" else ((1.0 - 1e-6) * y_qG if y_qG is not None else params.D)

    if y0 == 0.0 and rhs_f_inv_a(0.0, G, params) <= 0.0:
        return {"outcome": "no_layer", "y_final": 0.0, "tau_final": 0.0}
    if not has_q_cap and abs(y0 - params.D) < 1e-15 and rhs_f_inv_a(params.D, G, params) > 0.0:
        return {"outcome": "gap_full", "y_final": params.D, "tau_final": 0.0}

    y_stop = y_qG * (1.0 - 1e-10) if y_qG is not None else params.D + 1.0

    def ode_rhs(tau: float, y_arr: np.ndarray) -> List[float]:
        y = max(0.0, float(y_arr[0]))
        if y_qG is not None and y >= y_qG:
            y = y_qG * (1.0 - 1e-13)
        elif y > params.D:
            y = params.D
        q = q_current_inv_a(y, params)
        return [q * rhs_f_inv_a(y, G, params) / dN_dy_inv_a(y, params)]

    def ev_zero(tau: float, y_arr: np.ndarray) -> float:
        return float(y_arr[0])

    ev_zero.terminal = True
    ev_zero.direction = -1.0

    def ev_top(tau: float, y_arr: np.ndarray) -> float:
        return float(y_arr[0]) - (y_stop if y_qG is not None else params.D)

    ev_top.terminal = True
    ev_top.direction = 1.0

    sol = solve_ivp(ode_rhs, (0.0, tau_max), [y0], method=method, events=[ev_zero, ev_top], rtol=rtol, atol=atol)
    if len(sol.t_events[0]) > 0:
        return {"outcome": "no_layer", "y_final": 0.0, "tau_final": float(sol.t_events[0][0])}
    if len(sol.t_events[1]) > 0:
        return {
            "outcome": "barrier_loss" if y_qG is not None else "gap_full",
            "y_final": y_qG if y_qG is not None else params.D,
            "tau_final": float(sol.t_events[1][0]),
        }
    y_fin = max(0.0, min(float(sol.y[0, -1]), y_stop if y_qG is not None else params.D))
    f_fin = rhs_f_inv_a(y_fin, G, params)
    if sol.success and abs(f_fin) < 1e-6:
        outcome = "steady_layer" if y_fin > 1e-10 else "no_layer"
    else:
        outcome = "unfinished"
    return {"outcome": outcome, "y_final": y_fin, "tau_final": float(sol.t[-1])}
