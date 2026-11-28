r"""mtft.matter.flavour_floors — the floors on the third family's tails, the Higgs lever, Yukawas as singular values with the b–τ
ratio, the split budget and the lever surplus; the top's frontier as frozen tables (FO-01, 2026-11-28).

EXACT forms on stated inputs.  The optimised floors and fits are frozen from the records and not recomputed.  From records FF-29
(the tails with the heights on), FF-30 (the top and the Higgs lever), FF-31 (the split budget), FF-33 (the lever surplus), FF-34 and
FF-35 (the pair masses at the cusp), 25–27 November 2026, in the MTFT Python project under claude/experiments/.

The texture (FF-30 S1).  In TP-01's two-point design the second family is induced.  In each sector the second and third families'
Yukawa block is Y = Y₃₃ [[0, a], [b, 1]], rows the left-handed fields and columns the right-handed ones.  The off-diagonal entries
are the third family's tails at the families' cusp: a = η T(f^c) and b = z η T(Q or l), with dressing z ≤ 1 on the up quarks and the
charged leptons and z = 1 on the down quarks.  Exactly, s₁s₂ = ab and s₁² + s₂² = 1 + a² + b², so s₁² ≥ 1 + b² and the mass ratio
q = s₂/s₁ needs ab ≥ q (FF-33 S1).  With both entries equal to t the ratio is q exactly when t = √q/(1 − q): the Level-0 floors
(FF-30 C6).  FF-29's small-angle forms took θ = entry and q = ab.  They were off by up to 16 % where an entry nears 0.3 (FF-30 S6).

The Higgs lever (FF-29 S6).  A unit-norm Higgs whose value at the cusp is η times its value at the home keeps at most
|H(p_F)|²_can = 13/(η² + (1 − η|c|)²/(1 − |c|²)) at the home, in canonical units.  Here |c|² is the cusp–home overlap of the Bergman
directions, 0.4712 (``mtft.seats``).  The bound peaks at 13 for η = |c| and averages 1.  The top is y_t = y_loc s₁ |H_u(p_F)|_can with
y_loc ≤ 0.70 [hypothesis FF30-H1, with FF-31 S4's singular value].  The same reading gives tan β = s₁_d C_d/(s₁_u C_u ρ), with
ρ = 0.0149, LB-01's y_b/y_t at the b–τ crossing.

Heights (FF-28, FF-29, FF-31).  Five stack heights (``matter.heights``) give each of the eight lines its height difference.  On a
fixed path with phases kept, a line's e-folds are |Δh|, and the matter tails shorten by e^{−A}.  FF-31's split budget is
ln(η_d/η_u) = Re(e^{−iθ}(h_A2 − h_B)) ≤ |h_B − h_A2| ≤ A_d + A_u: the split between the two Higgs profiles is at most the T_3R
separation of the B and A2 dots.  With a unit base, ln η_u ≤ A_{H_u} ≤ A_Q + A_u and ln η_d ≤ A_{H_d} ≤ min(A_Q + A_d, A_l + A_e).
The levers read as η = η⁰ e^s are FF31-H1, which did not survive in two dimensions (FF-32).  The inequalities on e-folds are the
triangle inequalities and hold for any heights.

The lever surplus (FF-33 S1).  With the sum rules on the path, σ_u = 2 ln η_u − A_{H_u} ≥ τ_u = ln(q_u/T0²) and
σ_d = 2 ln η_d − A_{H_d} ≥ τ_d = ln(max(q_d, q_e)/T0²), for any heights.  A two-dimensional lever of ε = ln η/A e-folds per e-fold
has σ = A(2ε − 1).

Layers:

  inputs, T0                           the measured ratios from the package, and the unshortened tail at the four points (frozen)
  texture, small_angle, level0_floor, level0_floors, level2_small_angle
                                       the texture's exact SVD and FF-29's forms; the closed-form floors
  vcb, vcb_span, ub_ratio              V_cb from the two left angles, and V_ub's c = sin θ_L^d / V_cb (TL-3)
  overlap_c2, bergman_bound, lever_for, top_yukawa, tan_beta, bt_ratio
                                       the Higgs lever and what the top and the bottom make of it
  line_efolds, split_budget            the e-folds of five stack heights, and FF-31's budget
  thresholds, lever_surplus, two_dimensional_sigma
                                       FF-33's necessary condition on the levers
  frontier                             the frozen tables of FF-30, FF-31, FF-34 and FF-35, with provenance

What this is not: a fit.  The floors of Levels 1 to 3 come from optimisations over heights, dressing and phases that the records ran
and the package does not.  They are in ``frontier`` as the records give them.  Every statement about the top rests on FF30-H1, and
the fits of FF-33 to FF-35 also rest on FF33-H1 and FF35-H1.
"""
from __future__ import annotations

import cmath
import json
import math
from functools import lru_cache
from pathlib import Path

_DATA = Path(__file__).resolve().parent / "_data" / "flavour_frontier.json"


@lru_cache(maxsize=1)
def _frozen() -> dict:
    return json.loads(_DATA.read_text(encoding="utf-8"))


@lru_cache(maxsize=1)
def inputs() -> dict:
    """The measured ratios (``matter.leptons``: quarks MS-bar at m_Z, leptons at the pole), the V_cb window
    (``matter.third_observable``) and the records' constants."""
    from mtft.matter.leptons import DOWN_MZ, LEPTON_POLE, UP_MZ
    from mtft.matter.third_observable import WINDOW
    qu, qd, qe = UP_MZ[1] / UP_MZ[2], DOWN_MZ[1] / DOWN_MZ[2], LEPTON_POLE[1] / LEPTON_POLE[2]
    c = _frozen()["constants"]
    return {"q_u": qu, "q_d": qd, "q_e": qe, "R_lep": qe / qd, "vcb_window": tuple(WINDOW), "c_window": tuple(c["c_window"]),
            "rho_bt": c["rho_bt"], "y_t_SM_crossing": c["y_t_SM_crossing"], "y_loc": c["y_loc"]}


def T0(point: str, best_jets: bool = True) -> float:
    """The unshortened tail at the Fricke home at one of the four points ("curved 230", "flat 230", "curved 280", "flat 280"),
    frozen from FF-29 T3 and FF-31 T1; with the most favourable jets (× 1.187) by default."""
    t = _frozen()["T0"]
    return t[point] * (t["best_jets"] if best_jets else 1.0)


POINTS = ("curved 230", "flat 230", "curved 280", "flat 280")


# ------------------------------------------------------------------ the texture
def texture(a: float, b: float) -> dict:
    """The exact SVD of [[0, a], [b, 1]] (a, b ≥ 0): singular values s₁ ≥ s₂, the ratio s₂/s₁, and the left and right angles of the
    heavy direction (tan 2θ_L = 2a/(1 + b² − a²), tan 2θ_R = 2b/(1 + a² − b²))."""
    S = 1 + a * a + b * b
    disc = math.sqrt(max(S * S - 4 * a * a * b * b, 0.0))
    s1 = math.sqrt((S + disc) / 2)
    s2 = a * b / s1 if s1 else 0.0
    thL = 0.5 * math.atan2(2 * a, 1 + b * b - a * a)
    thR = 0.5 * math.atan2(2 * b, 1 + a * a - b * b)
    return {"s1": s1, "s2": s2, "ratio": s2 / s1, "theta_L": thL, "theta_R": thR}


def small_angle(a: float, b: float) -> dict:
    """FF-29's forms: θ_L = a, θ_R = b, ratio ab, s₁ = 1."""
    return {"s1": 1.0, "s2": a * b, "ratio": a * b, "theta_L": a, "theta_R": b}


def level0_floor(q: float) -> float:
    """The smallest common entry that gives the mass ratio q: t = √q/(1 − q), from t²(q + 1/q − 2) = 1 (FF-30 C6)."""
    return math.sqrt(q) / (1 - q)


def level0_floors() -> dict:
    """The charm, strange and muon Level-0 floors from the package's ratios."""
    i = inputs()
    return {"charm": level0_floor(i["q_u"]), "strange": level0_floor(i["q_d"]), "muon": level0_floor(i["q_e"])}


def level2_small_angle() -> dict:
    """FF-29's Level-2 floor in small angles: θ_R = θ_L^d = √q_d, θ_L^u = θ_R − V_cb,max, z = q_u/(θ_R θ_L^u), floor θ_R √(R_lep/z).
    Superseded by FF-30's exact 0.4910 (``frontier("FF-30 exact floors")``); kept because FF-29's conclusions were drawn from it."""
    i = inputs()
    thR = math.sqrt(i["q_d"])
    thu = thR - i["vcb_window"][1]
    z = i["q_u"] / (thR * thu)
    return {"theta_R": thR, "theta_L_u": thu, "z": z, "floor": thR * math.sqrt(i["R_lep"] / z)}


# ------------------------------------------------------------------ CKM from the left angles
def vcb(theta_L_d: float, theta_L_u: float, phi: float = 0.0) -> float:
    """|V_cb| = |sin θ_L^d cos θ_L^u − e^{iφ} cos θ_L^d sin θ_L^u| (FF-30 C5)."""
    return abs(math.sin(theta_L_d) * math.cos(theta_L_u) - cmath.exp(1j * phi) * math.cos(theta_L_d) * math.sin(theta_L_u))


def vcb_span(theta_L_d: float, theta_L_u: float) -> tuple:
    """The interval |V_cb| spans over the phase: (|sin(θ_L^d − θ_L^u)|, sin(θ_L^d + θ_L^u))."""
    return abs(math.sin(theta_L_d - theta_L_u)), math.sin(theta_L_d + theta_L_u)


def ub_ratio(theta_L_d: float, v_cb: float) -> float:
    """c = V_ub/(V_us V_cb) = sin θ_L^d / V_cb (TL-3); its window is [0.35, 0.45] (FF-29)."""
    return math.sin(theta_L_d) / v_cb


# ------------------------------------------------------------------ the Higgs lever and the top
def overlap_c2() -> float:
    """|c|², the overlap of the Bergman directions at the cusp ∞ and at the Fricke home, from ``mtft.seats`` (0.47116)."""
    import numpy as np

    from mtft import seats
    v = seats.values(np.array([complex(0, 1 / math.sqrt(143))]))[:, 0]
    return seats.correlation(seats.cusp_values(1), v) ** 2


def bergman_bound(eta: float, c2: float | None = None) -> float:
    """The most a unit-norm Higgs with lever η keeps at the home, |H(p_F)|_can = √(13/(η² + (1 − η|c|)²/(1 − |c|²))) (FF-29 S6)."""
    c2 = overlap_c2() if c2 is None else c2
    c = math.sqrt(c2)
    return math.sqrt(13 / (eta * eta + (1 - eta * c) ** 2 / (1 - c2)))


def lever_for(C: float, c2: float | None = None) -> tuple:
    """The levers η at which the bound equals C (two roots about η = |c|, or none above C = √13)."""
    c2 = overlap_c2() if c2 is None else c2
    c = math.sqrt(c2)
    # η² + (1 − ηc)²/(1 − c²) = 13/C²  ⇔  η²/(1 − c²) − 2ηc/(1 − c²) + 1/(1 − c²) − 13/C² = 0
    A, B, K = 1 / (1 - c2), -2 * c / (1 - c2), 1 / (1 - c2) - 13 / (C * C)
    d = B * B - 4 * A * K
    if d < 0:
        return ()
    r = math.sqrt(d)
    return tuple(sorted(((-B - r) / (2 * A), (-B + r) / (2 * A))))


def top_yukawa(eta_u: float, s1_u: float = 1.0, y_loc: float | None = None, c2: float | None = None) -> float:
    """y_t = y_loc s₁_u B(η_u) [hypothesis FF30-H1; FF-31 S4's singular value]."""
    y_loc = inputs()["y_loc"] if y_loc is None else y_loc
    return y_loc * s1_u * bergman_bound(eta_u, c2)


def tan_beta(C_d: float, C_u: float, s1_d: float = 1.0, s1_u: float = 1.0, rho: float | None = None) -> float:
    """tan β = s₁_d C_d/(s₁_u C_u ρ), C = |H(p_F)|_can of each doublet (FF-30 S2, FF-31 S4) [hypothesis FF30-H1, κ = 1]."""
    rho = inputs()["rho_bt"] if rho is None else rho
    return s1_d * C_d / (s1_u * C_u * rho)


def bt_ratio(s1_d: float, s1_e: float) -> float:
    """y_b/y_τ at the crossing if the home's local couplings are Pati–Salam symmetric: s₁_d/s₁_e.  b–τ unification asks for 1."""
    return s1_d / s1_e


# ------------------------------------------------------------------ heights and the split budget
def line_efolds(heights: dict) -> dict:
    """{line: |Δh|} for complex stack heights in e-folds on a fixed path with phases kept (FF-29 S1)."""
    from mtft.matter.heights import line_differences
    return {k: abs(v) for k, v in line_differences(heights).items()}


def split_budget(heights: dict, theta: float = 0.0, base: tuple = (1.0, 1.0)) -> dict:
    """FF-31 S2 on five stack heights.  The levers read in one dimension, η = η⁰ e^{Re(e^{−iθ}Δh)} on each Higgs line
    [hypothesis FF31-H1], and the inequalities that bound them, which hold for any heights."""
    from mtft.matter.heights import line_differences
    d = line_differences(heights)
    A = {k: abs(v) for k, v in d.items()}
    rot = cmath.exp(-1j * theta)
    s_u, s_d = (rot * d["H_u"]).real, (rot * d["H_d"]).real
    split = s_d - s_u                                                  # = Re(e^{−iθ}(h_A2 − h_B))
    sep = abs(heights["B"] - heights["A2"])
    tol = 1e-12 * (1 + sep)
    return {"eta_u": base[0] * math.exp(s_u), "eta_d": base[1] * math.exp(s_d), "ln split": split, "|h_B - h_A2|": sep,
            "A_d + A_u": A["d^c"] + A["u^c"], "budget holds": split <= sep + tol and sep <= A["d^c"] + A["u^c"] + tol,
            "unit-base bounds hold": (s_u <= A["H_u"] + tol and A["H_u"] <= A["Q"] + A["u^c"] + tol and s_d <= A["H_d"] + tol
                                      and A["H_d"] <= min(A["Q"] + A["d^c"], A["l"] + A["e^c"]) + tol),
            "efolds": A}


# ------------------------------------------------------------------ the lever surplus
def thresholds(point: str) -> dict:
    """FF-33 S1's thresholds at a point: τ_u = ln(q_u/T0²), τ_d = ln(max(q_d, q_e)/T0²), with T0 at its most favourable jets."""
    i = inputs()
    t2 = T0(point) ** 2
    return {"tau_u": math.log(i["q_u"] / t2), "tau_d": math.log(max(i["q_d"], i["q_e"]) / t2)}


def lever_surplus(eta: float, A_H: float) -> float:
    """σ = 2 ln η − A_H for a Higgs line of A_H e-folds; the sector's ratio needs σ ≥ τ (FF-33 S1)."""
    return 2 * math.log(eta) - A_H


def two_dimensional_sigma(eps: float, A: float) -> float:
    """σ = A(2ε − 1) for a lever that buys ε e-folds per e-fold of height; negative when ε < ½."""
    return A * (2 * eps - 1)


# ------------------------------------------------------------------ frozen tables
def frontier(name: str | None = None):
    """A frozen table by name, or the list of names.  Each is the record's own, with its columns; ``frontier("provenance")`` and
    ``frontier("hypotheses")`` say where and on what."""
    d = _frozen()
    if name is None:
        return tuple(k for k in d if not k.startswith("_"))
    return d[name]
