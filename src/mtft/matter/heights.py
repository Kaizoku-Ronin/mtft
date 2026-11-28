"""mtft.matter.heights — heights on the five stacks, the eight lines and the pair map (EXACT; HT-01, 2026-11-28).

From record FF-28 (25 November 2026), statements S1 to S3.  A *height* is a Φ-type background in the Cartan: on each stack s
of the Pati–Salam pattern (c, A1, L, B, A2, of ranks 3, 1, 2, 1, 1) a cusp form h_s times dw, of R-charge 2.  The Standard
Model's group survives exactly when the height is constant on each stack, which leaves four differences.

**The pair map** (S1).  On a line (i, j) with exceptional charge e at a blown-up point p, the A-type jets are O_p/𝔪^e and the
A′-type jets are the dual of K_p ⊗ O_p/𝔪^{e−1}.  The mass matrix of the line's e(e − 1)/2 pairs is multiplication by
Δh = h_i − h_j from the first to the second.  Its entries are Taylor coefficients of Δh along the curve: the value pairs
degree d with degree d, the k-th coefficient pairs degree d with d + k − 1, and the torus degree is kept.  If Δh vanishes to
order k at p the rank is (e − k)(e − k − 1)/2; all pairs are lifted exactly when Δh(p) ≠ 0, and what stays massless is then
the e jets of top degree.  :func:`pair_matrix` and :func:`pair_matrix_residue` are two routes to the matrix.

**The Cartan part** (S2).  The eight lines' pair masses are the eight differences of four free heights, so they obey four
sum rules: each Yukawa triangle closes, M(Q) + M(H_d) = M(d^c) and its three companions.  A consequence is
M(d^c) − M(u^c) = M(e^c) − M(ν^c) = M(H_d) − M(H_u) (FF-28's results; its plan had the Higgs lines' sign reversed).  With N_ℓ pairs on line ℓ the lift per unit
height is Q(h) = Σ N_ℓ |Δh_ℓ|² against the norm Σ rank_s |h_s|².  :func:`lift_form` diagonalises it.  In the jet vacuum
(18, 6, 9, 9, 3, 3, 30, 30 pairs) its eigen-directions are L against R (T′), B against A2 (T_3R), the quark–lepton group
against L and R (T) and c against A1 (B − L), with 72, 42, 24 and 12; T alone lifts 48 of the 108 pairs, T′ alone lifts all.

**Parity at a Fricke point** (S3).  At a fixed point of W₁₄₃ the involution is −1 on the local coordinate, so a Fricke-odd
form has only even Taylor orders there (a value) and a Fricke-even form only odd ones (no value).  So a line of charge 2 at
the Fricke home, with one pair per entry, is lifted only by Fricke-odd heights.  :func:`taylor_orders_at_fricke_point`.

What this module does not do: say what turns the heights on, or how high (cluster C of the look-back register).  The pair
map is FF-28's "what is left of V.4, in exact form"; its size is open.  The zero modes that a height reshapes are
``mtft.surface.zero_mode``.
"""
from __future__ import annotations

import numpy as np

__all__ = [
    "DIRECTIONS",
    "GROUP",
    "JET_VACUUM_CHARGES",
    "LINES",
    "RANK",
    "STACKS",
    "SUM_RULES",
    "TP01_CHARGES",
    "lift_form",
    "line_differences",
    "line_pairs",
    "monomials",
    "pair_matrix",
    "pair_matrix_residue",
    "pair_rank",
    "pairs_per_entry",
    "sum_rule_residuals",
    "taylor_orders_at_fricke_point",
]

STACKS = ("c", "A1", "L", "B", "A2")
"""Colour, the lepton number of SU(4), the left doublet, and the two right-handed eigenvalues."""

RANK = {"c": 3, "A1": 1, "L": 2, "B": 1, "A2": 1}
GROUP = {"c": "4", "A1": "4", "L": "L", "B": "R", "A2": "R"}
"""Which factor of SU(4) × SU(2)_L × SU(2)_R a stack belongs to; exceptional charges are given per factor."""

LINES = {
    "Q": ("c", "L"), "l": ("A1", "L"), "d^c": ("c", "B"), "u^c": ("c", "A2"),
    "e^c": ("A1", "B"), "nu^c": ("A1", "A2"), "H_d": ("L", "B"), "H_u": ("L", "A2"),
}
"""The eight lines of the Standard Model's fields, each as (stack, stack); a line's height difference is h_first − h_second."""

DIRECTIONS = {
    "T'": {"c": 0, "A1": 0, "L": 1, "B": -1, "A2": -1},        # L against R
    "T_3R": {"c": 0, "A1": 0, "L": 0, "B": 1, "A2": -1},       # B against A2
    "T": {"c": 1, "A1": 1, "L": -1, "B": -1, "A2": -1},        # the quark–lepton group against L and R (PA-01's T)
    "B-L": {"c": 1, "A1": -3, "L": 0, "B": 0, "A2": 0},        # c against A1
}
"""The four directions of heights that keep the Standard Model's group, orthogonal for the norm Σ rank_s |h_s|²."""

SUM_RULES = (
    {"Q": 1, "H_d": 1, "d^c": -1},                             # M(Q) + M(H_d) = M(d^c)
    {"Q": 1, "H_u": 1, "u^c": -1},                             # M(Q) + M(H_u) = M(u^c)
    {"l": 1, "H_d": 1, "e^c": -1},                             # M(l) + M(H_d) = M(e^c)
    {"l": 1, "H_u": 1, "nu^c": -1},                            # M(l) + M(H_u) = M(ν^c)
)
"""The four independent relations among the eight differences: each Yukawa triangle closes.

Every other relation follows, for example M(d^c) − M(u^c) = M(e^c) − M(ν^c) = M(H_d) − M(H_u) and
M(Q) − M(l) = M(d^c) − M(e^c).  (FF-28's script tested four relations of which two were the same one; found in the port.)"""

JET_VACUUM_CHARGES = {"4": 0, "L": -3, "R": 3}
"""MATTER-04's jet vacuum at the cusp (``mtft.matter.background.PRESETS['matter04']``)."""

TP01_CHARGES = {"P1": {"4": 0, "L": -2, "R": 2}, "P2": {"4": 0, "L": -1, "R": 1}}
"""TP-01's two-point design: the cusp and the top's home."""


# ── the Cartan part ─────────────────────────────────────────────────────────────────────────────────────────────────

def line_differences(heights: dict) -> dict:
    """{line: h_i − h_j} from {stack: height}.  The heights may be numbers, arrays or symbols."""
    missing = [s for s in STACKS if s not in heights]
    if missing:
        raise ValueError(f"heights are needed on all five stacks; missing {missing}")
    return {name: heights[i] - heights[j] for name, (i, j) in LINES.items()}


def sum_rule_residuals(masses: dict) -> list:
    """The four sum rules evaluated on {line: mass}: all zero exactly when the masses come from stack heights."""
    missing = [n for n in LINES if n not in masses]
    if missing:
        raise ValueError(f"masses are needed on all eight lines; missing {missing}")
    return [sum(c * masses[n] for n, c in rule.items()) for rule in SUM_RULES]


def pairs_per_entry(e: int) -> int:
    """Pairs on one entry of a line with exceptional charge e: |e|(|e| − 1)/2."""
    n = abs(int(e))
    return n * (n - 1) // 2


def line_pairs(charges: dict) -> dict:
    """{line: number of pairs} at one point from the exceptional charges {'4': e, 'L': e, 'R': e} there."""
    for g in ("4", "L", "R"):
        if g not in charges:
            raise ValueError("charges are needed for the factors '4', 'L' and 'R'")
    return {name: RANK[i] * RANK[j] * pairs_per_entry(charges[GROUP[i]] - charges[GROUP[j]])
            for name, (i, j) in LINES.items()}


def lift_form(npairs: dict) -> dict:
    """The lift Q(h) = Σ N_ℓ |Δh_ℓ|² against Σ rank_s |h_s|², on the four directions that keep the Standard Model.

    Returns ``eigenvalues`` (descending), ``per_direction`` (Q/norm along each of T′, T_3R, T, B − L), ``off_diagonal``
    (the largest mixing between those four: zero when they are the eigen-directions), ``top_direction`` and
    ``lifted_alone`` (the pairs a height along one direction alone gives a mass to).
    """
    missing = [n for n in LINES if n not in npairs]
    if missing:
        raise ValueError(f"pair counts are needed on all eight lines; missing {missing}")
    Q = np.zeros((5, 5))
    for name, (i, j) in LINES.items():
        a, b = STACKS.index(i), STACKS.index(j)
        Q[a, a] += npairs[name]
        Q[b, b] += npairs[name]
        Q[a, b] -= npairs[name]
        Q[b, a] -= npairs[name]
    K = np.diag([RANK[s] for s in STACKS]).astype(float)
    basis = np.array([[DIRECTIONS[d][s] for s in STACKS] for d in DIRECTIONS], dtype=float)
    norms = np.array([b @ K @ b for b in basis])
    Bn = basis / np.sqrt(norms)[:, None]
    assert np.allclose(Bn @ K @ Bn.T, np.eye(4)), "the four directions are not orthogonal"
    q4 = Bn @ Q @ Bn.T
    val, vec = np.linalg.eigh(q4)
    order = np.argsort(-val)
    names = list(DIRECTIONS)
    return {
        "pairs": int(sum(npairs[n] for n in LINES)),
        "eigenvalues": [float(val[o]) for o in order],
        "per_direction": {d: float(basis[k] @ Q @ basis[k] / norms[k]) for k, d in enumerate(names)},
        "off_diagonal": float(np.max(np.abs(q4 - np.diag(np.diag(q4))))),
        "top_direction": names[int(np.argmax(np.abs(vec[:, order[0]])))],
        "lifted_alone": {d: int(sum(npairs[n] for n, (a, b) in LINES.items() if DIRECTIONS[d][a] != DIRECTIONS[d][b]))
                         for d in names},
    }


# ── the pair map ────────────────────────────────────────────────────────────────────────────────────────────────────

def monomials(deg_max: int) -> list:
    """The monomials z^a w^b with a + b ≤ deg_max, as (a, b), by degree."""
    return [(a, d - a) for d in range(deg_max + 1) for a in range(d, -1, -1)]


def pair_matrix(e: int, f) -> tuple:
    """(M, rows, cols): the pair map of a line of charge e ≥ 1 for a height difference with Taylor coefficients f.

    f[n] is the coefficient of zⁿ along the curve at the point.  Columns are the A-type jets z^a w^b, a + b ≤ e − 1; rows
    are the duals of the A′-type jets z^c w^d, c + d ≤ e − 2; the entry is f[c − a] when b = d and c ≥ a, else 0.  M is a
    sympy matrix, so the coefficients may be numbers or symbols.
    """
    import sympy as sp
    if int(e) != e or e < 1:
        raise ValueError("the exceptional charge must be a positive integer")
    f = list(f)
    if len(f) < e - 1:
        raise ValueError(f"the pair map of charge {e} needs the first {e - 1} Taylor coefficients")
    rows, cols = monomials(e - 2), monomials(e - 1)
    M = sp.zeros(len(rows), len(cols))
    for i, (c, d) in enumerate(rows):
        for j, (a, b) in enumerate(cols):
            if b == d and c >= a:
                M[i, j] = f[c - a]
    return M, rows, cols


def pair_matrix_residue(e: int, f):
    """The same matrix by another route: the coefficient of z^c w^d in z^a w^b · Δh(z), by polynomial expansion."""
    import sympy as sp
    if int(e) != e or e < 1:
        raise ValueError("the exceptional charge must be a positive integer")
    f = list(f)
    z, w = sp.symbols("z w")
    rows, cols = monomials(e - 2), monomials(e - 1)
    fz = sum(sp.sympify(f[n]) * z ** n for n in range(len(f)))
    M = sp.zeros(len(rows), len(cols))
    for j, (a, b) in enumerate(cols):
        prod = sp.Poly(sp.expand(z ** a * w ** b * fz), z, w)
        for i, (c, d) in enumerate(rows):
            M[i, j] = prod.coeff_monomial(z ** c * w ** d)
    return M


def pair_rank(e: int, k: int) -> int:
    """The rank of the pair map when Δh vanishes to order k at the point: (e − k)(e − k − 1)/2, and 0 once e − k < 2."""
    if e < 1 or k < 0:
        raise ValueError("needs e ≥ 1 and k ≥ 0")
    return (e - k) * (e - k - 1) // 2 if e - k >= 2 else 0


# ── parity at a Fricke point ────────────────────────────────────────────────────────────────────────────────────────

def taylor_orders_at_fricke_point(fricke_sign: int, nmax: int = 6) -> list:
    """The Taylor orders a weight-2 form of the given W₁₄₃ sign can have at a fixed point of W₁₄₃.

    The involution is −1 on the local coordinate z, and a form g(z)dz goes to −g(−z)dz.  A Fricke-odd form (sign −1) has
    g even: orders 0, 2, 4, … (it has a value).  A Fricke-even form (sign +1) has g odd: orders 1, 3, 5, … (it vanishes).
    """
    if fricke_sign not in (1, -1):
        raise ValueError("the sign under W₁₄₃ is +1 or −1")
    start = 1 if fricke_sign == 1 else 0
    return list(range(start, nmax + 1, 2))
