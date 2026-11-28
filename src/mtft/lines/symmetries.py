r"""mtft.lines.symmetries — the eight symmetries of the twists: the group ⟨W₁₁, W₁₃, R⟩ on twists and on classes, stabilisers
and their census, the systole pattern and pull of a class, and the fibre signs of a twist at the 20 fixed points of W₁₄₃.

EXACT (the pull: EXACT within VE-01's model); TS-01, 2026-11-28.  From records FF-21 (the stages and the pull), FF-22 (why the
systoles pair), FF-25 (the census and the price of breaking the mirror) and FF-26 (the Fricke flip on fermions), in the MTFT
Python project under claude/experiments/.

The group.  W₁₁, W₁₃ and the mirror R (τ ↦ −τ̄) are commuting involutions of X₀(143), so G = ⟨W₁₁, W₁₃, R⟩ ≅ (ℤ/2)³ acts
linearly on the 2²⁶ twists (``twists.act``: ζ ↦ ζ∘g) and on the 26 class bits of a closed curve.  An element is a code
0…7 with bit 0 for W₁₁, bit 1 for W₁₃ and bit 2 for R, so composition is XOR: 3 is W₁₄₃, 5 RW₁₁, 6 RW₁₃, 7 RW₁₄₃.  The
action on class bits is the transpose of the action on twists, because ζ(gγ) = (ζ∘g)(γ); ``check_class_action`` compares it
with the class matrices of ``involutions`` on actual geodesics.  The energy and the pins depend only on the lengths of the
twisted geodesics, so they are constant on orbits (``twist_energy``).

Layers:

  ELEMENTS, compose, twist_matrix, act, act_on_class      the group and its two actions
  subgroups, stabiliser, stabiliser_code, fixed_dimension, census, stabiliser_codes
                                                          stabilisers; the number of twists whose stabiliser is exactly H, by
                                                          Möbius inversion of the fixed dimensions over the 16 subgroups, and
                                                          by tables over all 2²⁶ twists (second route, about a minute)
  class_census, check_class_action, check_pairing_theorem the classes of geodesics an element fixes, and FF-22's theorem: a
                                                          class fixed by an element that moves the systoles flips 0 or 2 of them
  systole_permutation, systole_pattern, least_geodesics_by_pattern, least_walls_by_pattern
                                                          the four stages of FF-21: how each element permutes the systoles, the
                                                          four-bit pattern of systoles a wall along a class flips, the shortest
                                                          single geodesic per pattern (FF-22) and the least wall per pattern
  pull_weights, class_pull, pull, pull_bound              the pull on τ: each geodesic's share of ∇V at 143a1's τ (FF-21)
  fricke_points, fricke_partners, check_fricke_partners, u_signs, fibre_signs, lefschetz, fixed_basis, fibre_census
                                                          the 20 fixed points of W₁₄₃ with their forms and genus signs, and for a
                                                          W₁₄₃-fixed twist its sign at each (FF-26 S7)
  check_thetachar, cp_keepers, vacua, lowest_with_stabiliser
                                                          the census against ``mtft.thetachar``'s; the twists that can keep CP
                                                          at the home; the lowest orbits of a landscape and the lowest twist of
                                                          a given symmetry (FF-25)
  LIFT_CHARGES                                            FF-26's table of the flip's two lifts on the twisted fields at p_F

The fixed points.  W₁₄₃ fixes τ = (b + i/√143)/d whenever d | 1 + 143b²: it is the fixed point of γF with
γ = [[(1 + 143b²)/d, b], [143b, d]] ∈ Γ₀(143) and F = [[0, −1], [143, 0]].  The point's primitive form is that of
143d τ² − 286b τ + (1 + 143b²)/d, of discriminant −572 or −143, and the Γ₀(143)-orbit of the point is the SL(2, ℤ) class of
the form (11 and 13 ramify, so there is one ideal of norm 143).  So the 20 points are the 10 + 10 reduced forms of those two
discriminants.  The genus sign s_j is the genus character χ₁₃ of the form; the sign of u = η(13τ)η(143τ)/(η(τ)η(11τ)), which
is ±1/√13 there, is the second route.  For a twist ζ fixed by W₁₄₃ its sign at the point is c_j = ζ(γ_j), normalised + at
p_F = i/√143, and does not depend on the representative.  The holomorphic Lefschetz formula then gives, with T = Σ c_j: the
twelve curve copies of H¹(X, ζ) split into 6 − T/4 Ŵ-even and 6 + T/4 odd, and on H⁰(S0 ⊗ ζ) the half-forms' charges differ by
n₊ − n₋ = −¼ Σ s_j c_j, whose parity is the Arf invariant (S0 = O(6(0) + 6(1/11)), ``mtft.surface.arithspin``).

What this is not: the twist energy (``twist_energy``), the walls themselves (``walls``), or the census of spin structures, which
``mtft.thetachar`` holds and ``fibre_census`` reproduces as a second route.
"""
from __future__ import annotations

import math
from functools import lru_cache

import numpy as np

from . import twists as _tw
from . import walls as _wl

ELEMENTS = ("1", "W11", "W13", "W143", "R", "RW11", "RW13", "RW143")       # code = index; bit 0 W11, bit 1 W13, bit 2 R
GENERATORS = {1: "W11", 2: "W13", 4: "mirror"}
N = 143


def compose(g: int, h: int) -> int:
    """The code of g·h (the group is abelian: XOR)."""
    return g ^ h


def name(g: int) -> str:
    return ELEMENTS[g]


def _parity(x: int) -> int:
    return bin(x).count("1") & 1


@lru_cache(maxsize=8)
def twist_matrix(g: int) -> tuple:
    """Columns of the element on twists: column i is the image of the basis twist i (a 26-bit integer)."""
    if not 0 <= g < 8:
        raise ValueError("an element is a code 0…7")
    cols = []
    for i in range(_tw.dim(N)):
        z = 1 << i
        for bit, gen in GENERATORS.items():
            if g & bit:
                z = _tw.act(gen, z)
        cols.append(z)
    return tuple(cols)


def act(g: int, z: int) -> int:
    """The twist ζ∘g."""
    out = 0
    for i, c in enumerate(twist_matrix(g)):
        if (z >> i) & 1:
            out ^= c
    return out


def act_on_class(g: int, y: int) -> int:
    """The class bits of g(γ) for a curve γ with class bits y: the transpose of the action on twists."""
    return sum(_parity(c & y) << i for i, c in enumerate(twist_matrix(g)))


# ------------------------------------------------------------------ stabilisers and the census
@lru_cache(maxsize=1)
def subgroups() -> tuple:
    """The 16 subgroups of G as sorted tuples of codes."""
    out = set()
    for a in range(8):
        for b in range(8):
            for c in range(8):
                out.add(tuple(sorted({0, a, b, c, a ^ b, a ^ c, b ^ c, a ^ b ^ c})))
    return tuple(sorted(out, key=lambda H: (len(H), H)))


def subgroup_name(H) -> str:
    return "{" + ", ".join(ELEMENTS[g] for g in H) + "}"


def stabiliser(z: int) -> tuple:
    """The codes of the elements that fix the twist."""
    return tuple(g for g in range(8) if act(g, z) == z)


def stabiliser_code(z: int) -> int:
    """The stabiliser as a bitmask over the eight codes (bit 0 is always set)."""
    return sum(1 << g for g in stabiliser(z))


def _rank(vecs) -> int:
    return _tw.rank_f2(vecs)


@lru_cache(maxsize=32)
def fixed_dimension(H: tuple) -> int:
    """The dimension of the twists fixed by every element of H: 26 − rank of the stacked g + 1."""
    rows = []
    for g in H:
        if g:
            cols = twist_matrix(g)
            rows.extend(c ^ (1 << i) for i, c in enumerate(cols))
    return _tw.dim(N) - _rank(rows)


def _mobius(H: tuple, K: tuple) -> int:
    k = (len(K) // len(H)).bit_length() - 1
    return (-1) ** k * 2 ** (k * (k - 1) // 2)


def census() -> dict:
    """{subgroup H: (fixed dimension, number of twists whose stabiliser is exactly H)}, by Möbius inversion over the subgroups
    above H: exactly(H) = Σ_{K ⊇ H} μ(H, K) 2^{dim Fix K}, μ(H, K) = (−1)^k 2^{k(k−1)/2} for |K/H| = 2^k."""
    S = subgroups()
    out = {}
    for H in S:
        tot = sum(_mobius(H, K) * 2 ** fixed_dimension(K) for K in S if set(H) <= set(K))
        out[H] = (fixed_dimension(H), tot)
    if sum(v[1] for v in out.values()) != 1 << _tw.dim(N):
        raise ArithmeticError("the census does not add up to all twists")
    return out


def _byte_tables(g: int) -> np.ndarray:
    """Four lookup tables of 256 entries: the image of z is the XOR of the images of its four bytes."""
    cols = twist_matrix(g)
    T = np.zeros((4, 256), dtype=np.uint32)
    for k in range(4):
        for v in range(256):
            out = 0
            for j in range(8):
                i = 8 * k + j
                if (v >> j) & 1 and i < len(cols):
                    out ^= cols[i]
            T[k, v] = out
    return T


def stabiliser_codes(chunk: int = 1 << 22) -> np.ndarray:
    """The stabiliser code of every one of the 2²⁶ twists (uint8; 64 MB), by tables: the second route to ``census``."""
    n = 1 << _tw.dim(N)
    out = np.zeros(n, dtype=np.uint8)
    tabs = {g: _byte_tables(g) for g in range(1, 8)}
    for i0 in range(0, n, chunk):
        z = np.arange(i0, min(i0 + chunk, n), dtype=np.uint32)
        code = np.ones(z.size, dtype=np.uint8)
        for g, T in tabs.items():
            img = T[0][z & 0xFF] ^ T[1][(z >> 8) & 0xFF] ^ T[2][(z >> 16) & 0xFF] ^ T[3][(z >> 24) & 0xFF]
            code |= (img == z).astype(np.uint8) << np.uint8(g)
        out[i0:i0 + z.size] = code
    return out


def census_from_codes(codes: np.ndarray) -> dict:
    """{subgroup: number of twists with exactly that stabiliser} from ``stabiliser_codes``."""
    counts = np.bincount(codes, minlength=256)
    out = {}
    for H in subgroups():
        out[H] = int(counts[sum(1 << g for g in H)])
    if sum(out.values()) != codes.size:
        raise ArithmeticError("a stabiliser code is not a subgroup")
    return out


def cp_keepers() -> int:
    """The twists fixed by R or by RW₁₄₃, the two mirror-type elements that fix p_F = i/√143 and so can act as CP at the home
    (FF-25): 2·2¹⁴ − 2¹², from the fixed dimensions."""
    a, b = fixed_dimension((0, 4)), fixed_dimension((0, 7))
    return 2 ** a + 2 ** b - 2 ** fixed_dimension((0, 3, 4, 7))


def check_thetachar() -> dict:
    """Third route to the census.  An invariant spin structure exists (``mtft.thetachar``: 128), so spin structures and twists
    are isomorphic G-sets; the package's frozen census of spin structures (computed from its own homology action) must give
    the same fixed dimension for every element and the same number of orbits of each size."""
    from mtft import thetachar
    C = thetachar.census()
    key = {1: "W11", 2: "W13", 3: "W11*W13", 4: "STAR", 5: "W11*STAR", 6: "W13*STAR", 7: "W11*W13*STAR"}
    dims = {ELEMENTS[g]: (fixed_dimension((0, g)), C["element_fixed"][k]["affine_dim"]) for g, k in key.items()}
    ours = {}
    for H, (_, n) in census().items():
        ours[8 // len(H)] = ours.get(8 // len(H), 0) + n // (8 // len(H))
    theirs = {int(k): v["even_orbits"] + v["odd_orbits"] for k, v in C["orbit_sizes"].items()}
    return {"fixed dimensions (ours, thetachar)": dims, "orbits by size (ours, thetachar)": {k: (ours[k], theirs[k]) for k in sorted(theirs)},
            "agree": all(a == b for a, b in dims.values()) and all(ours[k] == theirs[k] for k in theirs)}


def _decode(code: int) -> tuple:
    return tuple(g for g in range(8) if (code >> g) & 1)


def vacua(V: np.ndarray, codes: np.ndarray, k: int = 9) -> list:
    """The k lowest orbits of a landscape (``twist_energy.landscape``; twist 0 is nan): for each, the cost (V − V_min)/|V_min|,
    the orbit's size and stabiliser, and its lowest twist.  Orbits are exact ties (the landscape depends only on the lengths
    of the twisted geodesics), so the first twist of a value carries its orbit."""
    order = np.argsort(V, kind="stable")
    vmin = float(V[order[0]])
    seen, out = set(), []
    for j in order:
        if len(out) >= k or not np.isfinite(V[j]):
            break
        j = int(j)
        if j in seen:
            continue
        orb = {act(g, j) for g in range(8)}
        seen |= orb
        out.append({"cost": (float(V[j]) - vmin) / abs(vmin), "orbit": len(orb),
                    "stabiliser": subgroup_name(_decode(int(codes[j]))), "twist": min(orb)})
    return out


def lowest_with_stabiliser(V: np.ndarray, codes: np.ndarray, H, exactly: bool = True) -> tuple:
    """(the lowest twist whose stabiliser is H, or contains H when exactly is False, and its value) on a landscape V."""
    mask = sum(1 << g for g in H)
    sel = codes == mask if exactly else (codes & mask) == mask
    sel &= np.isfinite(V)
    if not sel.any():
        return None, None
    idx = np.flatnonzero(sel)
    j = idx[np.argmin(V[idx])]
    return int(j), float(V[j])


# ------------------------------------------------------------------ the classes of geodesics
def _ell_class_bits(lmax: float):
    """(class bits, ℤ²⁹ class) of the shortest geodesic in each class mod 2 up to lmax (with the class matrices' route)."""
    seen = {}
    for L, ell, cls in _wl.primitive_classes(lmax, N):
        y = _tw.class_bits(cls, N)
        if y and y not in seen:
            seen[y] = cls
    return seen


def check_class_action(lmax: float = 16.0) -> dict:
    """The transpose action against the class matrices of ``involutions`` (route 2) on the shortest geodesic of every class."""
    mats = {g: _tw.matrix(gen) for g, gen in ((1, "W11"), (2, "W13"), (4, "mirror"))}

    def image(M, cls):
        out = [0] * len(cls)
        for e, c in enumerate(cls):
            if c:
                for j, m in enumerate(M[e]):
                    out[j] += c * m
        return out

    bad = 0
    classes = _ell_class_bits(lmax)
    for y, cls in classes.items():
        for g, M in mats.items():
            if _tw.class_bits(image(M, cls), N) != act_on_class(g, y):
                bad += 1
    return {"classes": len(classes), "disagreements": bad}


def class_census(lmax: float = 16.0) -> dict:
    """{element: how many classes of geodesics up to lmax (mod 2, nonzero) it fixes}."""
    ys = [y for y, _ in _wl.shortest_by_class(lmax, N)]
    return {ELEMENTS[g]: sum(1 for y in ys if act_on_class(g, y) == y) for g in range(1, 8)}


@lru_cache(maxsize=1)
def _systoles() -> tuple:
    return _wl.systoles(N)


def systole_permutation(g: int) -> tuple:
    """Where the element sends each of the four systole classes (in ``walls.systoles()``'s order)."""
    S = _systoles()
    return tuple(S.index(act_on_class(g, y)) for y in S)


def systole_pattern(y: int) -> int:
    """The four-bit pattern of systoles that a wall along a curve of class y flips: bit s = y · systole_s mod 2."""
    return sum(_tw.intersection(y, s, N) << k for k, s in enumerate(_systoles()))


def check_pairing_theorem(lmax: float = 16.0) -> dict:
    """FF-22 S2.  A class fixed by an element keeps the set of systoles it flips (the intersection form mod 2 is invariant, the
    mirror reversing it only in sign), so that set is a union of the element's orbits on the systoles.  FF-22 found more on the
    classes to 16: a class fixed by an element that moves the systoles flips none of them or one orbit of two, and a class fixed
    by W₁₄₃ flips 0, 1 or 2.  Returns the (class, element) pairs checked, the exceptions to invariance, and for each element how
    many of the classes it fixes flip 0, 1, 2, 3, 4 systoles."""
    dist = {ELEMENTS[g]: [0] * 5 for g in range(1, 8)}
    bad = checked = 0
    for y, _ in _wl.shortest_by_class(lmax, N):
        p = systole_pattern(y)
        for g in range(1, 8):
            if act_on_class(g, y) != y:
                continue
            checked += 1
            dist[ELEMENTS[g]][bin(p).count("1")] += 1
            perm = systole_permutation(g)
            flipped = {k for k in range(4) if (p >> k) & 1}
            if {perm[k] for k in flipped} != flipped:
                bad += 1
    return {"fixed (class, element) pairs": checked, "exceptions": bad, "systoles flipped, by element": dist}


def least_geodesics_by_pattern(lmax: float = 16.0) -> dict:
    """{pattern: the shortest single geodesic whose wall flips exactly that pattern of systoles, with its trace and the elements
    fixing its class} (FF-22's pairings).  Not the least wall: two geodesics can be cheaper (``least_walls_by_pattern``)."""
    best = {}
    for y, L in _wl.shortest_by_class(lmax, N):
        p = systole_pattern(y)
        if L < best.get(p, (math.inf, 0))[0]:
            best[p] = (L, y)
    return {p: {"length": L, "trace": round(2 * math.cosh(L / 2)),
                "fixed by": tuple(ELEMENTS[g] for g in range(1, 8) if act_on_class(g, y) == y)}
            for p, (L, y) in sorted(best.items())}


def least_walls_by_pattern(radius: float = 16.0) -> dict:
    """{pattern: least N(Y) over classes whose wall flips exactly that pattern of systoles}, within the radius, with the count
    of classes per number of systoles flipped (FF-21 T2)."""
    ball = _wl.wall_ball(radius, N)
    best, by_j = {}, [0] * 5
    for y, (c, _) in ball.items():
        if not y:
            continue
        p = systole_pattern(y)
        by_j[bin(p).count("1")] += 1
        if c < best.get(p, math.inf):
            best[p] = c
    L = [min((v for p, v in best.items() if bin(p).count("1") == j), default=math.inf) for j in range(5)]
    return {"least wall per pattern": dict(sorted(best.items())), "least wall by number flipped": L,
            "classes by number flipped": by_j}


# ------------------------------------------------------------------ the pull on τ
@lru_cache(maxsize=8)
def pull_weights(r: float = 230.0, lmax: float = 14.0) -> tuple:
    """(per geodesic (∂V/∂Re τ, ∂V/∂Im τ) when it is twisted, the tail's) at the pattern τ (FF-21; within VE-01's model)."""
    from . import twist_energy as TE
    Sx, Sy = TE.gradient_kernels(r)
    k = -32 * TE._cv(r)
    W = k * TE._class_integrals(lmax, (Sx, Sy))
    W.setflags(write=False)
    t = TE.tail(lmax)
    return W, (float(k * TE.integrate(TE.TG ** -4 * Sx * t)), float(k * TE.integrate(TE.TG ** -4 * Sy * t)))


def _im_tau() -> float:
    from mtft.matter import twist_costs as TC
    return TC.tau().imag


def class_pull(y: int, r: float = 230.0, lmax: float = 14.0) -> float:
    """|∇V|_hyp from twisting only the geodesics of class bits y (both orientations)."""
    from . import twist_energy as TE
    _, Y, _ = TE.classes(lmax)
    W, _ = pull_weights(r, lmax)
    g = W[np.asarray(Y) == y].sum(axis=0)
    return _im_tau() * float(math.hypot(g[0], g[1]))


def pull(z: int, r: float = 230.0, lmax: float = 14.0, central: bool = True) -> float:
    """|∇V|_hyp of a twist (with the tail when central): the same number as ``twist_energy.hold``'s analytic gradient."""
    from . import twist_energy as TE
    if z == 0:
        return 0.0
    _, Y, _ = TE.classes(lmax)
    W, tail = pull_weights(r, lmax)
    g = W[TE.twisted(z, Y)].sum(axis=0)
    if central:
        g = g + np.array(tail)
    return _im_tau() * float(math.hypot(g[0], g[1]))


def pull_bound(r: float = 230.0, lmax: float = 14.0) -> dict:
    """A systole class's pull, and the sum of |∇V|_hyp over every other geodesic and over the tail: a bound on how far any
    twist's pull is from its band number times one stage (FF-21 post-run 4)."""
    from . import twist_energy as TE
    _, Y, _ = TE.classes(lmax)
    W, tail = pull_weights(r, lmax)
    S = set(_systoles())
    isys = np.isin(np.asarray(Y), list(S))
    stage = class_pull(_systoles()[0], r, lmax)
    rest = _im_tau() * float(np.hypot(W[~isys, 0], W[~isys, 1]).sum())
    tl = _im_tau() * float(math.hypot(*tail))
    return {"one stage (a systole class)": stage, "stages equal": [class_pull(y, r, lmax) / stage for y in _systoles()],
            "all other geodesics, summed": rest, "the tail": tl, "bound as a share of a stage": (rest + tl) / stage,
            "direction of a stage (Re, Im)": tuple(W[np.asarray(Y) == _systoles()[0]].sum(axis=0).tolist())}


# ------------------------------------------------------------------ the 20 fixed points of W₁₄₃
def _reduce(A: int, B: int, C: int) -> tuple:
    """Gauss reduction of a positive definite form."""
    while True:
        if C < A:
            A, B, C = C, -B, A
        elif abs(B) > A:
            k = (A - B) // (2 * A)
            B, C = B + 2 * k * A, A * k * k + B * k + C
        else:
            break
    if B < 0 and (abs(B) == A or A == C):
        B = -B
    return A, B, C


def _primitive_form(b: int, d: int) -> tuple:
    a = (1 + N * b * b) // d
    A, B, C = N * d, -2 * N * b, a
    g = math.gcd(math.gcd(A, B), C)
    return _reduce(A // g, B // g, C // g)


def _legendre(m: int, p: int) -> int:
    m %= p
    if m == 0:
        return 0
    return 1 if pow(m, (p - 1) // 2, p) == 1 else -1


def genus_sign(form) -> int:
    """χ₁₃ of a form: the Legendre symbol mod 13 of a value it represents prime to 13."""
    A, B, C = form
    for m in (A, C, A + B + C, A - B + C, 4 * A + 2 * B + C):
        if m % 13:
            return _legendre(m, 13)
    raise ArithmeticError("no value prime to 13 found")


def _transform(form, M) -> tuple:
    """The form of Mτ when τ has the form (A, B, C) (M of positive determinant), made primitive and reduced."""
    A, B, C = form
    (p, q), (r_, s) = M
    # τ = (sτ' − q)/(−rτ' + p): substitute and clear the denominator
    a2 = A * s * s - B * s * r_ + C * r_ * r_
    a1 = -2 * A * s * q + B * (s * p + q * r_) - 2 * C * r_ * p
    a0 = A * q * q - B * q * p + C * p * p
    g = math.gcd(math.gcd(a2, a1), a0)
    a2, a1, a0 = a2 // g, a1 // g, a0 // g
    if a2 < 0:
        a2, a1, a0 = -a2, -a1, -a0
    return _reduce(a2, a1, a0)


@lru_cache(maxsize=1)
def fricke_points(bmax: int = 400) -> tuple:
    """The 20 fixed points of W₁₄₃: (b, d, τ, reduced form, discriminant, genus sign χ₁₃, the class bits of γ), one per orbit,
    with the representative of smallest d (largest Im τ); p_F = i/√143 first."""
    found = {}
    for b in range(bmax):
        n = 1 + N * b * b
        for d in range(1, math.isqrt(n) + 1):
            for dd in {d, n // d} if n % d == 0 else ():
                for bb in (b, -b):
                    f = _primitive_form(bb, dd)
                    if f not in found or dd < found[f][1]:
                        found[f] = (bb, dd)
        if len(found) >= 20 and b > 30:
            break
    G = _tw.graph(N)
    out = []
    for f, (b, d) in sorted(found.items(), key=lambda kv: (kv[1][1], abs(kv[1][0]), kv[1][0])):
        a = (1 + N * b * b) // d
        gamma = ((a, b), (N * b, d))
        y = _tw.class_bits(G.cls(gamma), N)
        tau = complex(b, 1 / math.sqrt(N)) / d
        disc = f[1] ** 2 - 4 * f[0] * f[2]
        out.append({"b": b, "d": d, "tau": tau, "form": f, "discriminant": disc, "genus sign": genus_sign(f),
                    "gamma": gamma, "class bits": y})
    if len(out) != 20:
        raise ArithmeticError(f"found {len(out)} fixed points, not 20")
    return tuple(out)


def fricke_partners() -> tuple:
    """Where W₁₁ sends each fixed point of W₁₄₃ (indices into ``fricke_points``)."""
    from mtft.modular_units import wq_matrix
    pts = fricke_points()
    idx = {p["form"]: k for k, p in enumerate(pts)}
    W11 = wq_matrix(N, 11)
    out = []
    for p in pts:
        A, B, C = N * p["d"], -2 * N * p["b"], (1 + N * p["b"] ** 2) // p["d"]
        out.append(idx[_transform((A, B, C), W11)])
    return tuple(out)


def u_signs(dps: int = 25) -> tuple:
    """√13 · u at each fixed point, u = η(13τ)η(143τ)/(η(τ)η(11τ)) (second route to the genus signs; slowish)."""
    import mpmath as mp

    from mtft.modular_units import EtaQuotient
    u = EtaQuotient(N, {1: -1, 11: -1, 13: 1, 143: 1})
    out = []
    with mp.workdps(dps):
        for p in fricke_points():
            v = u.value(mp.mpc(p["b"], 1 / mp.sqrt(N)) / p["d"], dps)
            out.append(complex(mp.sqrt(13) * v))
    return tuple(out)


def check_fricke_partners() -> dict:
    """Second route to ``fricke_partners``: move each point by W₁₁ = [[66, 5], [143, 11]] numerically, read the image as
    (x + i/√143)/z, and take its form."""
    from mtft.modular_units import wq_matrix
    (a, b), (c, d) = wq_matrix(N, 11)
    pts = fricke_points()
    idx = {p["form"]: k for k, p in enumerate(pts)}
    out = []
    for p in pts:
        t = p["tau"]
        w = (a * t + b) / (c * t + d)
        z = round(1 / (math.sqrt(N) * w.imag))
        x = round(z * w.real)
        if abs(complex(x, 1 / math.sqrt(N)) / z - w) > 1e-9 or (1 + N * x * x) % z:
            raise ArithmeticError("an image is not a fixed point of W143")
        out.append(idx[_primitive_form(x, z)])
    return {"partners": tuple(out), "agree": tuple(out) == fricke_partners()}


def fibre_signs(z: int) -> tuple:
    """The signs c_j = ζ(γ_j) of a W₁₄₃-fixed twist at the 20 fixed points (+ at p_F)."""
    if act(3, z) != z:
        raise ValueError("the twist is not fixed by W143")
    return tuple(1 - 2 * _parity(z & p["class bits"]) for p in fricke_points())


def lefschetz(z: int) -> dict:
    """What the holomorphic Lefschetz formula makes of a W₁₄₃-fixed twist's signs: T = Σ c_j, the split of the twelve curve
    copies under the form flip, n₊ − n₋ = −¼ Σ s_j c_j on the half-forms of S0 ⊗ ζ, and its parity (the Arf invariant)."""
    c = fibre_signs(z)
    s = [p["genus sign"] for p in fricke_points()]
    T = sum(c)
    sc = sum(a * b for a, b in zip(s, c))
    if z and (T % 4 or sc % 4):
        raise ArithmeticError("a Lefschetz number is not a multiple of 4")
    n = -sc // 4
    return {"T": T, "curve copies (even, odd)": (6 - T // 4, 6 + T // 4) if z else (12, 0), "n+ - n-": n, "even": n % 2 == 0,
            "forced half-form zero modes": abs(n)}


def fixed_basis(g: int = 3) -> tuple:
    """A basis of the twists fixed by the element (default W₁₄₃)."""
    cols = twist_matrix(g)
    rows = [c ^ (1 << i) for i, c in enumerate(cols)]           # the matrix g + 1, by columns
    d = _tw.dim(N)
    # kernel of the matrix whose column i is rows[i]: solve over F2 by elimination on the transposed system
    M = [sum(((rows[j] >> i) & 1) << j for j in range(d)) for i in range(d)]
    piv, R = [], []
    for v in M:
        for p, rv in zip(piv, R):
            if (v >> p) & 1:
                v ^= rv
        if v:
            p = (v & -v).bit_length() - 1
            for k in range(len(R)):
                if (R[k] >> p) & 1:
                    R[k] ^= v
            piv.append(p)
            R.append(v)
    basis = []
    for f in (j for j in range(d) if j not in piv):
        x = 1 << f
        for p, rv in zip(piv, R):
            if (rv >> f) & 1:
                x |= 1 << p
        basis.append(x)
    return tuple(basis)


def fibre_census() -> dict:
    """Over all twists fixed by W₁₄₃: the distribution of T, the rank of the signs, the twists with every sign +, the range of
    n₊ − n₋, and the even parities (second route: ``mtft.thetachar``'s census of W₁₄₃-fixed spin structures)."""
    B = fixed_basis(3)
    n = 1 << len(B)
    k = np.arange(n, dtype=np.uint32)
    z = np.zeros(n, dtype=np.uint32)
    for i, v in enumerate(B):
        z ^= ((k >> np.uint32(i)) & np.uint32(1)) * np.uint32(v)
    from .twist_energy import _popcount32
    pts = fricke_points()
    s = np.array([p["genus sign"] for p in pts])
    C = np.zeros((n, len(pts)), dtype=np.int8)
    for j, p in enumerate(pts):
        C[:, j] = 1 - 2 * (_popcount32(z & np.uint32(p["class bits"])) & np.uint32(1)).astype(np.int8)
    T = C.sum(axis=1, dtype=np.int64)
    sc = (C * s).sum(axis=1, dtype=np.int64)
    nz = z != 0
    nn = -sc // 4
    funcs = [p["class bits"] for p in pts if p["class bits"]]
    restricted = [sum(_parity(b & y) << i for i, b in enumerate(B)) for y in funcs]
    vals, cnt = np.unique(T[nz], return_counts=True)
    allplus = int((T == len(pts)).sum())
    fix = {}
    for g in (1, 4):
        Tb = _byte_tables(g)
        fix[g] = (Tb[0][z & 0xFF] ^ Tb[1][(z >> 8) & 0xFF] ^ Tb[2][(z >> 16) & 0xFF] ^ Tb[3][(z >> 24) & 0xFF]) == z
    al = fix[1]
    inv = fix[1] & fix[4]
    ev = nn % 2 == 0
    return {"fixed twists": n, "T multiple of 4 except at O": bool(((T[nz] % 4) == 0).all()),
            "sum s c multiple of 4": bool(((sc % 4) == 0).all()), "T values": dict(zip(vals.tolist(), cnt.tolist())),
            "rank of the signs": _tw.rank_f2(restricted), "nontrivial signs": len(funcs), "every sign +": allplus,
            "n+ - n- range": (int(nn.min()), int(nn.max())), "even": int(ev.sum()),
            "even among the Atkin-Lehner-fixed": (int((ev & al).sum()), int(al.sum())),
            "even among the invariant": (int((ev & inv).sum()), int(inv.sum())),
            "at least one forced zero mode": int((nn != 0).sum()), "five forced zero modes": int((np.abs(nn) == 5).sum())}


# ------------------------------------------------------------------ FF-26's table of the two lifts
LIFT_CHARGES = {        # field: (form, Ŵ (pullback of forms, order 2), W̃ = Ŵ·R(−π), order 4 on fermions) at p_F, constant jets
    "eta (gaugino)": ("1", "+", "-i"),
    "psi, curve leg": ("dz̄", "-", "-i"),
    "psi, torus leg": ("dw̄", "+", "+i"),
    "chi": ("dz∧dw", "-", "+i"),
    "A_mu; A, torus leg": ("1; dw̄", "+", "+"),
    "A, curve leg": ("dz̄", "-", "-"),
    "phi (the Higgs)": ("dz∧dw", "-", "+"),
    "a graviton mode f": ("f", "f∘W = ±f", "the same"),
}
