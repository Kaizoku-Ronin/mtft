r"""mtft.seats — the four seats of X₀(143): their Eisenstein series, the fixed points of an involution, the values and jets of
forms at a point, and the Bergman direction there (SE-01, 2026-11-28).

EXACT formulas; CERTIFIED or NUMERICAL evaluations as each function says.  From records FF-24 (the graviton's tower by seat) and
FF-28 S4 (the Bergman direction), 25 November 2026, in the MTFT Python project under claude/experiments/.

A seat is a sign class ε = (ε₁₁, ε₁₃) of the Atkin–Lehner involutions W₁₁, W₁₃; the Fricke sign is ε₁₁ε₁₃.  The order is FF-24's:
(+,+), (−,+), (+,−), (−,−).  Every L² function and every holomorphic differential on X₀(143) splits into the four seats.

The continuum.  With B_p f(z) = f(pz) and E(z, s) the level-1 Eisenstein series,

    ℰ_ε(z, s) = ∏_p (B_p + ε_p)/(p^s + ε_p) · E(z, s) = [E(143z) + ε₁₃E(11z) + ε₁₁E(13z) + ε₁₁ε₁₃E(z)] / ((11^s + ε₁₁)(13^s + ε₁₃))

has constant term y^s + φ_ε(s) y^{1−s} with φ_ε = φ · ν₁₁ · ν₁₃, ν_p = (p^{1−s} + ε_p)/(p^s + ε_p).  It is also the package's four
cusp series (``mtft.maass.scattering``) on the seat vector (1, ε₁₃, ε₁₁, ε₁₁ε₁₃), an eigenvector of Φ(s): the second route.  Its
poles are the zeros of ζ(2s), at s = ρ/2, and the prime combs: s = 2πik/log p where ε_p = −1, s = (2k + 1)πi/log p where ε_p = +1.
On s = ½ + ir the combs decay at rate ½ and the ζ resonances at rate ¼ [Thm, Ext: RH, Alpöge 2026 with Claude; Lean, certified
21 Nov 2026 — FF-24 wrote "if RH holds"].  At s = 1 (Kronecker's limit formula) the three seats other than (+,+) are finite and
equal −(6/π) Σ_d c_d log(√d |η(dz)|²)/D_ε with c = (c₁₄₃, c₁₁, c₁₃, c₁) = (1, ε₁₃, ε₁₁, ε₁₁ε₁₃) and D_ε = (11 + ε₁₁)(13 + ε₁₃); the
fourth seat's is −log|u₁₄₃|/(10π), u₁₄₃ = η(z)η(143z)/(η(11z)η(13z)).  (+,+) has the pole 1/(14π(s − 1)).

The fixed points.  W_Q (Q ∥ N) fixes τ = (Qx + i√Q)/(Nz) whenever (N/Q)z | 1 + Qx², the root of the form
(Nz, −2Qx, (1 + Qx²)/((N/Q)z)) of discriminant −4Q; every fixed point in the upper half-plane is one of these.  Two such points are
the same point of X₀(N) iff they have the same key: the SL(2, ℤ)-reduced form of the point and the coset Γ₀(N)M of the matrix M
that carries the reduced root to the point (its bottom row in P¹(ℤ/N)).  The key is exact, unlike (j(τ), j(Nτ)), which cannot tell
some points from their mirror images (FF-28's fault).

The forms at a point.  The 13 weight-2 eigenforms of ``mtft.surface`` (an integral basis of each seat, from ``yukawa.al_eigenbasis``)
are read as differentials f dτ.  At a fixed point of an involution with sign ε the local coordinate s = (τ − τ₀)/(τ − τ̄₀) flips,
so f dτ = g(s) ds has only even Taylor orders when ε = −1 and only odd ones when ε = +1: at a Fricke point a Fricke-odd form has a
value and a Fricke-even form vanishes (FF-28 S3).  ``maass_jets`` gives the value and first jets of a frozen Maass form, normalised to
mean square 1 on the curve (FF-24 S6, S7: c = û(p) is the coupling of matter at p to that graviton).

The Bergman direction.  With G the Gram matrix ∫ f_i f̄_j dx dy of the 13, the Bergman kernel at p is K(p, p) = v^H G⁻¹ v, v = (f_i(p)),
and the direction of the thirteen that a value at p pulls on is B_p = Σ_i (G⁻¹ v)̄_i f_i (FF-28 S4).  The seats are orthogonal, so K
splits into four shares.  G comes from the frozen periods by Riemann's bilinear relation (route A, CERTIFIED to the periods) or by
hyperbolic quadrature (route B, ``surface.petersson``, DIAGNOSTIC).  Three closed forms gate it: ‖f₁₄₃ₐ₁‖² = 4 covol(143a1)/4π² and
‖f₁₁(τ) ± 13 f₁₁(13τ)‖² = 2(1 ± 4/14)·14·covol(11a1)/4π², with the covolumes from the curves' Weierstrass models.

Layers:

  SEATS, nu, scattering, seat_vector, check_scattering        the seats and their scattering functions, two routes
  eisenstein, eisenstein_from_cusps                          ℰ_ε(z, s), two routes
  zero_energy, residue_first_seat                            s = 1: Kronecker's limit, by η-products
  delay, delay_difference, comb_resonances, zeta_resonance   the continuum's delays at the edge and its resonances
  continuum_density, continuum_weight, epstein_check         the coupling of the continuum at a point (FF-24's 7|ℰ|²)
  fixed_points, point_key, involution_image, mirror_image, fixed_point_count
                                                             the fixed points of W_Q, exactly, with Ogg's count as second route
  cusp_forms, values, jets, canonical_vector, same_point     the 13 forms at a point; Taylor jets in the disc coordinate
  maass_norm, maass_jets                                     a frozen Maass form at a point, mean square 1
  gram, closed_form_norms, kernel, shares, direction, correlation, cusp_values
                                                             the Bergman kernel, its seat shares and its direction

What this is not: a statement that the four seats are physical sectors.  FF-24 reads the L² spectrum as the curve's share of the
graviton tower (its S2, a reading) and FF-28 reads the Bergman direction as the height the vector-like pairs pull on (its S4 under
its own hypotheses); the module computes the mathematics they rest on.
"""
from __future__ import annotations

import math
from functools import lru_cache

import mpmath as mp
import numpy as np

N = 143
PRIMES = (11, 13)
SEATS = ((1, 1), (-1, 1), (1, -1), (-1, -1))


def seat_name(e) -> str:
    return "(" + ",".join("+" if x > 0 else "−" for x in e) + ")"


def _check(e):
    e = tuple(int(x) for x in e)
    if e not in SEATS:
        raise ValueError("a seat is (ε11, ε13) with signs ±1")
    return e


# ------------------------------------------------------------------ scattering
def nu(p: int, s, e: int):
    """ν_p(s) = (p^{1−s} + ε)/(p^s + ε)."""
    s = mp.mpmathify(s)
    return (mp.mpf(p) ** (1 - s) + e) / (mp.mpf(p) ** s + e)


def scattering(s, seat):
    """φ_ε(s) = φ(s) ν₁₁(s) ν₁₃(s), the seat's scattering function (closed form)."""
    from mtft.maass.scattering import phi
    e11, e13 = _check(seat)
    return phi(s) * nu(11, s, e11) * nu(13, s, e13)


def seat_vector(seat) -> tuple:
    """The seat's vector over the package's cusps (inf, 1/11, 1/13, 0): (1, ε₁₃, ε₁₁, ε₁₁ε₁₃)."""
    e11, e13 = _check(seat)
    return (1, e13, e11, e11 * e13)


def check_scattering(s) -> dict:
    """Route 2: max over seats of |Φ(s)v − φ_ε(s)v| / |φ_ε(s)| with the package's Φ(s)."""
    from mtft.maass.scattering import scattering_matrix
    P = scattering_matrix(s, N)
    out = {}
    for e in SEATS:
        v = seat_vector(e)
        lam = scattering(s, e)
        res = max(abs(mp.fsum(P[i, j] * v[j] for j in range(4)) - lam * v[i]) for i in range(4))
        out[seat_name(e)] = float(res / abs(lam))
    return out


# ------------------------------------------------------------------ the seat's Eisenstein series
def eisenstein(z, s, seat):
    """ℰ_ε(z, s) from the level-1 series at 143z, 11z, 13z, z (route 1)."""
    from mtft.maass.scattering import eisenstein_level1 as E
    e11, e13 = _check(seat)
    z, s = mp.mpc(z), mp.mpmathify(s)
    num = E(143 * z, s) + e13 * E(11 * z, s) + e11 * E(13 * z, s) + e11 * e13 * E(z, s)
    return num / ((mp.mpf(11) ** s + e11) * (mp.mpf(13) ** s + e13))


def eisenstein_from_cusps(z, s, seat):
    """ℰ_ε(z, s) as the package's four cusp series on the seat vector (route 2)."""
    from mtft.maass.scattering import cusps
    from mtft.maass.scattering import eisenstein as Ec
    E = Ec(mp.mpc(z), mp.mpmathify(s), N)
    return mp.fsum(c * E[name] for c, name in zip(seat_vector(seat), cusps(N)))


def _reduce_sl2(w):
    """The reduced point of w under PSL(2, ℤ)."""
    w = mp.mpc(w)
    for _ in range(100000):
        w = mp.mpc(w.real - mp.floor(w.real + mp.mpf(1) / 2), w.imag)
        if abs(w) >= 1:
            return w
        w = -1 / w
    raise RuntimeError("reduction did not converge")


def log_eta_invariant(w):
    """log(√Im w · |η(w)|²), an SL(2, ℤ)-invariant function, evaluated at the reduced point."""
    w0 = _reduce_sl2(w)
    return mp.log(mp.sqrt(w0.imag)) + 2 * mp.log(abs(mp.eta(w0)))


def zero_energy(z, seat):
    """ℰ_ε(z, 1) by Kronecker's limit formula and η-products (route 2 at s = 1).  For (+,+), the constant term of the Laurent
    expansion at s = 1 (the series has the pole 1/(14π(s − 1)) there).  Level 1: E(z, s) = 3/(π(s − 1)) + (6/π)(γ − log 2 −
    log(√y|η(z)|²)) − 36ζ′(2)/π³ + O(s − 1), the last term from 1/(2ζ(2s))."""
    e11, e13 = _check(seat)
    z = mp.mpc(z)
    c = {143: 1, 11: e13, 13: e11, 1: e11 * e13}
    h = {d: log_eta_invariant(d * z) for d in c}                  # log(√(d y)|η(dz)|²), Im(dz) = d y
    if seat != (1, 1):
        D = (11 + e11) * (13 + e13)
        return -(6 / mp.pi) * mp.fsum(c[d] * h[d] for d in c) / D
    # (+,+): finite part of [Σ_d E(dz, s)] / ((11^s + 1)(13^s + 1)) at s = 1
    k0 = (6 / mp.pi) * (mp.euler - mp.log(2)) - 36 * mp.zeta(2, derivative=1) / mp.pi ** 3       # E(z, s) = 3/(π(s − 1)) + k0 − (6/π)h + …
    K = mp.fsum(k0 - (6 / mp.pi) * h[d] for d in c)
    D1 = 168
    dD = 14 * 11 * mp.log(11) + 12 * 13 * mp.log(13)
    return K / D1 - (12 / mp.pi) * dD / D1 ** 2


def residue_first_seat():
    """The residue of ℰ₊₊ at s = 1: 4 · (3/π) / 168 = 1/(14π)."""
    return 1 / (14 * mp.pi)


# ------------------------------------------------------------------ delays and resonances
def delay(seat):
    """The time delay of the seat at the edge of the continuum, −(d/ds) log φ_ε(s) at s = ½ (lengths in R_C)."""
    f = lambda s: mp.log(-scattering(s, seat))                       # φ_ε(½) = −1
    return -mp.diff(f, mp.mpf(1) / 2)


def delay_difference(seat):
    """delay(ε) − delay(+,+) in closed form: Σ_{p: ε_p = −1} 4√p log p/(p − 1)."""
    e = _check(seat)
    return mp.fsum(4 * mp.sqrt(p) * mp.log(p) / (p - 1) for p, x in zip(PRIMES, e) if x < 0)


def comb_resonances(seat, kmax: int = 3) -> list:
    """The poles of the seat's ν factors: s = 2πik/log p (ε_p = −1) or (2k + 1)πi/log p (ε_p = +1), k = 0…kmax (Re s = 0, so
    r = Im s with decay rate ½ on s = ½ + ir)."""
    out = []
    for p, x in zip(PRIMES, _check(seat)):
        for k in range(kmax + 1):
            im = (2 * k if x < 0 else 2 * k + 1) * mp.pi / mp.log(p)
            out.append((p, mp.mpc(0, im)))
    return out


def zeta_resonance(k: int = 1):
    """The k-th ζ resonance of every seat: s = ρ_k/2 = ¼ + iγ_k/2, with λ = s(1 − s).  Re s = ¼ for every k is RH
    [Thm, Ext: Alpöge 2026 with Claude; Lean, certified 21 Nov 2026]."""
    s = mp.zetazero(k) / 2
    return s, s * (1 - s)


# ------------------------------------------------------------------ the continuum at a point
AREA = 56 * math.pi                                                     # the area of X₀(143)


def continuum_density(z, r, seat):
    """FF-24's coupling density of the seat's continuum at z per unit r: (area/8π) |ℰ_ε(z, ½ + ir)|² = 7|ℰ_ε|²."""
    return (AREA / (8 * math.pi)) * abs(eisenstein(z, mp.mpf(1) / 2 + 1j * mp.mpmathify(r), seat)) ** 2


def continuum_weight(z, R: float, seat, nodes: int = 24) -> float:
    """∫₀^R continuum_density dr by Gauss–Legendre (the density vanishes like r² at the edge)."""
    x, w = np.polynomial.legendre.leggauss(nodes)
    r = (x + 1) * R / 2
    return float(sum(wi * float(continuum_density(z, ri, seat)) for ri, wi in zip(r, w)) * R / 2)


def _sum_m_inv_sq2(a):
    """Σ_{m ∈ ℤ} (m² + a)^{−2} in closed form, a > 0."""
    t = mp.pi * mp.sqrt(a)
    return mp.pi / (2 * a ** mp.mpf(1.5)) * mp.coth(t) + mp.pi ** 2 / (2 * a) / mp.sinh(t) ** 2


def epstein_check(nmax: int = 400) -> dict:
    """FF-24's identity at p_F = i/√143 and s = 2: ℰ₊₊ = 143(Z_A + Z_B)/(ζ(4)·122·170) and ℰ₋₋ = 143(Z_A − Z_B)/(ζ(4)·120·168), with
    Z_A, Z_B the Epstein zeta functions of x² + 143y² and 11x² + 13y², summed in m in closed form and in n to nmax with the tail
    π ζ(3, nmax)/(2c^{3/2})."""
    tail = lambda c: mp.pi / (2 * mp.mpf(c) ** mp.mpf(1.5)) * mp.zeta(3, nmax)      # n ≥ nmax, where coth = 1 to all digits
    ZA = 2 * mp.zeta(4) + 2 * (mp.fsum(_sum_m_inv_sq2(143 * n * n) for n in range(1, nmax)) + tail(143))
    ZB = (2 * mp.zeta(4) + 2 * (mp.fsum(_sum_m_inv_sq2(mp.mpf(13 * n * n) / 11) for n in range(1, nmax)) + tail(mp.mpf(13) / 11))) / 121
    pF = mp.mpc(0, 1 / mp.sqrt(143))
    out = {}
    for e, val in (((1, 1), 143 * (ZA + ZB) / (mp.zeta(4) * 122 * 170)), ((-1, -1), 143 * (ZA - ZB) / (mp.zeta(4) * 120 * 168))):
        E = eisenstein(pF, 2, e)
        out[seat_name(e)] = {"lattice sums": float(val), "series": float(E.real), "relative difference": float(abs(E - val) / abs(val))}
    return out


# ------------------------------------------------------------------ fixed points of an involution
def _reduce_form(A: int, B: int, C: int):
    """(reduced form, M) with M ∈ SL(2, ℤ) carrying the reduced form's root to the root of (A, B, C)."""
    M = [[1, 0], [0, 1]]

    def right(g):                                              # M ↦ M g
        (a, b), (c, d) = M
        (p, q), (r_, s) = g
        M[:] = [[a * p + b * r_, a * q + b * s], [c * p + d * r_, c * q + d * s]]

    for _ in range(10000):
        if C < A:                                              # τ₀ ↦ −1/τ₀ : form (C, −B, A); M ↦ M S⁻¹
            A, B, C = C, -B, A
            right([[0, 1], [-1, 0]])
        elif abs(B) > A:                                       # τ₀ ↦ τ₀ + k
            k = (A - B) // (2 * A)
            B, C = B + 2 * k * A, A * k * k + B * k + C          # the new root is τ₀ − k: M ↦ M T^k
            right([[1, k], [0, 1]])
        else:
            break
    if B < 0 and abs(B) == A:
        B = A                                                  # k = 1: (A, −A, C) → (A, A, C)
        right([[1, 1], [0, 1]])
    elif B < 0 and A == C:
        A, B, C = C, -B, A
        right([[0, 1], [-1, 0]])
    return (A, B, C), ((M[0][0], M[0][1]), (M[1][0], M[1][1]))


def _p1(c: int, d: int, n: int = N) -> tuple:
    """The class of (c : d) in P¹(ℤ/n) for squarefree n, prime by prime."""
    out = []
    for p in _primes(n):
        cc, dd = c % p, d % p
        out.append((1, dd * pow(cc, -1, p) % p) if cc else (0, 1))
    return tuple(out)


def _primes(n: int) -> tuple:
    out, m, p = [], n, 2
    while p * p <= m:
        while m % p == 0:
            out.append(p)
            m //= p
        p += 1
    if m > 1:
        out.append(m)
    if len(set(out)) != len(out):
        raise ValueError("squarefree levels only")
    return tuple(out)


def point_key(form, n: int = N) -> tuple:
    """The exact key of the CM point that is the root (Im > 0) of the positive definite form (A, B, C): equal keys iff the points
    are Γ₀(n)-equivalent (for discriminants other than −3 and −4)."""
    A, B, C = form
    g = math.gcd(math.gcd(A, B), C)
    red, M = _reduce_form(A // g, B // g, C // g)
    _, (c, d) = M
    # τ = M τ₀; Γ₀(n) M is fixed by the bottom row of M
    return red, _p1(c, d, n)


def _form_of_point(Q: int, x: int, z: int, n: int = N) -> tuple:
    A, B, C = n * z, -2 * Q * x, (1 + Q * x * x) // ((n // Q) * z)
    return A, B, C


def fixed_points(Q: int, n: int = N, zmax: int = 200) -> tuple:
    """The fixed points of W_Q on X₀(n), one per point: dicts with the representative of largest Im τ = (Qx + i√Q)/(nz), its form
    and key.  Searched over z ≤ zmax and x mod (n/Q)z; ``fixed_point_count`` is the second route."""
    if n % Q or math.gcd(Q, n // Q) != 1 or Q == 1:
        raise ValueError("W_Q needs Q ∥ n, Q > 1")
    m = n // Q
    found = {}
    for z in range(1, zmax + 1):
        for x in range(m * z):
            if (1 + Q * x * x) % (m * z):
                continue
            for xx in {x, x - m * z}:                              # the representative nearest 0
                f = _form_of_point(Q, xx, z, n)
                k = point_key(f, n)
                if k not in found:
                    found[k] = (z, xx, f)
    out = []
    for k, (z, x, f) in sorted(found.items(), key=lambda kv: (kv[1][0], abs(kv[1][1]), kv[1][1])):
        tau = complex(Q * x, math.sqrt(Q)) / (n * z)
        g = math.gcd(math.gcd(*f[:2]), f[2])
        out.append({"x": x, "z": z, "tau": tau, "form": f, "primitive form": tuple(v // g for v in f),
                    "discriminant": (f[1] ** 2 - 4 * f[0] * f[2]) // (g * g), "key": k})
    return tuple(out)


def _class_number(D: int) -> int:
    """The number of reduced primitive positive definite forms of discriminant D < 0."""
    h, a = 0, 1
    while 3 * a * a <= -D:
        for b in range(-a + 1, a + 1):
            if (b * b - D) % (4 * a):
                continue
            c = (b * b - D) // (4 * a)
            if c < a or math.gcd(math.gcd(a, b), c) != 1:
                continue
            if b < 0 and a == c:
                continue
            h += 1
        a += 1
    return h


def fixed_point_count(Q: int, n: int = N) -> int:
    """Ogg's count of the fixed points of W_Q on X₀(n) for Q > 4 and n/Q odd: (h(−4Q) + [Q ≡ 3 mod 4] h(−Q)) ∏_{p | n/Q}
    (1 + (−Q/p))."""
    if Q <= 4 or (n // Q) % 2 == 0:
        raise ValueError("implemented for Q > 4 and odd n/Q")
    h = _class_number(-4 * Q) + (_class_number(-Q) if Q % 4 == 3 else 0)
    for p in (_primes(n // Q) if n // Q > 1 else ()):
        h *= 1 + _legendre(-Q, p)
    return h


def _legendre(a: int, p: int) -> int:
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def _transform(form, M) -> tuple:
    """The form whose root is M·(root of form), for M of positive determinant."""
    A, B, C = form
    (p, q), (r_, s) = M
    a2 = A * s * s - B * s * r_ + C * r_ * r_
    a1 = -2 * A * s * q + B * (s * p + q * r_) - 2 * C * r_ * p
    a0 = A * q * q - B * q * p + C * p * p
    if a2 < 0:
        a2, a1, a0 = -a2, -a1, -a0
    return a2, a1, a0


def involution_image(Q: int, point: dict, n: int = N) -> tuple:
    """The key of W_Q applied to a fixed point (W_Q commutes with every W_Q′ on X₀(n), so the image is again a fixed point)."""
    from mtft.modular_units import wq_matrix
    return point_key(_transform(point["form"], wq_matrix(n, Q)), n)


def mirror_image(point: dict, n: int = N) -> tuple:
    """The key of the mirror image τ ↦ −τ̄."""
    A, B, C = point["form"]
    return point_key((A, -B, C), n)


# ------------------------------------------------------------------ the 13 forms at a point
@lru_cache(maxsize=1)
def _basis(prec: int = 400):
    from mtft.surface.yukawa import al_eigenbasis, load_basis
    forms, labels, _dens, vecs = al_eigenbasis(load_basis(), prec=prec)
    coefs = [np.array([float(x) for x in f]) for f in forms]
    return coefs, [tuple(int(v) for v in l) for l in labels], vecs, forms


def cusp_forms() -> tuple:
    """(q-expansion coefficients as float arrays, seat labels (ε₁₁, ε₁₃)) of the 13 integral eigenforms."""
    coefs, labels, _, _ = _basis()
    return coefs, labels


def values(tau) -> np.ndarray:
    """The 13 forms' values f_i(τ) (coefficients of dτ) at the points τ: shape (13, len(τ)) (NUMERICAL, double)."""
    from mtft.surface.zero_mode import eval_forms
    coefs, labels = cusp_forms()
    return eval_forms(coefs, labels, np.atleast_1d(np.asarray(tau, complex)))


def cusp_values(Q: int = 1) -> np.ndarray:
    """The 13 forms' 'values' at the cusp W_Q(∞) in its local coordinate: ε_Q(f_i) a₁(f_i) (the common factor 1/2πi dropped)."""
    coefs, labels = cusp_forms()
    sign = {1: lambda e: 1, 11: lambda e: e[0], 13: lambda e: e[1], 143: lambda e: e[0] * e[1]}[Q]
    return np.array([sign(l) * c[1] for c, l in zip(coefs, labels)], dtype=complex)


def jets(tau0, order: int = 4, rho: float = 0.25, M: int = 64) -> np.ndarray:
    """Taylor coefficients g_k (k = 0…order) of each form's differential f dτ = g(s) ds in s = (τ − τ₀)/(τ − τ̄₀), by Cauchy's
    formula on |s| = ρ: shape (13, order + 1) (NUMERICAL)."""
    tau0 = complex(tau0)
    s = rho * np.exp(2j * np.pi * np.arange(M) / M)
    tau = (tau0 - np.conj(tau0) * s) / (1 - s)
    g = values(tau) * ((tau0 - np.conj(tau0)) / (1 - s) ** 2)
    c = np.fft.fft(g, axis=1) / M
    return c[:, : order + 1] / rho ** np.arange(order + 1)


def canonical_vector(tau) -> np.ndarray:
    """The point's image under the canonical map, as a unit vector up to phase (the 13 values, normalised)."""
    v = values(tau)[:, 0]
    k = int(np.argmax(np.abs(v)))
    v = v / v[k]
    return v / np.linalg.norm(v)


def same_point(t1, t2, tol: float = 1e-8) -> bool:
    """Whether two points of the upper half-plane are the same point of X₀(143), by their canonical vectors (X₀(143) is not
    hyperelliptic, so the canonical map is an embedding)."""
    return bool(np.linalg.norm(canonical_vector(t1) - canonical_vector(t2)) < tol)


# ------------------------------------------------------------------ Maass forms at a point
@lru_cache(maxsize=128)
def maass_norm(fid: str) -> float:
    """The mean square of a frozen Maass form on the curve, ∫_{F*}|u|²/(area of F* = 14π) (``maass.ford.gram``; CERTIFIED)."""
    from mtft.maass import ford, spectrum
    return float(ford.gram([spectrum.form(fid)])[0, 0]) / (14 * math.pi)


def maass_jets(fid: str, tau0, h: float = 0.02) -> dict:
    """Value, ∂_X, ∂_Y and ∂_X∂_Y of the form normalised to mean square 1, in X = (x − x₀)/y₀, Y = (y − y₀)/y₀ (FF-24's coordinates),
    by central differences with one Richardson step (NUMERICAL, about 10⁻⁶)."""
    from mtft.maass import spectrum
    f = spectrum.form(fid)
    x0, y0 = complex(tau0).real, complex(tau0).imag
    k = 1 / math.sqrt(maass_norm(fid))

    def u(X, Y):
        return k * float(spectrum.evaluate(f, x0 + X * y0, y0 + Y * y0))

    def d(hh):
        dx = (u(hh, 0) - u(-hh, 0)) / (2 * hh)
        dy = (u(0, hh) - u(0, -hh)) / (2 * hh)
        dxy = (u(hh, hh) - u(hh, -hh) - u(-hh, hh) + u(-hh, -hh)) / (4 * hh * hh)
        return np.array([dx, dy, dxy])

    a, b = d(h), d(2 * h)
    dx, dy, dxy = (4 * a - b) / 3
    return {"id": fid, "value": u(0, 0), "d/dX": dx, "d/dY": dy, "d2/dXdY": dxy}


# ------------------------------------------------------------------ the Bergman kernel
@lru_cache(maxsize=2)
def gram(route: str = "periods") -> np.ndarray:
    """The Gram matrix G_ij = ∫ f_i f̄_j dx dy of the 13 forms.  "periods": (i/2) P I⁻¹ P^H from the frozen period matrix and the
    intersection matrix of the cycles (Riemann's bilinear relation; CERTIFIED to the periods).  "quadrature": hyperbolic quadrature
    on the glued Manin mesh (``surface.petersson``; DIAGNOSTIC, about 0.5 % high)."""
    if route == "periods":
        from mtft.surface import frozen as FR
        _, _, vecs, _ = _basis()
        d = FR.x0143()
        Q = d["period_Q"]
        P = Q[:13] + 1j * Q[13:]
        V = np.array([[float(x) for x in v] for v in vecs])
        Pe = V @ P
        Icup = np.linalg.inv(d["intersection_cycles"].astype(float))
        G = 0.5j * (Pe @ Icup @ Pe.conj().T)
    elif route == "quadrature":
        import contextlib
        import io

        from mtft.surface import petersson as PET
        with contextlib.redirect_stdout(io.StringIO()):
            G = PET.petersson_gate()["G1"]
    else:
        raise ValueError("route is 'periods' or 'quadrature'")
    G = (G + G.conj().T) / 2
    G.setflags(write=False)
    return G


def _seat_index(seat) -> list:
    _, labels = cusp_forms()
    return [i for i, l in enumerate(labels) if l == tuple(seat)]


def kernel(v, route: str = "periods") -> float:
    """K = v^H G⁻¹ v for a vector of the 13 values at a point."""
    v = np.asarray(v, complex)
    return float(np.real(v.conj() @ np.linalg.solve(gram(route), v)))


def shares(v, route: str = "periods") -> dict:
    """The seat shares of the Bergman kernel for a vector of the 13 values at a point (pass ``values(τ)[:, 0]`` or
    ``cusp_values(Q)``), with the Fricke-even share and K."""
    v = np.asarray(v, complex)
    G = gram(route)
    K = kernel(v, route)
    out = {}
    for e in SEATS:
        i = _seat_index(e)
        vs = v[i]
        out[seat_name(e)] = float(np.real(vs.conj() @ np.linalg.solve(G[np.ix_(i, i)], vs))) / K
    out["Fricke-even"] = out["(+,+)"] + out["(−,−)"]
    out["K"] = K
    return out


def direction(v, route: str = "periods") -> np.ndarray:
    """The Bergman direction B_p = Σ_i c_i f_i for a vector v of values at p: c = conj(G⁻¹ v)."""
    return np.conj(np.linalg.solve(gram(route), np.asarray(v, complex)))


def correlation(v1, v2, route: str = "periods") -> float:
    """|K(p, q)| / √(K(p, p) K(q, q)): the cosine between the Bergman directions of two points (its square is FF-28's overlap)."""
    G = gram(route)
    v1, v2 = np.asarray(v1, complex), np.asarray(v2, complex)
    k12 = v2.conj() @ np.linalg.solve(G, v1)
    return float(abs(k12) / math.sqrt(kernel(v1, route) * kernel(v2, route)))


def _covolume(a1, a2, a3, a4, a6) -> float:
    """The covolume of the period lattice of y² + a1xy + a3y = x³ + a2x² + a4x + a6 with Δ < 0 (one real root): Ω·Ω′/2, the real
    period Ω = 2∫_{e}^{∞} dx/√F and Ω′ = 2∫_{−∞}^{e} dx/√|F|, F = 4x³ + b2x² + 2b4x + b6."""
    b2, b4, b6 = a1 * a1 + 4 * a2, 2 * a4 + a1 * a3, a3 * a3 + 4 * a6
    with mp.workdps(30):
        roots = mp.polyroots([4, b2, 2 * b4, b6])
        real = [r.real for r in roots if abs(r.imag) < mp.mpf(10) ** -20]
        if len(real) != 1:
            raise ValueError("implemented for one real root")
        e = real[0]
        F = lambda x: 4 * x ** 3 + b2 * x ** 2 + 2 * b4 * x + b6
        Om = 2 * mp.quad(lambda x: 1 / mp.sqrt(abs(F(x))), [e, e + 1, mp.inf])
        Omp = 2 * mp.quad(lambda x: 1 / mp.sqrt(abs(F(x))), [-mp.inf, e - 1, e])
        return float(Om * Omp / 2)


def closed_form_norms() -> dict:
    """The three closed forms of FF-28 S4 against route A: 143a1 = [0, −1, 1, −1, −2] (modular degree 4) and 11a1 =
    [0, −1, 1, −10, −20] (a₁₃ = 4, index 14)."""
    c143 = _covolume(0, -1, 1, -1, -2)
    c11 = _covolume(0, -1, 1, -10, -20)
    G = gram("periods")
    coefs, _ = cusp_forms()
    i_pp = _seat_index((1, 1))[0]
    i_mm = _seat_index((-1, -1))[0]
    pi2 = 4 * math.pi ** 2
    out = {"covolume 143a1": c143, "covolume 11a1": c11}
    out["143a1"] = (float(np.real(G[i_pp, i_pp])) / coefs[i_pp][1] ** 2, 4 * c143 / pi2)
    out["f11 - 13 f11(13τ)"] = (float(np.real(G[i_mm, i_mm])) / coefs[i_mm][1] ** 2, 2 * (1 - 4 / 14) * 14 * c11 / pi2)
    # f11 = η(τ)²η(11τ)², and the two old forms f11(τ) ∓ 13 f11(13τ), found in their seats by their first 80 coefficients
    n = 81
    f11 = _eta_product({1: 2, 11: 2}, n)
    b13 = np.zeros(n)
    b13[13::13] = f11[1: len(b13[13::13]) + 1]
    out["a13 of 11a1"] = int(f11[13])
    for name, e, sgn, cf in (("f11 - 13 f11(13τ)", (-1, -1), -1, 1 - 4 / 14), ("f11 + 13 f11(13τ)", (-1, 1), 1, 1 + 4 / 14)):
        target = f11 + sgn * 13 * b13
        idx = _seat_index(e)
        B = np.array([coefs[i][1:n] for i in idx]).T
        sol, *_ = np.linalg.lstsq(B, target[1:n], rcond=None)
        Gs = G[np.ix_(idx, idx)]
        out[name] = (float(np.real(sol @ Gs @ sol)), 2 * cf * 14 * c11 / pi2)
        out[f"fit residual of {name}"] = float(np.max(np.abs(B @ sol - target[1:n])))
    return out


def _eta_product(r: dict, n: int) -> np.ndarray:
    """q-expansion to q^{n−1} of ∏ η(dτ)^{r_d} for Σ d r_d = 24 (leading power q¹)."""
    out = np.zeros(n)
    out[1] = 1.0
    for d, e in r.items():
        for k in range(1, n):
            if d * k >= n:
                break
            for _ in range(abs(e)):
                if e > 0:                                           # multiply by (1 − q^{dk})
                    out[d * k:] = out[d * k:] - out[: n - d * k]
                else:                                               # divide by (1 − q^{dk})
                    for m in range(d * k, n):
                        out[m] += out[m - d * k]
    return out
