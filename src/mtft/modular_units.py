"""mtft.modular_units — charges at the cusps: η-quotients on Γ₀(N) (v1.2.0, wave 10; ledger entry MU-01).

An η-quotient g(τ) = ∏_{δ | N} η(δτ)^{r_δ} has no zero and no pole in the upper half-plane, so on X₀(N) everything it does
happens at the cusps.  When it is a function on the curve (a *modular unit*) its divisor is a set of whole-number charges at
the cusps that sum to zero, and d log g is a field with no source anywhere on the open curve and a flux of 2π·ord through the
loop round each cusp.  That is the two-dimensional form of Misner and Wheeler's "charge without charge" (1957), and on the
curve, unlike in their picture, the charges are quantized: a charge pattern is carried by a single-valued potential only
after it is multiplied by its order in the cuspidal group.

What is here (EXACT unless marked):

* :class:`EtaQuotient` — exponents on the divisors of N; weight; Ligozat's conditions; the order at every cusp (Ligozat's
  formula, ``mtft.lines.rademacher.cusp_order``); q-expansions with integer coefficients; values to any precision (mpmath);
  products, quotients and powers.
* :meth:`EtaQuotient.atkin_lehner` — the image under W_Q for Q exactly dividing N, *with its constant*:

      g |_k W_Q  =  √(Q^k / ∏ gcd(δ, Q)^{r_δ}) · exp(πi E) · ∏ η((Q∗δ)τ)^{r_δ},     Q∗δ = δQ / gcd(δ, Q)²,

  where E is a rational number read from Dedekind sums (Rademacher's Φ on one matrix of SL(2, ℤ) per δ).  The derivation is
  in :func:`al_matrices`.  :func:`al_constant_numeric` is the second route: both sides evaluated to 30 digits.
* :func:`unit_lattice` — a basis of the η-quotients of level N that are modular units, by integer linear algebra.
* :func:`cuspidal_group_from_units` — for squarefree N, the cuspidal divisor class group as (degree-zero cuspidal divisors) /
  (divisors of units).  This is a third route beside the two of ``mtft.cuspidal.cuspidal_group``, which use modular symbols
  and no η-function at all; their agreement is gated in ``tests/test_mu01_modular_units.py``.
* :func:`class_order`, :func:`least_unit` — the order of a charge pattern, and the smallest unit that carries it.

What is assumed from the literature, and how far it is checked here.  That every modular unit of X₀(N), N squarefree, is a
constant times an η-quotient is Takagi's theorem (J. Algebra 193, 1997); for prime N it goes back to Ogg.  Without it the
quotient computed here would only be an upper bound for the cuspidal group.  The check is the agreement with the
modular-symbol routes at every level gated.  Ligozat's conditions and order formula are as in Ligozat (1975).

Cusps are named as in the package since CC-15: the cusp of denominator c | N; c = N is ∞ (width 1) and c = 1 is the cusp 0
(width N).  Orders are in each cusp's own uniformiser.

Nothing here is a physical charge.  The dictionary (cusp = throat, divisor = charge, d log g = field) is the reading of
``claude/Wheeler_Charge_Note_20261127.md`` in the project; the mathematics does not depend on it.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from fractions import Fraction as Fr

import numpy as np

from . import integral_lattice as IL
from .lines.rademacher import Phi, cusp_order

__all__ = [
    "F11",
    "F11_13",
    "U143",
    "V143",
    "ALConstant",
    "EtaQuotient",
    "al_constant_numeric",
    "al_matrices",
    "charge_table",
    "class_order",
    "cuspidal_group_from_units",
    "divisors",
    "hall_divisors",
    "is_squarefree",
    "least_unit",
    "numeric_order",
    "prime_factors",
    "star",
    "unit_lattice",
    "wq_matrix",
]


# ── small arithmetic ────────────────────────────────────────────────────────────────────────────────────────────────

def divisors(N: int) -> list:
    """The positive divisors of N, ascending."""
    if N < 1:
        raise ValueError("the level must be a positive integer")
    return [d for d in range(1, N + 1) if N % d == 0]


def prime_factors(N: int) -> dict:
    """{p: v_p(N)}."""
    out, p, n = {}, 2, N
    while p * p <= n:
        while n % p == 0:
            out[p] = out.get(p, 0) + 1
            n //= p
        p += 1
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


def is_squarefree(N: int) -> bool:
    return all(e == 1 for e in prime_factors(N).values())


def hall_divisors(N: int) -> list:
    """The divisors Q of N with gcd(Q, N/Q) = 1: the Q for which W_Q exists."""
    return [Q for Q in divisors(N) if math.gcd(Q, N // Q) == 1]


def star(Q: int, d: int) -> int:
    """Q∗δ = δQ / gcd(δ, Q)²: how W_Q moves the divisors of N."""
    g = math.gcd(d, Q)
    return d * Q // (g * g)


def _is_square(x: Fr) -> bool:
    return x > 0 and math.isqrt(x.numerator) ** 2 == x.numerator and math.isqrt(x.denominator) ** 2 == x.denominator


# ── the Atkin–Lehner matrices ───────────────────────────────────────────────────────────────────────────────────────

def wq_matrix(N: int, Q: int) -> tuple:
    """One matrix W_Q = [[Qa, b], [Nc, Qd]] of determinant Q, with c = d = 1 (so the lower-left entry is positive)."""
    if Q not in hall_divisors(N):
        raise ValueError(f"W_Q needs gcd(Q, N/Q) = 1; got Q = {Q}, N = {N}")
    Np = N // Q
    a = pow(Q, -1, Np) if Np > 1 else 0          # Q·a ≡ 1 (mod N/Q)
    b = (Q * a - 1) // Np
    W = ((Q * a, b), (N, Q))
    assert W[0][0] * W[1][1] - W[0][1] * W[1][0] == Q
    return W


def al_matrices(N: int, Q: int) -> dict:
    """For each δ | N, the matrix γ_δ of SL(2, ℤ) with δ·W_Qτ = γ_δ((Q∗δ)τ).

    Derivation.  Write δ = δ_Q δ′ with δ_Q = gcd(δ, Q), and N′ = N/Q.  The matrix diag(δ, 1)·W_Q = [[δQa, δb], [Nc, Qd]]
    has first column divisible by exactly Qδ′, because Qad − N′bc = 1 makes a prime to N′c and c prime to Q.  So it factors
    as γ_δ · [[Qδ′, B], [0, δ_Q]] with γ_δ in SL(2, ℤ); reading the second column mod δ_Q gives B ≡ 0, and a power of T moved
    into γ_δ makes B = 0.  Then

        γ_δ = [[δ_Q a, δ′ b], [(N′/δ′) c, (Q/δ_Q) d]],        δ·W_Qτ = γ_δ((Q∗δ)τ),        c_δ(Q∗δ)τ + d_δ = (Ncτ + Qd)/δ_Q.

    With η(γz) = ε(γ)(cz + d)^{1/2} η(z), ε(γ) = exp(πi(Φ(γ)/12 − ¼)) for c > 0, the constant of ``atkin_lehner`` follows.
    """
    (Qa, b), (Nc, Qd) = wq_matrix(N, Q)
    a, c, d, Np = Qa // Q, Nc // N, Qd // Q, N // Q
    out = {}
    for dl in divisors(N):
        dQ = math.gcd(dl, Q)
        dp = dl // dQ
        assert Np % dp == 0                                                 # Q is a Hall divisor
        g = ((dQ * a, dp * b), ((Np // dp) * c, (Q // dQ) * d))
        assert g[0][0] * g[1][1] - g[0][1] * g[1][0] == 1, "γ_δ is not in SL(2, ℤ)"
        out[dl] = g
    return out


@dataclass(frozen=True)
class ALConstant:
    """The constant c of g|_k W_Q = c · (image): c = √modulus_squared · exp(πi·phase), phase taken in [0, 2)."""
    modulus_squared: Fr
    phase: Fr

    def as_fraction(self):
        """c as a rational number when it is one (phase 0 or 1 and a square modulus²), else None."""
        if self.phase in (0, 1) and _is_square(self.modulus_squared):
            root = Fr(math.isqrt(self.modulus_squared.numerator), math.isqrt(self.modulus_squared.denominator))
            return root if self.phase == 0 else -root
        return None

    def as_complex(self, dps: int = 30):
        import mpmath as mp
        with mp.workdps(dps):
            m2 = mp.mpf(self.modulus_squared.numerator) / self.modulus_squared.denominator
            ph = mp.mpf(self.phase.numerator) / self.phase.denominator
            return mp.sqrt(m2) * mp.expjpi(ph)


# ── the η-quotient ──────────────────────────────────────────────────────────────────────────────────────────────────

class EtaQuotient:
    """∏_{δ | N} η(δτ)^{r_δ} at level N.  ``r`` maps divisors of N to integers; zeros are dropped."""

    __slots__ = ("N", "r")

    def __init__(self, N: int, r: dict):
        if not isinstance(N, int) or N < 1:
            raise ValueError("the level must be a positive integer")
        clean = {}
        for dl, e in r.items():
            if not isinstance(dl, int) or dl < 1 or N % dl:
                raise ValueError(f"{dl!r} does not divide the level {N}")
            if not isinstance(e, (int, np.integer)):
                raise TypeError(f"the exponent on η({dl}τ) must be an integer, got {e!r}")
            if int(e):
                clean[dl] = int(e)
        self.N = N
        self.r = dict(sorted(clean.items()))

    # -- algebra
    def _other(self, other):
        if not isinstance(other, EtaQuotient) or other.N != self.N:
            raise ValueError("η-quotients combine only at one level")
        return other

    def __mul__(self, other):
        o = self._other(other)
        return EtaQuotient(self.N, {d: self.r.get(d, 0) + o.r.get(d, 0) for d in set(self.r) | set(o.r)})

    def __truediv__(self, other):
        o = self._other(other)
        return EtaQuotient(self.N, {d: self.r.get(d, 0) - o.r.get(d, 0) for d in set(self.r) | set(o.r)})

    def __pow__(self, m: int):
        if not isinstance(m, int):
            raise TypeError("only whole powers stay η-quotients")
        return EtaQuotient(self.N, {d: e * m for d, e in self.r.items()})

    def __eq__(self, other):
        return isinstance(other, EtaQuotient) and other.N == self.N and other.r == self.r

    def __hash__(self):
        return hash((self.N, tuple(self.r.items())))

    def __repr__(self):
        return f"EtaQuotient({self.N}, {self.r})"

    # -- weight and modularity
    @property
    def weight(self) -> Fr:
        return Fr(sum(self.r.values()), 2)

    def ligozat(self) -> dict:
        """Ligozat's conditions, each as a boolean, and the two sums.

        ``sum_delta``: Σ δ r_δ ≡ 0 (mod 24).  ``sum_codelta``: Σ (N/δ) r_δ ≡ 0 (mod 24).  ``integral_weight``: Σ r_δ even.
        ``trivial_character``: (−1)^k ∏ δ^{r_δ} is the square of a rational number (k the weight).  When all four hold the
        quotient is a weakly holomorphic modular form of weight k on Γ₀(N) with trivial character; with k = 0, a modular unit.
        """
        s1 = sum(d * e for d, e in self.r.items())
        s2 = sum((self.N // d) * e for d, e in self.r.items())
        k = self.weight
        integral = k.denominator == 1
        s = Fr(1)
        for d, e in self.r.items():
            s *= Fr(d) ** e
        trivial = integral and _is_square(s * (-1) ** int(k))
        return {"sum_delta": s1 % 24 == 0, "sum_codelta": s2 % 24 == 0, "integral_weight": integral, "trivial_character": trivial,
                    "sums": (s1, s2)}

    def is_modular(self) -> bool:
        L = self.ligozat()
        return L["sum_delta"] and L["sum_codelta"] and L["integral_weight"] and L["trivial_character"]

    def is_unit(self) -> bool:
        """A function on X₀(N) with zeros and poles only at the cusps."""
        return self.weight == 0 and self.is_modular()

    # -- the cusps
    def order(self, c: int) -> Fr:
        """The order at the cusp of denominator c | N, in that cusp's uniformiser (Ligozat's formula)."""
        return cusp_order(self.r, c, self.N)

    def orders(self) -> dict:
        return {c: self.order(c) for c in divisors(self.N)}

    def divisor(self) -> dict:
        """{cusp: charge} for a modular unit at squarefree level: whole numbers summing to zero."""
        if not self.is_unit():
            raise ValueError("not a modular unit: " + repr(self.ligozat()))
        if not is_squarefree(self.N):
            raise NotImplementedError("cusps are named by their denominator only at squarefree level")
        out = {}
        for c, o in self.orders().items():
            assert o.denominator == 1, "a unit has a fractional order at a cusp"      # would contradict Ligozat
            out[c] = int(o)
        assert sum(out.values()) == 0, "the charges of a unit do not sum to zero"
        return out

    def differential_divisor(self) -> dict:
        """For weight 2: the zeros of the differential g(τ)dτ at the cusps, ord − 1 each.

        At squarefree level the differential of a holomorphic form has 2·genus − 2 zeros in all, so if these numbers are
        non-negative and sum to that, the form has no zero inside.
        """
        if self.weight != 2 or not self.is_modular():
            raise ValueError("needs a modular η-quotient of weight 2")
        if not is_squarefree(self.N):
            raise NotImplementedError("squarefree level only")
        out = {}
        for c, o in self.orders().items():
            assert o.denominator == 1, "fractional order at a cusp"
            out[c] = int(o) - 1
        return out

    # -- Atkin–Lehner
    def atkin_lehner(self, Q: int) -> tuple:
        """(image, constant) with g|_k W_Q = constant · image.  Needs an integral weight k.

        The slash is g|_k W = det(W)^{k/2} (cτ + d)^{−k} g(Wτ).  For a modular g the result does not depend on the choice of
        W_Q.  See :func:`al_matrices` for the derivation; ``constant`` is an :class:`ALConstant`.
        """
        k = self.weight
        if k.denominator != 1:
            raise ValueError("the constant is defined here for integral weight only")
        k = int(k)
        mats = al_matrices(self.N, Q)
        image = EtaQuotient(self.N, {star(Q, d): e for d, e in self.r.items()})
        m2 = Fr(Q) ** k
        E = Fr(-k, 2)
        for d, e in self.r.items():
            m2 /= Fr(math.gcd(d, Q)) ** e
            E += e * Phi(mats[d]) / 12
        return image, ALConstant(modulus_squared=m2, phase=E % 2)

    # -- expansions and values
    def q_expansion(self, nterms: int) -> tuple:
        """(e₀, [a₀, a₁, …]) with g = q^{e₀} Σ aₙ qⁿ; e₀ = Σ δ r_δ / 24 and the aₙ are integers, a₀ = 1."""
        a = [0] * nterms
        a[0] = 1
        for d, e in self.r.items():
            for m in range(1, (nterms - 1) // d + 1):
                step = d * m
                for _ in range(abs(e)):
                    if e > 0:                                   # multiply by (1 − q^step)
                        for i in range(nterms - 1, step - 1, -1):
                            a[i] -= a[i - step]
                    else:                                       # divide by (1 − q^step)
                        for i in range(step, nterms):
                            a[i] += a[i - step]
        return Fr(sum(d * e for d, e in self.r.items()), 24), a

    def log_abs(self, tau, dps: int = 30):
        """log|g(τ)|, at any point of the upper half-plane, however low.

        Uses only that Im(z)^{1/4}|η(z)| is invariant under SL(2, ℤ): each δτ is moved into the standard fundamental domain,
        where the product converges at once.  No multiplier, no Dedekind sum and no order formula enters, which is what
        makes :func:`numeric_order` an independent route.
        """
        import mpmath as mp
        with mp.workdps(dps + 10):
            tau = mp.mpmathify(tau)
            if tau.imag <= 0:
                raise ValueError("τ must lie in the upper half-plane")
            tot = mp.mpf(0)
            for d, e in self.r.items():
                z0 = d * tau
                z, steps = z0, 0
                while True:
                    z = mp.mpc(z.real - mp.nint(z.real), z.imag)
                    if abs(z) >= 1:
                        break
                    z, steps = -1 / z, steps + 1
                    assert steps < 100000, "the reduction to the fundamental domain did not finish"
                log_h = mp.log(z.imag) / 4 - mp.pi * z.imag / 12 + mp.log(abs(mp.qp(mp.expjpi(2 * z))))
                tot += e * (log_h - mp.log(z0.imag) / 4)
            return +tot

    def value(self, tau, dps: int = 30):
        """g(τ) by the product, at ``dps`` digits.  Slow where Im τ is small."""
        import mpmath as mp
        with mp.workdps(dps + 10):
            tau = mp.mpmathify(tau)
            if tau.imag <= 0:
                raise ValueError("τ must lie in the upper half-plane")
            out = mp.mpf(1)
            for d, e in self.r.items():
                z = d * tau
                out *= (mp.expjpi(z / 12) * mp.qp(mp.expjpi(2 * z))) ** e
            return +out


# ── second routes ───────────────────────────────────────────────────────────────────────────────────────────────────

def al_constant_numeric(g: EtaQuotient, Q: int, dps: int = 30, points: int = 3) -> tuple:
    """(constant, spread): the constant of ``g.atkin_lehner(Q)`` from values, with its relative spread over the points.

    The points sit near −Qd/(Nc) at the height where τ and W_Qτ have equal imaginary parts, so both products converge.
    """
    import mpmath as mp
    k = g.weight
    if k.denominator != 1:
        raise ValueError("integral weight only")
    k = int(k)
    (A, B), (C, D) = wq_matrix(g.N, Q)
    image = EtaQuotient(g.N, {star(Q, d): e for d, e in g.r.items()})
    with mp.workdps(dps + 10):
        y0 = mp.sqrt(Q) / C
        vals = []
        for i in range(points):
            tau = mp.mpc(-mp.mpf(D) / C + mp.mpf("0.0013") * (i - (points - 1) / 2), y0 * (1 + mp.mpf("0.07") * i))
            wt = (A * tau + B) / (C * tau + D)
            vals.append(mp.mpf(Q) ** (mp.mpf(k) / 2) * (C * tau + D) ** (-k) * g.value(wt, dps) / image.value(tau, dps))
        spread = max(abs(v / vals[0] - 1) for v in vals)
        return +vals[0], +spread


def numeric_order(g: EtaQuotient, c: int, y: float = 1.0, dps: int = 30) -> float:
    """The order of a unit at the cusp c, measured from values and not from Ligozat's formula (squarefree level).

    W_Q with Q = N/c carries ∞ to that cusp and the uniformiser q to the cusp's own, so the order is the slope of
    log|g(W_Qτ)| in −2π·Im τ.  Two heights (y and 2y) are used and the difference quotient returned; its error is of the
    size of the next term of the expansion, about e^{−2πy}/(2πy).  The values come from :meth:`EtaQuotient.log_abs`.
    """
    import mpmath as mp
    if not is_squarefree(g.N):
        raise NotImplementedError("squarefree level only")
    if g.weight != 0:
        raise ValueError("weight 0 only")
    Q = g.N // c
    (A, B), (C, D) = ((1, 0), (0, 1)) if Q == 1 else wq_matrix(g.N, Q)
    with mp.workdps(dps):
        y1, y2 = mp.mpf(y), mp.mpf(y) * 2
        x = mp.mpf("0.137")
        vals = []
        for yy in (y1, y2):
            t = mp.mpc(x, yy)
            vals.append(g.log_abs((A * t + B) / (C * t + D), dps))
        return float((vals[0] - vals[1]) / (2 * mp.pi * (y2 - y1)))


# ── the lattice of units and the cuspidal group ─────────────────────────────────────────────────────────────────────

def unit_lattice(N: int) -> list:
    """A basis of the η-quotients of level N that are modular units, as :class:`EtaQuotient` objects.

    The exponent vectors r are the integer solutions of Σ r_δ = 0, Σ δ r_δ ≡ 0 and Σ (N/δ) r_δ ≡ 0 (mod 24), and
    Σ v_p(δ) r_δ ≡ 0 (mod 2) for every prime p | N.  They form a lattice of rank (number of divisors) − 1.
    """
    D = divisors(N)
    n = len(D)
    primes = sorted(prime_factors(N))
    ncols = n + 2 + len(primes)
    rows = [[1] * n + [0] * (2 + len(primes))]
    rows.append(list(D) + [-24, 0] + [0] * len(primes))
    rows.append([N // d for d in D] + [0, -24] + [0] * len(primes))
    for j, p in enumerate(primes):
        vp = []
        for d in D:
            e, x = 0, d
            while x % p == 0:
                e, x = e + 1, x // p
            vp.append(e)
        slack = [0] * len(primes)
        slack[j] = -2
        rows.append(vp + [0, 0] + slack)
    assert all(len(r) == ncols for r in rows)
    K = np.array(IL.int_kernel(rows), dtype=object)                         # columns span the integer kernel
    basis = []
    for j in range(K.shape[1]):
        g = EtaQuotient(N, {D[i]: int(K[i, j]) for i in range(n)})
        assert g.is_unit(), "a kernel vector is not a unit"
        basis.append(g)
    assert len(basis) == n - 1, f"the unit lattice of level {N} has rank {len(basis)}, expected {n - 1}"
    return basis


def _divisor_rows(N: int, basis: list) -> tuple:
    """Cusps other than ∞, and the charges of each basis unit at them (the charge at ∞ is minus their sum)."""
    cusps = [c for c in divisors(N) if c != N]
    return cusps, [[g.divisor()[c] for c in cusps] for g in basis]


def cuspidal_group_from_units(N: int) -> dict:
    """The cuspidal divisor class group of X₀(N), N squarefree, from the lattice of η-quotient units.

    Returns ``structure`` (invariant factors above 1, ascending), ``order``, ``per_cusp_orders`` (the order of (P_c) − (∞)
    for each cusp c ≠ ∞) and ``basis`` (the units).  Third route to ``mtft.cuspidal.cuspidal_group``; see the module's
    docstring for what is assumed.
    """
    if not is_squarefree(N):
        raise NotImplementedError("the cusps of X₀(N) are all rational, one per divisor, only for squarefree N")
    if N == 1:
        return {"N": 1, "structure": [], "order": 1, "per_cusp_orders": {}, "basis": []}
    basis = unit_lattice(N)
    cusps, rows = _divisor_rows(N, basis)
    inv = sorted(abs(int(s)) for s in IL.smith_invariants(np.array(rows, dtype=object)))
    assert len(inv) == len(cusps), "the divisors of the units do not have full rank"
    order = 1
    for s in inv:
        order *= s
    per = {c: class_order(N, {c: 1, N: -1}, _basis=basis) for c in cusps}
    return {"N": N, "structure": [s for s in inv if s > 1], "order": order, "per_cusp_orders": per, "basis": basis}


def _solve(N: int, pattern: dict, basis: list) -> tuple:
    """Rational coordinates of a degree-zero cuspidal divisor in the basis of unit divisors."""
    import sympy as sp
    D = divisors(N)
    for c in pattern:
        if c not in D:
            raise ValueError(f"{c!r} is not a cusp of X₀({N}) (cusps are named by the divisors of the level)")
    if sum(pattern.values()) != 0:
        raise ValueError("the charges must sum to zero")
    cusps, rows = _divisor_rows(N, basis)
    M = sp.Matrix(rows).T                                                   # columns: the basis divisors
    x = sp.Matrix([sp.Integer(pattern.get(c, 0)) for c in cusps])
    t = M.LUsolve(x)
    return [Fr(int(v.p), int(v.q)) for v in t]


def class_order(N: int, pattern: dict, _basis: list | None = None) -> int:
    """The order in the cuspidal group of the class of Σ pattern[c]·(P_c): the least m with m·pattern the divisor of a unit."""
    if not is_squarefree(N):
        raise NotImplementedError("squarefree level only")
    basis = unit_lattice(N) if _basis is None else _basis
    t = _solve(N, pattern, basis)
    m = 1
    for v in t:
        m = m * v.denominator // math.gcd(m, v.denominator)
    return m


def least_unit(N: int, pattern: dict) -> tuple:
    """(m, g): the order m of the pattern's class and the unit g with divisor m·pattern (unique up to a constant)."""
    if not is_squarefree(N):
        raise NotImplementedError("squarefree level only")
    basis = unit_lattice(N)
    t = _solve(N, pattern, basis)
    m = 1
    for v in t:
        m = m * v.denominator // math.gcd(m, v.denominator)
    g = EtaQuotient(N, {})
    for v, b in zip(t, basis):
        g = g * b ** int(v * m)
    want = {c: m * pattern.get(c, 0) for c in divisors(N)}
    assert g.divisor() == want, "the unit found does not carry the pattern"
    return m, g


def charge_table(N: int) -> dict:
    """For squarefree N: the group, and for every way of splitting the cusps into two equal halves the order of
    (one half) − (the other) with its least unit.  At N = pq these are the three two-against-two patterns."""
    G = cuspidal_group_from_units(N)
    D = divisors(N)
    out = {"N": N, "structure": G["structure"], "order": G["order"], "per_cusp_orders": G["per_cusp_orders"], "patterns": []}
    n = len(D)
    if n < 4:
        return out
    from itertools import combinations
    seen = set()
    for plus in combinations(D, n // 2):
        if N in plus:                                   # fix the sign: ∞ on the minus side
            continue
        key = frozenset(plus)
        if key in seen:
            continue
        seen.add(key)
        pattern = {c: (1 if c in plus else -1) for c in D}
        m, g = least_unit(N, pattern)
        out["patterns"].append({"plus": sorted(plus), "minus": sorted(set(D) - set(plus)), "order": m, "unit": g})
    return out


# ── the units and forms of level 143 that the records use ───────────────────────────────────────────────────────────

V143 = EtaQuotient(143, {1: 1, 11: 1, 13: -1, 143: -1})
"""v = η(τ)η(11τ)/(η(13τ)η(143τ)): charges +6 at 0 and 1/11, −6 at ∞ and 1/13 (FF-34; the Wheeler note, §3)."""

U143 = EtaQuotient(143, {1: 1, 11: -1, 13: -1, 143: 1})
"""u₁₄₃ = η(τ)η(143τ)/(η(11τ)η(13τ)): charges +5 at ∞ and 0, −5 at 1/11 and 1/13 (FF-23; ``rademacher.UNITS['phi1']``)."""

F11 = EtaQuotient(143, {1: 2, 11: 2})
"""f₁₁(τ) = η(τ)²η(11τ)², the newform of level 11, as an oldform at 143."""

F11_13 = EtaQuotient(143, {13: 2, 143: 2})
"""f₁₁(13τ) = η(13τ)²η(143τ)²: the H_u height of FF-33.  F11 / F11_13 = V143²."""
