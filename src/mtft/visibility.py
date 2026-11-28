"""mtft.visibility — how far the package's RH diagnostics can see (v1.2.0, wave 12; ledger entry VS-01).

Two of the package's diagnostics are criteria for the Riemann hypothesis: the boundedness of 𝒟(y) as y → 0 (Th 1,
``mtft.riemann``) and the positivity of Li's coefficients λ_n (``mtft.critical_ensemble``).  Each is evaluated on a finite
range, and a finite range can only see a zero off the critical line if that zero is close enough to the bottom of the strip.
This module computes how close.  It makes no statement about whether the hypothesis is true: every function here answers
"where would a zero at ½ + δ + iγ show up?", for a zero put there by hand.

**The depth for Th 1** [EXACT evaluations].  In the zero sum Σ_ρ c_ρ X^{−(1+ρ)}, c_ρ = −Γ(ρ + 1)ζ(ρ − 1), X = 2πy, a zero
ρ′ = ½ + δ + iγ grows faster than the first zero ρ₁ by X^{−δ}, but starts smaller by |c_ρ′|/|c_ρ₁|, which Γ makes of order
e^{−πγ/2}.  It first outweighs the first zero's term at

    log(1/X*) = (log|c_ρ₁| − log|c_ρ′|) / δ      ≈  π(γ − γ₁) / (2δ).

:func:`visibility_depth` evaluates the left side: directly where ζ(ρ′ − 1) can be computed, and at any height from a
rigorous bracket, |c| = |Γ(ρ + 1)|·|χ(ρ − 1)|·|ζ(2 − ρ)| with ζ(2s)/ζ(s) ≤ |ζ(s + it)| ≤ ζ(s) for s > 1.

**The index for Li's criterion** [the quadruplet's term EXACT; the bulk an ESTIMATE].  A quadruplet of zeros at (γ, δ)
adds 2(1 − Re(1 − 1/ρ)ⁿ) + 2(1 − Re(1 − 1/(1 − ρ))ⁿ) to λ_n, and the second term grows like |1 − 1/(1 − ρ)|ⁿ.  Against the
bulk of the coefficients on the line, about (n/2)(log n − 1 + γ_E − log 2π), it turns λ_n negative first at an index n* of
order (γ²/δ)·log(bulk).  :func:`li_first_negative_scan` finds n* by scanning; :func:`li_first_negative` iterates a closed
form and works at any height.

Recorded values (project note ``claude/rh_path/RH_Path_Assessment_20261120.md``, pre-registered, six forecasts of six):
a zero at height 30 with δ = 0.1 needs y below 10⁻¹⁰⁰ to show in 𝒟; one at the verified height 3 × 10¹² (Platt and
Trudgian 2021) with δ = 0.49 needs log₁₀(1/y) above 4.18 × 10¹², and turns λ_n negative only from n ≈ 1.19 × 10²⁷.

RH status, CC-74 (appended 2026-11-28): RH is now a theorem [Thm, Ext: RH, Alpöge 2026 with Claude; Lean; statement
and proof certified 21 Nov 2026 by the Lean and Mathlib communities], so there is no zero off the line. The functions
here still measure how far each diagnostic reaches: what a finite computation can see, and no longer a search.
"""
from __future__ import annotations

import math

import numpy as np

__all__ = [
    "GAMMA_1", "VERIFIED_HEIGHT", "li_bulk", "li_first_negative", "li_first_negative_scan", "li_quadruplet_term",
    "log_abs_coefficient", "log_abs_coefficient_bracket", "visibility_depth", "visibility_depth_leading",
]

GAMMA_1 = "14.134725141734693790457251983562470270784257115699"
"""The ordinate of the first zero of ζ, to 50 figures."""

VERIFIED_HEIGHT = 3.0e12
"""The height to which the zeros of ζ are verified to lie on the line (Platt and Trudgian, 2021)."""


def _mp():
    import mpmath as mp
    return mp


def _rho(gamma, delta):
    mp = _mp()
    delta = mp.mpf(delta)
    if not (0 < delta < mp.mpf("0.5")):
        raise ValueError("δ must lie strictly between 0 and ½ (a zero in the right half of the critical strip)")
    if mp.mpf(gamma) <= 0:
        raise ValueError("γ must be positive")
    return mp.mpc(mp.mpf("0.5") + delta, mp.mpf(gamma))


def log_abs_coefficient(rho, dps: int = 40):
    """log|c_ρ| with c_ρ = −Γ(ρ + 1)ζ(ρ − 1), evaluated directly.  Practical up to heights of a few thousand."""
    mp = _mp()
    with mp.workdps(dps):
        rho = mp.mpmathify(rho)
        return mp.re(mp.loggamma(rho + 1)) + mp.log(abs(mp.zeta(rho - 1)))


def log_abs_coefficient_bracket(rho, dps: int = 40) -> tuple:
    """(lower, upper) bounds for log|c_ρ|, valid at any height, for ½ < Re ρ < 1.

    ζ(ρ − 1) = χ(ρ − 1)ζ(2 − ρ) with χ(s) = 2^s π^{s−1} sin(πs/2) Γ(1 − s), exact; and for s = 2 − Re ρ > 1 the Euler
    product gives ζ(2s)/ζ(s) ≤ |ζ(s + it)| ≤ ζ(s).
    """
    mp = _mp()
    with mp.workdps(dps):
        rho = mp.mpmathify(rho)
        if not (mp.mpf("0.5") < mp.re(rho) < 1):
            raise ValueError("the bracket needs ½ < Re ρ < 1")
        s1 = rho - 1
        log_chi = (mp.re(s1) * mp.log(2) + (mp.re(s1) - 1) * mp.log(mp.pi)
                   + mp.log(abs(mp.sin(mp.pi * s1 / 2))) + mp.re(mp.loggamma(1 - s1)))
        base = mp.re(mp.loggamma(rho + 1)) + log_chi
        s = 2 - mp.re(rho)
        return base + mp.log(mp.zeta(2 * s) / mp.zeta(s)), base + mp.log(mp.zeta(s))


def visibility_depth(gamma, delta, dps: int = 40, direct_below: float = 2000.0) -> dict:
    """The depth at which a zero at ½ + δ + iγ would first outweigh the first zero's term in Th 1's sum.

    Returns ``log_inv_X`` (log(1/X*), X = 2πy) and ``log10_inv_y``, each as a (low, high) pair from the bracket, and
    ``direct`` (the value from direct evaluation, with its ``log10_inv_y_direct``) when γ is below ``direct_below``.
    The direct value lies inside the bracket; the test file checks that it does.
    """
    mp = _mp()
    with mp.workdps(dps):
        rho = _rho(gamma, delta)
        d = mp.mpf(delta)
        first = log_abs_coefficient(mp.mpc(mp.mpf("0.5"), mp.mpf(GAMMA_1)), dps)
        lo, hi = log_abs_coefficient_bracket(rho, dps)
        x_lo, x_hi = (first - hi) / d, (first - lo) / d

        def to10(x):
            return (x + mp.log(2 * mp.pi)) / mp.log(10)

        out = {"gamma": float(gamma), "delta": float(delta), "log_inv_X": (float(x_lo), float(x_hi)),
               "log10_inv_y": (float(to10(x_lo)), float(to10(x_hi))), "direct": None, "log10_inv_y_direct": None}
        if mp.mpf(gamma) < direct_below:
            x = (first - log_abs_coefficient(rho, dps)) / d
            out["direct"] = float(x)
            out["log10_inv_y_direct"] = float(to10(x))
        return out


def visibility_depth_leading(gamma, delta) -> float:
    """The leading law for log(1/X*): π(γ − γ₁)/(2δ).  The correction is of order (log γ)/δ."""
    _rho(gamma, delta)
    return math.pi * (float(gamma) - float(GAMMA_1)) / (2 * float(delta))


def li_bulk(n):
    """The size of λ_n when every zero is on the line, to leading order: (n/2)(log n − 1 + γ_E − log 2π).  An ESTIMATE."""
    n = np.asarray(n, dtype=np.float64)
    return 0.5 * n * (np.log(n) - 1 + np.euler_gamma - math.log(2 * math.pi))


def _li_logs(gamma, delta, dps: int = 40):
    mp = _mp()
    with mp.workdps(dps):
        rho = _rho(gamma, delta)
        return complex(mp.log(1 - 1 / rho)), complex(mp.log(1 - 1 / (1 - rho)))


def li_quadruplet_term(n, gamma, delta):
    """What the four zeros ρ, 1 − ρ and their conjugates, ρ = ½ + δ + iγ, add to λ_n = Σ_ρ (1 − (1 − 1/ρ)ⁿ)."""
    n = np.asarray(n, dtype=np.float64)
    return sum(2 * (1 - np.exp(n * w.real) * np.cos(n * w.imag)) for w in _li_logs(gamma, delta))


def li_first_negative_scan(gamma, delta, chunk: int = 2_000_000, cap: float = 3e9):
    """The first n ≥ 100 with li_bulk(n) + li_quadruplet_term(n) < 0, by scanning; None if there is none below ``cap``."""
    lw = _li_logs(gamma, delta)
    n0 = 100
    while n0 < cap:
        n = np.arange(n0, min(n0 + chunk, math.ceil(cap)), dtype=np.float64)       # the cap holds inside a chunk too
        q = sum(2 * (1 - np.exp(n * w.real) * np.cos(n * w.imag)) for w in lw)
        neg = np.nonzero(li_bulk(n) + q < 0)[0]
        if neg.size:
            return int(n[neg[0]])
        n0 += chunk
    return None


def li_first_negative(gamma, delta, dps: int = 60) -> float:
    """n* from the closed form n = log((bulk(n) + 4)/2) / log|1 − 1/(1 − ρ)|, iterated to its fixed point.

    Works at any height.  It agrees with the scan to a fraction of a per cent where the scan can be run.
    """
    mp = _mp()
    with mp.workdps(dps):
        rho = _rho(gamma, delta)
        a = mp.log(abs(1 - 1 / (1 - rho)))
        n = 1 / a
        for _ in range(80):
            n = mp.log((mp.mpf("0.5") * n * (mp.log(n) - 1 + mp.euler - mp.log(2 * mp.pi)) + 4) / 2) / a
        return float(n)
