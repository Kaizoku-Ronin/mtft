# MU-01 — charges at the cusps: η-quotients, their Atkin–Lehner constants and the cuspidal group by a third route (2026-11-28)

Module `mtft.modular_units`; tests `tests/test_mu01_modular_units.py`. From the project note `claude/Wheeler_Charge_Note_20261127.md`
(§§2, 3 and 5) and the records FF-23, FF-33 and FF-34, filed under `claude/experiments/` in the MTFT Python project. Off the puzzle map.

An η-quotient ∏ η(δτ)^{r_δ} has no zero and no pole in the upper half-plane. When it is a function on X₀(N), its divisor is a set of
whole-number charges at the cusps that sum to zero, and d log of it is a field with no source on the open curve and a flux 2π·ord
through the loop round each cusp. That is Misner and Wheeler's charge without charge in two dimensions, and on the curve the charges are
quantized: a pattern is carried by a single-valued potential only after it is multiplied by its order in the cuspidal group.

What the module computes, at any level unless said:

- `EtaQuotient`: weight, Ligozat's conditions, the order at every cusp, integer q-expansions, values, products and powers.
- `atkin_lehner(Q)`: the image under W_Q with its constant, g|W_Q = √(Q^k/∏gcd(δ, Q)^{r_δ}) · exp(πiE) · ∏ η((Q∗δ)τ)^{r_δ}, where E is a
  rational number from Dedekind sums (one matrix of SL(2, ℤ) per δ; the derivation is in `al_matrices`).
- `unit_lattice(N)`, and for squarefree N `cuspidal_group_from_units(N)`, `class_order`, `least_unit` and `charge_table`.

At level 143:

| | |
|---|---|
| group | ℤ/10 × ℤ/420, order 4200 |
| (0) − (∞), (1/11) − (∞), (1/13) − (∞) | orders 420, 60, 70 |
| (0) + (1/11) − (∞) − (1/13) | order 6; least unit v = η(τ)η(11τ)/(η(13τ)η(143τ)) |
| (∞) + (0) − (1/11) − (1/13) | order 5; least unit u₁₄₃ = η(τ)η(143τ)/(η(11τ)η(13τ)) (FF-23) |
| (0) + (1/13) − (∞) − (1/11) | order 35; least unit (η(τ)η(13τ)/(η(11τ)η(143τ)))⁶ |
| v under W₁₁, W₁₃, W₁₄₃ | −v, −13/v, 13/v: W₁₁ keeps every charge, the other two reverse them |
| v at the Fricke home i/√143 | √13, because v(Wτ)v(τ) = 13 and the home is fixed |
| f₁₁(13τ) = η(13τ)²η(143τ)² | its differential has twelve zeros at ∞ and twelve at 1/13, which is all 24: none inside (FF-33's height) |
| f₁₁(τ)/f₁₁(13τ) | v², so FF-34's family of H_u heights is f₁₁(13τ)(1 + εv²) |

Status: EXACT, by more than one route each.

- The group: the lattice of unit divisors here, against the two modular-symbol routes of `mtft.cuspidal.cuspidal_group`, which use no
  η-function. They agree at 15, 33, 35, 105 (ℤ/2² × ℤ/4 × ℤ/8 × ℤ/48 × ℤ/192) and 143, and at prime levels the order of (0) − (∞) is the
  numerator of (p − 1)/12 (Ogg).
- The constants: Dedekind sums against a 30-digit evaluation of both sides, on v, on 40 random units over four levels and on the
  weight-2 forms f₁₁(τ) and f₁₁(13τ); the worst difference is below 10⁻²⁵.
- The orders: Ligozat's formula, the q-order of the Atkin–Lehner image, and a measurement from the modulus of η alone
  (`numeric_order`, which uses no order formula and no multiplier).

Assumed from the literature: that every modular unit of X₀(N), N squarefree, is a constant times an η-quotient (Takagi 1997; Ogg for
prime N). Without it the quotient computed here would only bound the cuspidal group from above. The agreement with the modular-symbol
routes is the check at the levels gated; no other level is claimed.

Not claimed: a physical charge. The dictionary cusp = throat, divisor = charge, d log g = field is a reading, proposed as row X.5 of the
gravity map and not entered there. The orders 5, 6 and 35 of the three two-against-two patterns are recorded and not read (AG-D5).
