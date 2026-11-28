# SE-01 — the seats: Eisenstein series by seat, fixed points of an involution, forms at a point, the Bergman direction (2026-11-28)

Module `mtft.seats`; tests `tests/test_se01_seats.py` (one of them slow). Ported from the project records FF-24 (the graviton's
tower on the curve, seat by seat) and FF-28 S4 (the Bergman direction), 25 November 2026, filed under `claude/experiments/` in the
MTFT Python project.

A seat is a sign class ε = (ε₁₁, ε₁₃) of the Atkin–Lehner involutions of X₀(143), in FF-24's order (+,+), (−,+), (+,−), (−,−);
the Fricke sign is ε₁₁ε₁₃. Every L² function and every holomorphic differential on the curve splits into the four seats.

What it holds:
- **The continuum by seat.** `eisenstein` builds ℰ_ε(z, s) = ∏_p (B_p + ε_p)/(p^s + ε_p) · E(z, s) from the level-1 series at 143z,
  11z, 13z and z; `eisenstein_from_cusps` is the package's four cusp series (`mtft.maass.scattering`) on the seat vector
  (1, ε₁₃, ε₁₁, ε₁₁ε₁₃). `scattering` is φ_ε = φ · ν₁₁ · ν₁₃ with ν_p = (p^{1−s} + ε_p)/(p^s + ε_p), and `check_scattering` tests it
  against the package's Φ(s). `zero_energy` is the value at s = 1 by Kronecker's limit formula and η-products (for (+,+), the
  constant term beside the pole 1/(14π(s − 1))). `delay`, `delay_difference`, `comb_resonances` and `zeta_resonance` give the
  continuum's delay at its edge and its resonances. `continuum_density` and `continuum_weight` give FF-24's coupling of the
  continuum at a point, 7|ℰ_ε(z, ½ + ir)|² per unit r, and `epstein_check` its identity at the Fricke point.
- **Fixed points.** `fixed_points(Q)` lists the fixed points of W_Q on X₀(143), τ = (Qx + i√Q)/(143z) with (143/Q)z | 1 + Qx², one
  per point, each with an exact key: the SL(2, ℤ)-reduced form of the point and the coset Γ₀(143)M of the matrix carrying the
  reduced root to it. `fixed_point_count` is Ogg's count from class numbers, the second route. `involution_image` and
  `mirror_image` move a fixed point.
- **Forms at a point.** `values`, `cusp_values` and `jets` give the 13 weight-2 eigenforms (an integral basis of each seat) at a point
  of the upper half-plane, at a cusp, and as Taylor coefficients of f dτ = g(s) ds in s = (τ − τ₀)/(τ − τ̄₀).
  `canonical_vector` and `same_point` test whether two points are one point of X₀(143) through the canonical embedding.
  `maass_norm` and `maass_jets` give a frozen Maass form, normalised to mean square 1, with its value and first jets.
- **The Bergman direction.** `gram` is the Gram matrix ∫ f_i f̄_j dx dy of the 13 forms, from the frozen periods by Riemann's
  bilinear relation or by quadrature. `kernel`, `shares`, `direction` and `correlation` give the Bergman kernel at a point, its
  four seat shares, the direction B_p = Σ (G⁻¹v)̄_i f_i, and the cosine between two points' directions. `closed_form_norms` is the
  three closed-form gates.

Status: EXACT formulas. The scattering functions and the Eisenstein values are CERTIFIED at the working precision. The Gram matrix
is CERTIFIED to the frozen periods; the quadrature route is DIAGNOSTIC, about 0.5 % high. Form values are NUMERICAL, in double
precision. The decay rate ¼ of the ζ resonances is [Thm, Ext: RH, Alpöge 2026 with Claude; Lean, certified 21 Nov 2026]; FF-24
wrote it with "if RH holds". Gates:
- **Scattering.** φ_ε equals Φ(s) on the seat vectors to 2 × 10⁻³¹ (30 digits), and the two routes to ℰ_ε agree to 2 × 10⁻³¹.
- **Zero energy** (FF-24). At τ = 0.013 + 0.071i, ℰ₋₊ = −0.022601, ℰ₊₋ = −0.022382, ℰ₋₋ = 0.141944 = −log|u₁₄₃|/(10π). The
  series at s = 1 ± h and the η-products agree to 10⁻¹⁷, and the (+,+) residue is 1/(14π).
- **Delays** (FF-24). 3.79, 6.97, 6.88, 10.06 at the edge; the fourth seat delays 4√11 log 11/10 + 4√13 log 13/12 = 6.263853
  longer than the first.
- **Fixed points.** W₁₄₃ fixes 20 points, with the same keys as `lines.symmetries.fricke_points`. W₁₃ fixes 4, which are two
  mirror pairs; W₁₁ fixes none. Ogg's count agrees each time.
- **Parity of jets** (FF-28 S3). At all 20 Fricke points the Fricke-even forms have no even Taylor order and the Fricke-odd forms
  no odd one, orders 0 to 4, to 5 × 10⁻¹⁰.
- **The Gram matrix** (FF-28 S4). The seats are orthogonal to 4 × 10⁻¹⁶, and the seats have dimensions 1, 5, 6, 1. The three
  closed forms agree with the periods to 10⁻¹⁵: ‖f₁₄₃ₐ₁‖² = 0.402338, ‖f₁₁ − 13f₁₁(13τ)‖² = 0.938003 and
  ‖f₁₁ + 13f₁₁(13τ)‖² = 1.688405. The covolumes 3.970917 and 1.851544 come from the Weierstrass models [0, −1, 1, −1, −2] and
  [0, −1, 1, −10, −20].
- **Shares** (FF-28). At a cusp K(∞, ∞) = 12.49160, with shares 0.1990, 0.3604, 0.3553 and 0.0853 (Fricke-even 0.2843). The same
  holds at all four cusps. At the Fricke home p_F the shares are 0, 0.4915, 0.5085 and 0. Over the 20 Fricke points the (−,+)
  share takes six values: 0.4915 and 0.4937 on orbits of two, and 0.1804, 0.4967, 0.4976 and 0.49996 on orbits of four. At the
  four W₁₃-fixed points the shares are 0, 0, 0.8976 and 0.1024. At every Fricke point |share(+,−) − share(−,+)| is the Bergman
  correlation with its W₁₁ image, to 10⁻¹⁵ (0.017052 at p_F). The cusp's direction overlaps the home's by cos² = 0.471, and the
  other cusps' by 0.186, 0.012 and 0.014.
- **Maass forms** (FF-24). At p_F, with mean square 1, the first jets of the lowest form of each class are 1.440 and 1.048 (value),
  0.988 and 0.460 (∂_Y), 1.976 and 0.165 (∂_X), 0.603 and 1.222 (∂_X∂_Y). The forbidden jets are below 2 × 10⁻⁷. c² of the eleven
  mirror-even forms has mean 3.245. u.e.mm.1 at the ten W₁₁-pairs of Fricke points gives FF-24's A1 list.
- **The continuum at the home** (FF-24, slow). The Fricke-odd seats' series vanish at p_F. 7∫₀^0.5 |ℰ|² dr = 0.030 for (+,+) and
  1.127 for (−,−), and 2.34 and 4.16 up to R = 1. FF-24's Epstein identity at s = 2 holds to 3 × 10⁻³¹, against lattice sums
  summed in m in closed form.

One difference from the record: FF-24 printed c² = 0.323 for u.e.mm.6, while the tool gives 0.32247. The norm is stable to 10⁻¹¹
in the quadrature order, and the raw series gives the same value.

Not here: the readings. FF-24 reads the spectrum as the curve's share of the graviton tower (its S2). FF-28 reads the Bergman
direction as the height the vector-like pairs pull on (its S4, under its hypotheses). FF-27's R-charge census of a background acts
on backgrounds, not on the curve, and is not in this tool.
