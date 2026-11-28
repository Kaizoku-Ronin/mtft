# TS-01 — the eight symmetries of the twists: stabilisers, the systoles' stages, and the signs at the Fricke points (2026-11-28)

Module `mtft.lines.symmetries`; tests `tests/test_ts01_symmetries.py` (three of them slow). Ported from the project records FF-21
(the stages and the pull), FF-22 (why the systoles pair), FF-25 (the census and the price of breaking the mirror) and FF-26 (the
Fricke flip on fermions), 24–25 November 2026, filed under `claude/experiments/` in the MTFT Python project.

W₁₁, W₁₃ and the mirror R (τ ↦ −τ̄) are commuting involutions of X₀(143). They generate G ≅ (ℤ/2)³, which acts linearly on the
2²⁶ twists ζ ∈ H¹(X₀(143), ℤ/2) (`mtft.lines.twists`) and on the 26 class bits of a closed curve. An element is a code 0…7: bit 0
for W₁₁, bit 1 for W₁₃, bit 2 for R, so composition is XOR (3 is W₁₄₃, 5 RW₁₁, 6 RW₁₃, 7 RW₁₄₃). The action on class bits is the
transpose of the action on twists, because ζ(gγ) = (ζ∘g)(γ). The energy and the pins (`mtft.lines.twist_energy`) depend only on
the lengths of the twisted geodesics, so they are constant on orbits.

What it holds:
- `act`, `act_on_class`, `compose`, `twist_matrix`: the group and its two actions.
- `subgroups`, `stabiliser`, `fixed_dimension`, `census`: the 16 subgroups, and the number of twists whose stabiliser is exactly H,
  by Möbius inversion of the fixed dimensions. `stabiliser_codes` and `census_from_codes`: the same from tables over all 2²⁶ twists
  (about 6 s, 64 MB). `check_thetachar`: the census against `mtft.thetachar`'s frozen census of spin structures.
- `cp_keepers`: the twists fixed by R or RW₁₄₃, the two mirror-type elements that fix the Fricke point p_F = i/√143.
- `vacua` and `lowest_with_stabiliser`: the lowest orbits of a landscape with their stabilisers, and the lowest twist of a given
  symmetry.
- `check_class_action`, `class_census`, `check_pairing_theorem`: the transpose action against the ℤ²⁹ class matrices of
  `involutions` on the shortest geodesic of every class, the classes each element fixes, and FF-22's theorem on fixed classes.
- `systole_permutation`, `systole_pattern`, `least_geodesics_by_pattern`, `least_walls_by_pattern`: how each element permutes the
  four systoles, which systoles a wall along a class flips, and the cheapest single geodesic and the least wall for each pattern.
- `pull_weights`, `class_pull`, `pull`, `pull_bound`: each geodesic's share of ∇V at 143a1's τ (FF-21); `twist_energy` gained
  `gradient_kernels` for it.
- `fricke_points`, `fricke_partners`, `check_fricke_partners`, `u_signs`: the 20 fixed points of W₁₄₃ with their quadratic forms,
  genus signs, W₁₁-partners and the class bits of γ_j.
- `fibre_signs`, `lefschetz`, `fixed_basis`, `fibre_census`: for a W₁₄₃-fixed twist, its sign c_j = ζ(γ_j) at each fixed point,
  the split of the twelve curve copies, n₊ − n₋ on the half-forms of S0 ⊗ ζ and its parity; and the same over all 2²² such twists.
- `LIFT_CHARGES`: FF-26's table of the flip's two lifts on the twisted fields at p_F (EXACT on the setting H0 of FF-26; FF-26's own
  correction to its S5 does not touch the table).

The fixed points. W₁₄₃ fixes τ = (b + i/√143)/d whenever d | 1 + 143b²; it is the fixed point of γF with
γ = [[(1 + 143b²)/d, b], [143b, d]] and F = [[0, −1], [143, 0]]. Every fixed point in the upper half-plane has this form. Its
primitive form, of discriminant −572 or −143, is the SL(2, ℤ) class of the point's Γ₀(143)-orbit, so the 20 points are the 10 + 10
reduced forms of those discriminants. For a W₁₄₃-fixed twist the sign ζ(γ_j) does not depend on the representative.

Status: EXACT; the pull is EXACT within VE-01's product approximation. Gates:
- **The census** [two routes, and a third]. Fixed dimensions 14, 14, 22 for W₁₁, W₁₃, W₁₄₃ and 14 for every mirror-type element;
  62,841,856 twists with trivial stabiliser, 4,182,272 with {1, W₁₄₃}, 12,032 for each other order 2, 3,968 for the three order-4
  subgroups containing W₁₄₃, 128 for the four others and 128 for G (FF-25). The tables over all 2²⁶ twists give the same counts,
  and so does the theta census: an invariant spin structure exists, so spin structures and twists are isomorphic G-sets, with
  128, 6,208, 1,063,616 and 7,855,232 orbits of sizes 1, 2, 4 and 8.
- **CP at the home.** 28,672 twists (4.27 × 10⁻⁴) are fixed by R or RW₁₄₃.
- **The classes to 16** (75,927, slow). The transpose action agrees with the class matrices on every one. W₁₁, W₁₃, W₁₄₃, R, RW₁₁,
  RW₁₃, RW₁₄₃ fix 107, 169, 4,873, 205, 113, 123 and 203 (FF-22). A class fixed by an element that moves the systoles flips 0 or 2
  of them; a class fixed by W₁₄₃ flips 0, 1 or 2.
- **The systoles.** W₁₁ and W₁₃ act as (0 1)(2 3), R and RW₁₄₃ as (0 3)(1 2), RW₁₁ and RW₁₃ as (0 2)(1 3); W₁₄₃ fixes each. The
  cheapest single geodesic flipping a pair has trace 51 for {1, 2} and {0, 3}, 119 for {0, 2} and {1, 3} (fixed by RW₁₃ alone), and
  273 for {0, 1} and {2, 3} (fixed by W₁₁, W₁₃, W₁₄₃) (FF-22). The least walls by the number of systoles flipped are 2.6339,
  5.2678, 7.8629, 13.1307, 15.7258, with 50,897, 54,936, 14,384, 608 and 1 classes within 16 (FF-21). For {0, 1} and {2, 3} the
  least wall is two one-stage walls, 4L = 10.5357, cheaper than the trace-273 geodesic at 11.2189.
- **The pull** (r = 230). One systole class pulls 2.90143 × 10⁻⁵ along Im τ (the real part is 10⁻¹⁷ of it); all other geodesics and
  the tail together pull at most 0.00112 of that. `pull` equals `twist_energy.hold`'s analytic gradient to 10⁻¹³.
- **The fixed points** (FF-26). 20 points, 10 of each discriminant, with FF-26's forms; √13 u = ±1 to 10⁻²⁵ with
  u = η(13τ)η(143τ)/(η(τ)η(11τ)), and its sign is the genus character χ₁₃; W₁₁ pairs the points and exchanges the genera, by the
  forms and by moving the points numerically.
- **The W₁₄₃-fixed twists** (FF-26). T = Σ c_j is a multiple of 4 except at O and runs from −16 to 20; the 19 nontrivial signs have
  rank 18; 16 twists have every sign +; n₊ − n₋ runs from −5 to 4. 2,101,248 of the 4,194,304 give an even S0 ⊗ ζ, 3,072 of the
  4,096 Atkin–Lehner-fixed and 96 of the 128 invariant: the theta census's numbers. FF-25's cheapest CP-breaking twist 29019058 and
  its partner have T = 0, a 6/6 split and no forced zero mode; φ1·φB (33196637) has every sign equal to the genus sign and five.
- **The first vacua** (r = 230, slow). The first eight orbits are FF-25's table's first eight rows. Two more lie before FF-25's ninth
  row, which its table does not show: 2.2432 × 10⁻³ (2 twists, {1, W₁₄₃, RW₁₁, RW₁₃}) and 2.2458 × 10⁻³ (4 twists, {1, RW₁₄₃}); the
  first orbit of 8 is at 2.3187 × 10⁻³. The lowest twist with stabiliser {1, W₁₄₃, RW₁₁, RW₁₃} is 29019058.

Not here: whether the mirror acts as CP (FF-24's hypothesis), and which lift of the flip a vacuum keeps (FF-26 leaves it open).
