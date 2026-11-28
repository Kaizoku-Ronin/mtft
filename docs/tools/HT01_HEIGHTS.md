# HT-01 — heights on the five stacks, the eight lines and the pair map (2026-11-28)

Module `mtft.matter.heights`; tests `tests/test_ht01_heights.py`. Ported from the project record FF-28 (25 November 2026: the heights),
statements S1 to S3, filed under `claude/experiments/` in the MTFT Python project. Off the puzzle map.

A height is a Φ-type background in the Cartan: on each of the five stacks (c, A1, L, B, A2; ranks 3, 1, 2, 1, 1) a cusp form times
dw. The Standard Model's group survives exactly when it is constant on each stack.

**The pair map** [EXACT, two routes]. On a line of exceptional charge e at a blown-up point, the e(e − 1)/2 vector-like pairs get
their mass matrix from multiplication by the line's height difference Δh, whose Taylor coefficients along the curve are the entries.
If Δh vanishes to order k at the point the rank is (e − k)(e − k − 1)/2. All pairs are lifted exactly when Δh does not vanish there,
and the e jets of top degree stay massless: TF-1's and CK-01's net families, as a kernel. `pair_matrix` builds the matrix from the
degree rule and `pair_matrix_residue` by polynomial expansion; they agree for e ≤ 5 and the rank formula holds for e ≤ 7 on random
integer heights.

**The Cartan part** [EXACT]. The eight lines' masses are differences of five heights, so four relations hold among them, and the four
independent ones are the Yukawa triangles: M(Q) + M(H_d) = M(d^c), M(Q) + M(H_u) = M(u^c), M(l) + M(H_d) = M(e^c),
M(l) + M(H_u) = M(ν^c). With N pairs on each line the lift per unit height, Q(h) = Σ N|Δh|² against Σ rank|h|², has the four
directions T′ (L against R), T_3R (B against A2), T (the quark–lepton group against L and R) and B − L (c against A1) as its
eigen-directions.

| vacuum, point | pairs on Q, l, d^c, u^c, e^c, ν^c, H_d, H_u | eigenvalues T′, T_3R, T, B − L | pairs lifted by each alone |
|---|---|---|---|
| MATTER-04's jet vacuum, the cusp | 18, 6, 9, 9, 3, 3, 30, 30 | 72, 42, 24, 12 | 108, 84, 48, 48 |
| TP-01, the cusp | 6, 2, 3, 3, 1, 1, 12, 12 | 28, 16, 8, 4 | 40, 32, 16, 16 |
| TP-01, the top's home | 0, 0, 0, 0, 0, 0, 2, 2 | 4, 2, 0, 0 | 4, 4, 0, 0 |

**Parity at a Fricke point** [EXACT]. At a fixed point of W₁₄₃ a Fricke-odd form has only even Taylor orders (a value) and a
Fricke-even form only odd ones (it vanishes). So a line of charge 2 at the Fricke home is lifted only by Fricke-odd heights. The check
here uses `mtft.modular_units`: at i/√143, f₁₁(τ) − 13 f₁₁(13τ) vanishes to 10⁻³¹ and f₁₁(τ) + 13 f₁₁(13τ) does not.

**Found in the port.** FF-28's script tested four sum rules of which two were the same relation, so it held three; and its plan had
the Higgs lines' sign reversed in one, which its own results corrected. The module carries the four triangles, and a test checks that
they are four.

Not here: what turns the heights on and how high (cluster C of the look-back register); FF-28's S4, the Gram matrix by seat and the
Bergman direction, which waits for the seats' tool; FF-28's two hypotheses H1 and H2, untested.
