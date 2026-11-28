# RS-01: CC-74 and CC-75 — what the external proof of the Riemann hypothesis changes in the package (2026-11-28)

Module `mtft.rh_status` (RS-01); tests `tests/test_cc74_rh_status.py`. From the project note `claude/rh_path/RH_Upgrade_Register_20261120.md`
(written 20 November, status of 23 November, A10 added 25 November), applied at Roger's call of 28 November 2026 ("include the RH
upgrades").

**None of this is MTFT's work.** RH was proved by others. The package's RH-conditional statements become theorems because of that
proof, and each one keeps its dependence visible through a tag. The external facts, checked on the web on 28 November 2026 before the
change:

- On 20 November 2026 Levent Alpöge (Anthropic) released a Lean proof of the Riemann hypothesis, made with Claude.
- On 21 November a joint statement of the Lean and Mathlib communities, endorsed by the Lean FRO and the Mathlib Initiative,
  certified that both the statement (Mathlib's `RiemannHypothesis`) and the proof are correct.
- The same Lean development proves GRH for Dirichlet L-functions. The joint statement does not address those theorems.
- There is no human-readable proof yet. A GRH Polymath launched on 25 November, and the Clay prize has not been awarded.

Two tags:

- **RH:** `[Thm, Ext: RH, Alpöge 2026 with Claude; Lean; statement and proof certified 21 Nov 2026 by the Lean and Mathlib communities]`
- **GRH:** `[Thm, Ext: GRH for Dirichlet L-functions, Lean theorems of the same development; not covered by the 21 Nov 2026 certification]`

## CC-74: the upgrades (append-only)

Each module below keeps its old text and gains an appended note with the new status and its tag.

| # | where | before | after | tag |
|---|---|---|---|---|
| A1 | `mtft.riemann`; legend entry `corrected_rh_diagnostic` | Th 1: RH ⟺ limsup \|𝒟\| < ∞ | Th 1a: 𝒟 is bounded as y → 0⁺ | RH |
| A2 | `mtft.peel` | skeleton residual·X^{3/2} bounded ⟺ RH | bounded | RH |
| A3 | `mtft.lchannels` | per even channel: bounded ⟺ GRH(χ) | bounded for every channel; recorded zeros on the line | GRH |
| A4 | `mtft.critical_ensemble` | Li, Speiser, Th 1 as criteria | all three hold | RH |
| A5 | `mtft.marked_gas` | Speiser as Fisher zeros | Z₂(β) has no zeros in −1 < Re β < −½ | RH |
| A6 | the Fact Ledger 8.6 (not in the package) | Robin ⟺ RH | σ(n) < e^γ n log log n for n > 5040 | RH |
| A7 | `mtft.weil` | positivity at one window; W2's critical-line share | positivity on every window; W2 superseded | RH; GRH for W2 |
| A8 | the Th 1 draft's Cor 1 (not in the package) | RH ⟺ Λ ≤ 0 | Λ = 0; Λ_χ = 0 | RH; GRH for Λ_χ |
| A9 | `mtft.arithmetic_machine` | Möbius inversion "open for ℕ (Riemann Hypothesis)" | M(x) = O(x^{1/2+ε}) | RH |
| A10 | `mtft.maass.scattering` (and `mtft.seats`) | resonances at s = ρ/2 decay at ¼ ⟺ RH | rate exactly ¼ in every seat | RH |

`mtft.visibility` gains a note too: there is no zero off the line, and its functions measure how far each diagnostic reaches.

**Still conditional** (`rh_status.conditional()`):

- **C1** `mtft.gl2_peel`, a note appended: GRH for L(143a1, s) is GL(2) and not covered.
- **C2** The level-143 newform L-functions.
- **C3** `mtft.maass.trace`: see CC-75.
- **C4** Simplicity of the zeros, linear independence of their ordinates, and pair correlation beyond Montgomery's range. These
  are open, and none of them follows from RH.

## CC-75: two wordings

- `mtft.marked_gas`: "Z₂(β) … vanishes in −1 < Re β < −1/2 ⟺ RH" should read "is zero-free there ⟺ RH". As written it says the
  opposite.
- `mtft.maass.trace`: "PARI supplied (conditionally on GRH in general)" understates the caveat. PARI's class-group defaults use a
  heuristic Bach constant and are not guaranteed even under GRH, and the external GRH is about Dirichlet L-functions, not PARI's
  defaults. The certificate is `l1_dirichlet`.

No computed value changes in either correction.

## For Roger's decision (the manuscripts, not the package)

A6 and A8 live in the Fact Ledger and the Th 1 draft. The register's candidates 1 and 4 concern the AG paper, Ledger 9.6 and
Paper 34. All four are listed in `rh_status.manuscripts()` and are not edited here.
