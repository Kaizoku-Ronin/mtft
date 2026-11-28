# FO-01 — flavour floors: the texture's exact forms, the Higgs lever, the split budget, the lever surplus, and the top's frontier (2026-11-28)

Module `mtft.matter.flavour_floors`; frozen tables `src/mtft/matter/_data/flavour_frontier.json`; tests
`tests/test_fo01_flavour_floors.py`. Ported from the project records FF-29 (the tails with the heights on), FF-30 (the top and the
Higgs lever), FF-31 (the split budget), FF-33 (the lever surplus), FF-34 and FF-35 (pair masses at the cusp), 25–27 November 2026,
filed under `claude/experiments/` in the MTFT Python project.

The setting is TP-01's two-point design. The second family is induced, so in each sector the second and third families' Yukawa block
is Y₃₃ [[0, a], [b, 1]]. Its off-diagonal entries are the third family's tails at the families' cusp, times the Higgs lever η and a
dressing z ≤ 1. Heights on the five stacks shorten the tails by e^{−A}. A Higgs that leans toward the cusp lengthens them by η, and
pays at the top's home.

What it holds:
- **Inputs.** `inputs` gives the measured ratios from the package (`matter.leptons`, `matter.third_observable`): q_u = 0.003620,
  q_d = 0.019231, R_lep = 3.0920. `T0` gives the unshortened tail at the four points, frozen from FF-29 and FF-31.
- **The texture.** `texture` is the exact singular value decomposition: s₁s₂ = ab and s₁² + s₂² = 1 + a² + b². `small_angle` gives
  FF-29's forms. `level0_floor` is √q/(1 − q). `level2_small_angle` is FF-29's Level-2 closed form, kept because FF-29's conclusions
  were drawn from it.
- **CKM.** `vcb`, `vcb_span` and `ub_ratio` give V_cb from the two left angles, and V_ub's c = sin θ_L^d/V_cb.
- **The lever and the top.** `bergman_bound` is FF-29 S6: |H(p_F)|²_can ≤ 13/(η² + (1 − η|c|)²/(1 − |c|²)), with |c|² from
  `mtft.seats` (`overlap_c2`, 0.47116). `lever_for` is its inverse. `top_yukawa` is y_loc s₁ B(η) [hypothesis FF30-H1].
  `tan_beta` is s₁_d C_d/(s₁_u C_u ρ), and `bt_ratio` is s₁_d/s₁_e.
- **Heights.** `line_efolds` gives the eight lines' e-folds from five stack heights (`matter.heights`). `split_budget` is FF-31 S2:
  ln(η_d/η_u) ≤ |h_B − h_A2| ≤ A_d + A_u, and with a unit base ln η ≤ A_H ≤ the two matter lines' sum. The inequalities hold for
  any heights. The one-dimensional levers it also returns are FF31-H1, which FF-32 found does not survive on the whole curve.
- **The lever surplus.** `thresholds`, `lever_surplus` and `two_dimensional_sigma` are FF-33 S1: σ = 2 ln η − A_H must reach
  τ = ln(q/T0²) in each sector, for any heights.
- **The top's frontier.** `frontier(name)` returns the frozen tables with their columns, provenance and hypotheses: FF-30's exact
  floors, its one- and two-profile tables and heights; FF-31's R2 table and the largest A_min; FF-34's frontier at curved r = 230;
  FF-35's fit and its R1 table.

Status: EXACT forms on stated inputs. The tables are frozen from the records and not recomputed, because the records' optimisation
scripts are not in the project. Every statement about the top rests on FF30-H1; FF-33 to FF-35 also rest on FF33-H1 and FF35-H1.
Gates:
- **Level 0** (FF-30). The floors are 0.060384, 0.1414 and 0.2593, and texture(t, t) has ratio q to 10⁻¹⁷. They equal FF-30's exact
  floors table.
- **FF-29's Level 2.** 0.43658 at z = 0.312, the small-angle form that FF-30's exact 0.4910 replaced.
- **The texture.** On random textures s₁s₂ = ab to 10⁻¹⁶ and s₁² ≥ 1 + b² (FF-33 S1). The small-angle forms are within 1 % only
  where both entries are below 0.1.
- **The top** (FF-30). With |c|² from the seats module and the frozen T0, the two-profile y_t,max is 1.96, 2.21, 1.62 and 1.90 at
  curved 230, flat 230, curved 280 and flat 280, as FF-30 found. The one-profile Level-2 values are 0.19 and 0.22. The bound peaks at
  13 for η = |c|. tan β at FF-30's Level-2 optimum is 1.92 (FF-30: 1.91), with C_d = 0.080.
- **Heights** (FF-30, FF-31). FF-30's Level-2 heights, read as the dots c = L = A2 = 0, B = 3.61, A1 = 1.805, give its e-fold row.
  They satisfy the four sum rules and leave the split 26.2 inside the budget e^{3.61} = 37. The budget's inequalities hold on 500
  random complex heights.
- **The lever surplus** (FF-33). τ_u = 0.48, 0.16, 0.87, 0.555 and τ_d = 3.28, 2.96, 3.67, 3.35. FF-33 printed 0.55 for the fourth
  τ_u; the frozen T0 has three digits. FF-32's winner has σ_u = −1.76, below every τ_u.
- **The frozen tables.** FF-35's "best over floors ≥ m" and FF-31's R2 ratios fall as m and A_min rise.

Not here: the optimisations behind Levels 1 to 3 and the fits of FF-31 to FF-35. They search over heights, dressing, phases and the
Higgs zero mode of `mtft.surface.zero_mode`, and they are recorded, not reproduced.
