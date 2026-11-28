# mtft v1.2.0 — Twists, charges at the cusps and the Higgs on the curve (2026-11-28)

These are the notes that ship in v1.2.0: everything after v1.1.0, in the order the waves were built. The move to 1.2.0
raises no claim's class or status except where CC-74 says so: the RH-conditional statements become theorems with a tag
for the external proof, and nothing in them is MTFT's work. Corrections made after the release are recorded in
[UNRELEASED.md](UNRELEASED.md); they are not edited into this historical text.

## Wave 7 (2026-11-19): twists and knots

- `mtft.matter.twist_costs` (TC-01): the exact Hessian at the Pati–Salam pattern for any winding weight, the twist table of the spin
  structures of 143a1 (tree Yukawas, V = 0, M_A = 0 and the twelve's flatness go together on all nine pairs), the continuous twist's
  KK spectrum, and `hold_pull`, the pull of a one-loop energy on τ against the γ-flux's well. From records FF-12 and FF-13.
- `mtft.lines.genus` (KN-01): genus characters and the trace-4 law Ψ(A_p) = χ₋₃(p)Ψ(A), which is why the systole of X₀(143) winds
  round the divisor of (η(τ)/η(11τ))¹² and not round the other cusps' units. From record KN-1.
- Ledger entries `docs/tools/TC01_TWIST_COSTS.md` and `docs/tools/KN01_GENUS_SIGNS.md` (kept off the puzzle map, which waits for results); tests `test_twist_costs.py`, `test_lines_genus.py`.

## Wave 8 (2026-11-20): the twist space

- `mtft.lines.twists` (ZT-01): the twists ζ ∈ H¹(X₀(143), ℤ/2) in the records' 26-bit encoding; the involutions on twists; the mod-2
  cup form by route A (FF-17's C row for row, and the signed crossings mod 2 on 716² pairs); 143a1's pullbacks φ*(a, b); the transfer
  N(ζ) = φ*φ_!ζ and the flux charge q. From records FF-14, FF-15, FF-17 and FF-18.
- `mtft.lines.intersection` (IF-01): the integral intersection form on the 26 Hecke-block coordinates from signed crossings
  (block-diagonal; 143a1 block [[0, 1/4], [−1/4, 0]], so deg φ = 4); the homology lattice (index 2¹⁴3⁴, unimodular) and the flux-free
  lattice ker φ_* (rank 24, det 16, rank 22 mod 2: no handlebody carries the γ-flux). From record FF-19. Planned as
  `mtft.lines.forms`, a name already taken twice.
- `mtft.lines.walls` (WL-01): closed geodesics by class mod 2, the exact wall ball and the wall distance between twists, a second
  route by sums of at most three geodesics, the systole band, and the bottleneck closure of one-way costs. From records FF-14, FF-17
  and FF-20; it agrees with FF-20 class by class on all 120,827 classes within 16.
- Ledger entries `docs/tools/ZT01_TWISTS.md`, `docs/tools/IF01_INTERSECTION.md` and `docs/tools/WL01_WALLS.md` (off the puzzle map);
  tests `test_zt01_twists.py`, `test_if01_intersection.py`, `test_wl01_walls.py`.

## Wave 9 (2026-11-20): the twist landscape

- `mtft.lines.twist_energy` (TE-01): the relative heat trace D_ζ of a twist from the Selberg side (a lower bound from the
  geodesics up to length 14, and a central value with the tail); the per-class weights of the one-loop energy at the pattern
  (FF-15, the w = 0 winding included) and of the twelve's pins (FF-14); the energy and pins of one twist by direct sums, and of
  all 2²⁶ twists by the Walsh–Hadamard transform; the depth bands by the number of systoles twisted (FF-20); the twelve's
  curvature eigenvalues and the hold of τ from a D curve. The classes are checked against `mtft.maass.trace`'s frozen weights
  per trace. Not the glueball fit's `mtft.maass.glueballs.twist_energy` (GB-02).
- Ledger entry `docs/tools/TE01_TWIST_ENERGY.md` (off the puzzle map); tests `test_te01_twist_energy.py`.

## Wave 10 (2026-11-28): charges at the cusps

- `mtft.modular_units` (MU-01): η-quotients on Γ₀(N) with Ligozat's conditions and cusp orders; the Atkin–Lehner image with its exact
  constant from Dedekind sums; the lattice of modular units; for squarefree N the cuspidal group as cuspidal divisors modulo unit
  divisors, a third route beside `mtft.cuspidal`'s two (they agree at 15, 33, 35, 105 and 143); the order of a charge pattern and its
  least unit. At 143: v = η(τ)η(11τ)/(η(13τ)η(143τ)) carries ±6 and goes to −v, −13/v and 13/v under W₁₁, W₁₃ and W₁₄₃; the three
  two-against-two patterns have orders 5, 6 and 35. From the Wheeler note and records FF-23, FF-33 and FF-34.
- Ledger entry `docs/tools/MU01_MODULAR_UNITS.md` (off the puzzle map); tests `test_mu01_modular_units.py`.

## Wave 11 (2026-11-28): perspective or compaction, and CC-73

- **CC-73**, a correction to `mtft.busy_beaver`'s hierarchy. "BB_Hecke … (computability: open)": the Hecke sign rule fixes write
  symbols only, so every machine relabels into a Hecke-compatible one and BB_Hecke on the unbounded tape is as uncomputable as BB
  (proved for n ≤ 20 inside the 200-trace table, conjectured beyond). `bb_genus(3) = 9` is a windowed value: its champion never halts
  on an unbounded tape. The old lines stay; the correction is appended to the module's docstring. No computed value changes.
- New in the module: `hecke_relabel`, `relabel_states_needed`, `write_type_census`, `classic_champion`, and a general non-halting
  decider for translated cycles, `translated_cycle` with `verify_translated_cycle`. From the note of 23 November.
- Ledger entry `docs/tools/BB01_RELABELING.md` (off the puzzle map); tests `test_cc73_busy_beaver_relabel.py`.

## Wave 12 (2026-11-28): the visibility law

- `mtft.visibility` (VS-01): the depth log(1/X*) = (log|c_ρ₁| − log|c_ρ′|)/δ ≈ π(γ − γ₁)/(2δ) at which a zero at ½ + δ + iγ would
  first show in Th 1's 𝒟, by direct evaluation and by a rigorous bracket valid at any height; and the first index at which such a
  quadruplet would turn a Li coefficient negative, by scan and by closed form. At the verified height 3 × 10¹²: log₁₀(1/y) above
  4.18 × 10¹², and n ≈ 1.19 × 10²⁷. Statements about what the diagnostics can see, not about the hypothesis. From the RH path
  assessment of 20 November.
- Ledger entry `docs/tools/VS01_VISIBILITY.md` (off the puzzle map); tests `test_vs01_visibility.py`.

## Wave 13 (2026-11-28): heights and the pair map

- `mtft.matter.heights` (HT-01): the five stacks and eight lines; the pair map of a line with a height difference, on two routes,
  with its rank (e − k)(e − k − 1)/2; the four sum rules among the eight pair masses, which are the four Yukawa triangles; the lift
  form of a vacuum's pairs and its four directions (72, 42, 24, 12 in the jet vacuum; T′ alone lifts all 108 pairs); the parity rule
  at a Fricke point. From record FF-28.
- Ledger entry `docs/tools/HT01_HEIGHTS.md` (off the puzzle map); tests `test_ht01_heights.py`.

## Wave 14 (2026-11-28): the Higgs on the curve

- `mtft.surface.zero_mode` (ZM-01): the Higgs zero mode on X₀(143) with a height on its line, by the cusp-extended variational solve
  of FF-32 and FF-33; `ZeroModeSolver.solve(c, A)` returns the lever η and the home value C. A height moves the Higgs onto the zeros
  of the line's height difference. NUMERICAL, one route: its checks are the port against the lab's library, the zero-height limit,
  the W₁₄₃ gate, the area against 48π, and convergence against tables frozen from meshes of 143,448 and 283,719 nodes
  (`surface/_data/zero_mode_reference.json`). The caveat that heights vanishing at a cusp need the fine meshes is gated as a caveat.
- Ledger entry `docs/tools/ZM01_ZERO_MODE.md` (off the puzzle map); tests `test_zm01_zero_mode.py` (two of them slow).

## Wave 15 (2026-11-28): the eight symmetries of the twists

- `mtft.lines.symmetries` (TS-01): G = ⟨W₁₁, W₁₃, R⟩ ≅ (ℤ/2)³ on twists and on class bits (the transpose); the 16 stabilisers and
  the number of twists with each, by Möbius inversion and by tables over all 2²⁶ twists, with `mtft.thetachar`'s census as a third
  route; the twists that keep CP at the home; the lowest orbits of a landscape; the systoles' permutations, the systole pattern of a
  class and the least wall per pattern; the pull of each geodesic on τ; the 20 fixed points of W₁₄₃ with their forms and genus
  signs, and for a W₁₄₃-fixed twist its signs there, the Lefschetz split and the Arf parity; FF-26's charge table of the flip's two
  lifts. `twist_energy` gains `gradient_kernels`; its landscape's timing note now says 10 to 15 s. From records FF-21, FF-22, FF-25
  and FF-26. FF-25's table of first vacua leaves out two orbits below its ninth row; the tool lists them.
- Ledger entry `docs/tools/TS01_TWIST_SYMMETRIES.md` (off the puzzle map); tests `test_ts01_symmetries.py` (three of them slow).

## Wave 16 (2026-11-28): the seats

- `mtft.seats` (SE-01): the four Atkin–Lehner seats of X₀(143). Each seat's Eisenstein series comes by two routes, from the level-1
  series through ∏(B_p + ε_p)/(p^s + ε_p) and from the package's cusp series on the seat vector. The module also gives its
  scattering function, its zero-energy member by Kronecker's limit formula, its delay at the edge, its resonances, and FF-24's
  coupling of the continuum at a point, with the Epstein identity at the Fricke point. It finds the fixed points of W_Q with an
  exact orbit key, and Ogg's count is the second route. It gives the 13 weight-2 eigenforms' values and Taylor jets at a point, and
  frozen Maass forms at a point with mean square 1. It gives the Gram matrix from the frozen periods, with three closed-form gates
  from the Weierstrass models of 143a1 and 11a1, and the Bergman kernel, its seat shares, its direction and correlations. From
  records FF-24 and FF-28.
- Ledger entry `docs/tools/SE01_SEATS.md` (off the puzzle map); tests `test_se01_seats.py` (one of them slow).

## Wave 17 (2026-11-28): flavour floors

- `mtft.matter.flavour_floors` (FO-01) covers the induced texture [[0, a], [b, 1]] by its exact singular value decomposition, and
  FF-29's small-angle forms beside it. It gives the Level-0 floors √q/(1 − q) and FF-29's Level-2 closed form, and V_cb and V_ub's c
  from the left angles. It holds the Higgs lever's Bergman bound, with the cusp–home overlap from `mtft.seats`, and the top, tan β
  and the b–τ ratio as singular values [hypothesis FF30-H1]. It gives the eight lines' e-folds from stack heights and FF-31's split
  budget, and FF-33's lever surplus and its thresholds. The top's frontier is frozen as tables with provenance
  (`matter/_data/flavour_frontier.json`): FF-30's exact floors, one- and two-profile tables and heights; FF-31's R2 table; FF-34's
  frontier; FF-35's fit and its R1 table. With the frozen tails the bound reproduces FF-30's two-profile y_t,max at all four points.
  From records FF-29 to FF-31 and FF-33 to FF-35.
- Ledger entry `docs/tools/FO01_FLAVOUR_FLOORS.md` (off the puzzle map); tests `test_fo01_flavour_floors.py`.

## Wave 18 (2026-11-28): the forecast ledger

- `mtft.forecasts` (FC-01): all 148 registered forecasts of the records FF-21 to FF-35, frozen with each record's path, times, own
  tally and notes (`_data/ff_forecasts.json`). Each record's score is checked against its own words, and every tally and printed
  Brier score is reproduced. For the whole ledger it gives the Brier score against two baselines, a calibration table, Murphy's
  decomposition and the running score. On the whole: Brier 0.166 against 0.173 for the base rate and 0.25 for a coin, and
  underconfident by 0.07.
- Ledger entry `docs/tools/FC01_FORECASTS.md` (off the puzzle map); tests `test_fc01_forecasts.py`.

## The RH wave (2026-11-28): CC-74 and CC-75

- **CC-74**, the RH upgrades of the project's register. On 21 November 2026 the Lean and Mathlib communities certified Alpöge's
  Lean proof of RH (made with Claude), so the register's items A1 to A10 are applied as appended notes with an RH tag, except A6
  and A8, which live in the manuscripts (`rh_status.manuscripts()`). The modules are `riemann` (Th 1a: 𝒟 is bounded), `peel`, `critical_ensemble` (Li, Speiser, Th 1), `marked_gas`, `weil`,
  `arithmetic_machine` (M(x) = O(x^{1/2+ε})) and `maass.scattering` (the ζ resonances decay at exactly ¼), with the legend's Th 1
  entry and `visibility`. Items that rest on GRH for Dirichlet L-functions carry a second tag: `lchannels`, and W2 in `weil`. Those
  are theorems of the same Lean development that the certification did not cover. GL(2) stays conditional (`gl2_peel`). The old
  text stays everywhere. New module `mtft.rh_status` holds the external facts, both tags, the register (A1–A10, C1–C4), the items
  for the manuscripts, and `check_package`. None of it is MTFT's work.
- **CC-75**, two wordings the register flagged: `marked_gas`'s Speiser sentence ("vanishes … ⟺ RH" should read "is zero-free
  there ⟺ RH"), and `maass.trace`'s caveat on PARI's L(1, χ_D) (the certificate is `l1_dirichlet`). No value changes.
- Ledger entry `docs/tools/RS01_RH_STATUS.md` (off the puzzle map); tests `test_cc74_rh_status.py`.

## The release candidate (2026-11-28)

- Version 1.2.0 in `pyproject.toml`, `mtft.__init__`, `CITATION.cff` and `tests/_release_pin.py`; the README's research line and
  its "New in v1.2.0" list.
- `studies/v120_build_2026nov/`: the registered gate runs of waves 15 and 16 with their numbers, and wave 18's raw transcription.
- `tests/test_tr01_time_reversal.py`: the PARI check now skips when PARI's `elldata` database is not installed, instead of failing.
- The test matrix on a clean snapshot of the branch:
  - Python 3.13: 1,648 passed and 5 skipped. The one failure was that PARI check, fixed above.
  - Python 3.9: 1,647 passed and 7 skipped.
  - The 48 slow tests: 47 passed and 1 skipped.
  - The built wheel installed into Python 3.12: everything passes, the five source-tree tests included once the source is present
    to read.
  - Python 3.10, 3.11 and 3.14: the tests of TE-01, MU-01, VS-01, HT-01, TS-01, SE-01, FO-01, FC-01, CC-74 and the release pin
    pass, 80 each. CC-73's and ZM-01's tests were not run on these versions.
  - sdist and wheel: `twine check` passed.
