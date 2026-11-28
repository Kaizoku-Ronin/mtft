# ZM-01 — the Higgs zero mode on the curve with a height on its line (2026-11-28)

Module `mtft.surface.zero_mode`; tests `tests/test_zm01_zero_mode.py`; frozen tables `src/mtft/surface/_data/zero_mode_reference.json`,
cut by `studies/heights_2026nov/build_zero_mode_reference.py`. Ported from the lab library of the project records FF-32 and FF-33
(26 and 27 November 2026), filed under `claude/experiments/` in the MTFT Python project. Off the puzzle map.

**The model** [hypothesis FF32-H1: the compact uniformising metric; κ = ½]. TP-4's Higgs class on the curve is the constant. A height
difference Δh on the Higgs line, a weight-2 cusp form scaled to A path e-folds, gives it a mass m = κ|Δh|_g that depends on the place,
and the light mode minimises ∫|∂φ/∂z̄|² m⁻² + ∫|φ|² dA with φ = 1 at the zeros of Δh.

**What it shows.** A height does not tilt the Higgs profile. It moves the Higgs onto the 24 zeros of the line's height difference,
where φ = 1, and φ decays as e^{−d} away from them (FF-32; FF-31's one-dimensional reading, FF31-H1, did not survive this). Two numbers
are read off φ: the lever η = |φ(∞)|/|φ(P2)| and the home value C = |φ(P2)|√(area/E) at the Fricke home P2 = i/√143.

```python
import mtft.surface.zero_mode as ZM
S = ZM.ZeroModeSolver(h=0.2, nx=8)             # 39,484 nodes, about 70 s
ref = ZM.reference()
r = S.solve(ref["profiles"]["rand34"]["c"], 2.0)
r["eta"], r["C"]                                # 5.96 and 0.241; the finest mesh has 6.09 and 0.237
```

**Class: NUMERICAL, one route.** The lab's second route, the χ-formulation, is not ported: it failed the W₁₄₃ test near the cusps
(FF-32) and its repaired form is unreliable above A ≈ 3 for heights that vanish at a cusp (FF-33). The checks that stand in for it:

| check | result |
|---|---|
| the port against the lab's library, same mesh | η to 16 figures, C to 10⁻¹⁴ |
| no height (A = 0.01) | η and C within 10⁻⁴ of 1: the constant |
| the compact area against 48π | 0.05 %, 1.1 %, 0.36 % on meshes of 6,136, 15,475 and 39,484 nodes |
| the W₁₄₃ gate: a height that is one Atkin–Lehner eigenform has \|φ\| equal at all four cusps | 0.6 to 1.5 % on 15,475 nodes |
| FF-33's height is η(13τ)²η(143τ)² in the eigenbasis | to 10⁻¹⁵ through q⁴⁰⁰ (`mtft.modular_units.F11_13`) |
| the generic height rand34, 39,484 nodes against 283,719 | within 2.1 % at A = 2, 1.1 % at A = 4 |

**The caveat, gated as a caveat.** For FF-33's height f₁₁(13τ), which has all 24 zeros at the cusps ∞ and 1/13, the cusp extension
fixes φ = 1 on those cusps' horocycles. On 39,484 nodes its lever is 6 % low at A = 1, 27 % at A = 2 and 49 % at A = 3 against
283,719 nodes, and the two finest meshes of the records still differ by 2 to 8 % above A ≈ 2.5. A test asserts that disagreement, so
that nobody takes a coarse-mesh number for this height as converged.

Frozen for comparison: three heights (f₁₁(13τ), rand34, and FF-34's f₁₁(13τ) + ε f₁₁(τ) at θ = π, ε = 0.03) on the meshes of 143,448
and 283,719 nodes, with the SHA-1 of the number files they were cut from.

Not here: the flavour fits that use η and C (FF-33 to FF-35), which are records in the studies tier; local pair masses; the 24-mode
envelope of FF-32; any statement that the model's metric or its κ is right.
