# VS-01 — how far the RH diagnostics can see a zero off the line (2026-11-28)

Module `mtft.visibility`; tests `tests/test_vs01_visibility.py`. From the project note `claude/rh_path/RH_Path_Assessment_20261120.md`
(§§3 and 5; pre-registered on 20 November 2026, six forecasts of six) and its script. Off the puzzle map.

The package has two criteria for the Riemann hypothesis that it evaluates on finite ranges: the boundedness of 𝒟(y) as y → 0 (Th 1,
`mtft.riemann`) and the positivity of Li's coefficients (`mtft.critical_ensemble`). This module answers one question about each: where
would a zero at ½ + δ + iγ, put there by hand, first show? It says nothing about whether the hypothesis holds.

**Th 1.** In the zero sum the term of ρ′ = ½ + δ + iγ grows faster than the first zero's by X^{−δ} and starts smaller by a factor of
order e^{−πγ/2}. It first outweighs the first zero's term at log(1/X*) = (log|c_ρ₁| − log|c_ρ′|)/δ ≈ π(γ − γ₁)/(2δ), X = 2πy.
`visibility_depth` gives it by direct evaluation up to heights of a few thousand, and at any height from a rigorous bracket.

| γ | δ = 0.1 | δ = 0.25 | δ = 0.4 |
|---|---|---|---|
| 30 | 100.3 | 40.2 | 25.2 |
| 100 | 564.8 | 225.8 | 141.1 |
| 300 | 1920.3 | 768.1 | 480.1 |
| 1000 | 6686.0 | 2674.4 | 1671.5 |

The table is log₁₀(1/y*). At the height to which the zeros are verified, 3 × 10¹² (Platt and Trudgian 2021), it is 2.05 × 10¹³,
8.19 × 10¹² and 4.18 × 10¹² for δ = 0.1, 0.25 and 0.49. The package's scans of 𝒟 reach y = 10⁻⁷; the project's deepest reached 10⁻⁹⁵.

**Li.** A quadruplet at (γ, δ) turns λ_n negative first at n* of order (γ²/δ)·log(bulk): 342,759 at (50, 0.1), 126,291 at (50, 0.25),
1,534,362 at (100, 0.1), and 1.19 × 10²⁷ at (3 × 10¹², 0.49). The package certifies λ₁ to λ₁₂.

Status. The coefficients, the bracket and the quadruplet's term are EXACT evaluations, and the direct value lies inside the bracket at
every point of the table. The leading law is within 0.7 % of the exact depth at γ = 1000 (found here; the note stated the law and did
not test it). The bulk of λ_n on the line, (n/2)(log n − 1 + γ_E − log 2π), is an ESTIMATE, so n* is one too; the scan and the closed
form agree within 0.16 %.

Found in the port: the script's scan honoured its cap only between chunks of two million, so a small cap was ignored. The module's scan
stops at the cap.

Not shipped: the assessment itself, the register of what an external proof would upgrade, and the note on linear independence. They
are in the project, and what the package states about the hypothesis is unchanged by this release.
