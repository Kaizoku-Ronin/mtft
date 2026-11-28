r"""mtft.rh_status — what the external proof of the Riemann hypothesis changes in the package's statements (CC-74, 2026-11-28).

None of this is MTFT's work.  RH was proved by others.  The package's RH-conditional statements become theorems because of that
proof, and each one keeps its dependence visible through a tag.

The external facts, as checked on the web on 28 November 2026:

- On 20 November 2026 Levent Alpöge (Anthropic) released a proof of the Riemann hypothesis in Lean, made with Claude.
- On 21 November 2026 a joint statement of the Lean and Mathlib communities, endorsed by the Lean FRO and the Mathlib Initiative,
  certified that both the statement (Mathlib's ``RiemannHypothesis``) and the proof are correct.
- The same Lean development also proves GRH for Dirichlet L-functions. The joint statement does not address those theorems.
- There is no human-readable proof yet. A Polymath project on GRH was launched on 25 November. The Clay prize has not been
  awarded.

So the package uses two tags:

- ``TAG_RH`` for consequences of RH;
- ``TAG_GRH`` for consequences of GRH for Dirichlet L-functions, which are machine-checked theorems of the same development but
  not part of the certification.

GRH for GL(2) L-functions, such as 143a1's and the level-143 newforms', is open and is not covered. Neither are simplicity of the
zeros, linear independence of their ordinates, or pair correlation beyond Montgomery's range; RH does not imply them.

The register is the project note ``claude/rh_path/RH_Upgrade_Register_20261120.md`` (20 November, status of 23 November, A10
added 25 November). Each module it names carries an appended note: its old text stays and the new status follows (CC-74).
CC-75 corrects two wordings the register flagged (``marked_gas`` and ``maass.trace``).

Layers: ``EXTERNAL``, ``TAG_RH``, ``TAG_GRH``; ``upgrades`` (A1–A10), ``conditional`` (C1–C4), ``manuscripts`` (items that live
outside the package, for Roger's decision), ``corrections`` (CC-74, CC-75); ``check_package``.
"""
from __future__ import annotations

import importlib

TAG_RH = ("[Thm, Ext: RH, Alpöge 2026 with Claude; Lean; statement and proof certified 21 Nov 2026 by the Lean and Mathlib "
          "communities]")
TAG_GRH = ("[Thm, Ext: GRH for Dirichlet L-functions, Lean theorems of the same development; not covered by the 21 Nov 2026 "
           "certification]")

EXTERNAL = {
    "released": "2026-11-20: Levent Alpöge (Anthropic), a Lean proof of the Riemann hypothesis made with Claude",
    "certified": ("2026-11-21: joint statement of the Lean and Mathlib communities, endorsed by the Lean FRO and the Mathlib "
                  "Initiative: the statement (Mathlib's RiemannHypothesis) and the proof are correct"),
    "also proved, not certified": "GRH for Dirichlet L-functions (theorems of the same Lean development)",
    "as of 2026-11-28": "no human-readable proof; a GRH Polymath launched 2026-11-25; the Clay prize not awarded",
    "checked": "on the web, 2026-11-28, before CC-74 was applied",
}

_UPGRADES = (
    ("A1", "mtft.riemann", "Th 1: RH ⟺ limsup_{y→0⁺} |𝒟(y)| < ∞",
     "Th 1a: 𝒟(y) is bounded as y → 0⁺, unconditionally", "RH"),
    ("A2", "mtft.peel", "the skeleton ladder: residual·X^{3/2} bounded as y → 0 ⟺ RH",
     "the residual·X^{3/2} is bounded as y → 0, unconditionally", "RH"),
    ("A3", "mtft.lchannels", "per even channel: residual·X^{3/2} bounded ⟺ GRH(χ)",
     "bounded for every even channel; every recorded channel zero lies on the line", "GRH"),
    ("A4", "mtft.critical_ensemble", "Li: RH ⟺ λ_n ≥ 0 for all n",
     "λ_n ≥ 0 for all n (and Th 1 and Speiser's criterion in the ensemble table hold)", "RH"),
    ("A5", "mtft.marked_gas", "Speiser: RH ⟺ ζ′ ≠ 0 in 0 < Re s < ½",
     "ζ′(s) ≠ 0 in 0 < Re s < ½, so Z₂(β) has no zeros (Fisher zeros) in −1 < Re β < −½", "RH"),
    ("A6", None, "Ledger 8.6 (the Euler shift): Robin's inequality ⟺ RH",
     "σ(n) < e^γ n log log n for every n > 5040 (Robin 1984); in the package only as FF-25's reading", "RH"),
    ("A7", "mtft.weil", "Weil positivity, checked at one window",
     ("Weil positivity holds on every window; W2's target (the critical-line share for the characters mod 11, 13, 143) is "
      "superseded, since all their zeros are on the line; W1's finite identities are unchanged"), "RH; GRH for W2"),
    ("A8", None, "Th 1 draft, Cor 1: RH ⟺ Λ ≤ 0 (de Bruijn–Newman)",
     "Λ = 0 exactly (Rodgers–Tao: Λ ≥ 0); for Dirichlet L-functions Λ_χ = 0 (Dobner, with GRH)", "RH; GRH for Λ_χ"),
    ("A9", "mtft.arithmetic_machine", "Möbius inversion on ℕ: 'open for ℕ (Riemann Hypothesis)'",
     "M(x) = O(x^{1/2+ε}) holds", "RH"),
    ("A10", "mtft.maass.scattering", "the continuum's resonances at s = ρ/2 decay at rate ¼ ⟺ RH",
     "every one decays at rate exactly ¼, in each of the four seats; the combs of 11 and 13 (rate ½) do not depend on RH",
     "RH"),
)

_CONDITIONAL = (
    ("C1", "mtft.gl2_peel", ("the ladder writes 143a1's zeros as 1 + iγ: GRH for L(143a1, s), GL(2), not covered; the "
                             "certified rank readout and L′(1) stand as they are")),
    ("C2", None, "WI-N1 and the level-143 newform L-functions: GL(2) GRH is open"),
    ("C3", "mtft.maass.trace", ("L(1, χ_D) from PARI: its class-group defaults are heuristic even under GRH, and the external "
                                "GRH is for Dirichlet L-functions only; the certificate is ``l1_dirichlet`` (CC-75)")),
    ("C4", None, ("simplicity of the zeros, linear independence of their ordinates (LI), pair correlation beyond Montgomery's "
                  "range: open; none follows from RH")),
)

_MANUSCRIPTS = (
    "A6: the Fact Ledger's 8.6 (Euler-shift vacuum stability) becomes a theorem with the tag above.",
    "A8: the Th 1 draft's Cor 1 becomes Λ = 0.",
    ("Register candidate 1: AG Pr 12.2.1–12.2.2, 12.6.2, AG §12.8 (iii) and (v) and Ledger 9.6 put ζ-zero corrections inside "
     "the bulk μ_N, against the register's §D identity D̄_{a,b}(s) = ζ(s − b) D_{a,b}(s)."),
    ("Register candidate 4: Paper 34 ties the Second Law to κ_BE ≥ 0 ⟺ RH; its own §6.3 table has κ_BE < 0, and the Second "
     "Law there holds termwise, independent of RH."),
)

_CORRECTIONS = {
    "CC-74": "The RH upgrades A1–A10 applied to the package's statements as appended notes with TAG_RH or TAG_GRH; C1–C4 marked "
             "as still conditional; the old text stays.",
    "CC-75": "Two wordings: marked_gas's 'vanishes in −1 < Re β < −½ ⟺ RH' should read 'is zero-free there ⟺ RH'; maass.trace's "
             "'conditionally on GRH in general' understates the caveat on PARI's defaults (C3).",
}


def upgrades() -> list:
    """A1–A10: {id, module (None if the statement lives outside the package), before, after, tag}."""
    return [{"id": a, "module": m, "before": b, "after": c, "tag": t} for a, m, b, c, t in _UPGRADES]


def conditional() -> list:
    """C1–C4: what the proof does not reach."""
    return [{"id": a, "module": m, "status": s} for a, m, s in _CONDITIONAL]


def manuscripts() -> tuple:
    """Items of the register that live in the manuscripts and the Fact Ledger, not in the package: for Roger's decision."""
    return _MANUSCRIPTS


def corrections() -> dict:
    return dict(_CORRECTIONS)


def _doc(module: str) -> str:
    return " ".join((importlib.import_module(module).__doc__ or "").split())          # line breaks do not count


def check_package() -> dict:
    """Every module the register names carries its CC-74 note with the right tag (and CC-75 where it applies)."""
    rh, grh = " ".join(TAG_RH.split()), " ".join(TAG_GRH.split())
    out = {}
    for u in upgrades():
        if u["module"]:
            doc = _doc(u["module"])
            want = [grh] if u["tag"] == "GRH" else [rh]
            if "GRH for" in u["tag"]:
                want.append(grh)
            out[u["id"]] = "CC-74" in doc and all(w in doc for w in want)
    for c in conditional():
        if c["module"]:
            out[c["id"]] = "CC-74" in _doc(c["module"]) or "CC-75" in _doc(c["module"])
    out["CC-75 marked_gas"] = "CC-75" in _doc("mtft.marked_gas")
    return out
