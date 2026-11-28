#!/usr/bin/env python3
"""
The Legend — a map key to the arithmetic territory
====================================================

MIT License — Copyright (c) 2026 Roger Tano
See LICENSE file for full terms.

mtft computes artifacts of the number line — structures older than the
universe whose physical shadows are the constants of nature. A package
like that needs more than help(): it needs a LEGEND in the cartographic
sense. Every entry here answers four questions ordinary documentation
cannot:

  WHAT   — the nature of the object (identity / ensemble / diagnostic /
           engine / certificate / standard / constant / definition)
  WHERE  — its tier, and its Arithmetica Generale primitive signature:
           which of the five cognitive acts it exercises —
              I ITERATE (*)   II DIVIDE (/)   III ASSEMBLE (S)
              IV EXTRACT (^)  V CURVE (d)
  HOW TRUE — the corpus epistemic tag (Df definition, Pp proposition,
           Pr proved, Conj conjecture, Heur heuristic, Cert machine
           certificate) and an exactness class:
              EXACT        closed-form identity, machine-precision
              CERTIFIED(e) numeric, sealed to stated tolerance
              DIAGNOSTIC   monotone bounds / truncations / scans
              PHENO        confronts measured data
  WHENCE — upstream derivation links. Arithmetic chains terminate in
           the integers. External reference inputs are labelled GIVEN
           and retain their own provenance; they are not derived by MTFT.

Interfaces:
    python -m mtft.legend            the map (tiers, glyphs, tags)
    python -m mtft.legend card NAME  one entry, full detail
    python -m mtft.legend trace NAME derivation chain down to N
    python -m mtft.legend status     epistemic audit of the surface
    python -m mtft.legend status Pr  filter by tag (or EXACT, etc.)
    python -m mtft.legend search T   substring search

    >>> import mtft; mtft.what("dirichlet_curvature")

Roger Tano — MTFT Research Program — July 2026
"""

from __future__ import annotations

import os
import sys
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple

# ── glyphs & tags ─────────────────────────────────────────────

PRIMITIVE_GLYPHS = {"I": "*", "II": "/", "III": "S", "IV": "^", "V": "d"}
PRIMITIVE_NAMES = {"I": "ITERATE", "II": "DIVIDE", "III": "ASSEMBLE",
                   "IV": "EXTRACT", "V": "CURVE"}

TAGS = ("Df", "Pp", "Pr", "Conj", "Heur", "Cert")
EXACTNESS = ("EXACT", "CERTIFIED", "DIAGNOSTIC", "PHENO", "GIVEN")

_ANSI = {"Df": "\033[36m", "Pp": "\033[33m", "Pr": "\033[32m",
         "Conj": "\033[35m", "Heur": "\033[90m", "Cert": "\033[92m",
         "reset": "\033[0m", "dim": "\033[2m", "bold": "\033[1m"}


def _color_on() -> bool:
    return sys.stdout.isatty() and not os.environ.get("NO_COLOR")


def _c(tag: str, s: str) -> str:
    if not _color_on():
        return s
    return f"{_ANSI.get(tag, '')}{s}{_ANSI['reset']}"


# ── the entry ─────────────────────────────────────────────────

@dataclass
class LegendEntry:
    name: str
    tier: str                    # "0".."11" or "GIVENS"
    kind: str                    # constant/definition/identity/ensemble/...
    primitives: Tuple[str, ...]  # subset of ("I","II","III","IV","V")
    tag: str                     # Df/Pp/Pr/Conj/Heur/Cert
    exactness: str               # EXACT / CERTIFIED(...) / DIAGNOSTIC / PHENO / GIVEN
    nature: str                  # one line: what it IS
    example: str = ""            # how to call it
    upstream: Tuple[str, ...] = ()   # names of parents in the derivation
    ref: str = ""                # paper / test anchor

    @property
    def glyphs(self) -> str:
        return "".join(PRIMITIVE_GLYPHS[p] for p in self.primitives)


REGISTRY: Dict[str, LegendEntry] = {}


def _reg(e: LegendEntry):
    REGISTRY[e.name] = e


# ═══════════════════════════════════════════════════════════════
#  THE GIVENS — older than the universe
# ═══════════════════════════════════════════════════════════════

_reg(LegendEntry("integers", "GIVENS", "constant", (), "Df", "GIVEN",
                 "N. The number line. Every chain below ends here.",
                 ref="Peano 1889; AG Ch.0"))
_reg(LegendEntry("N_143", "GIVENS", "constant", ("II",), "Df", "GIVEN",
                 "143 = 11 x 13 — the level. Semiprime; two odd primes.",
                 upstream=("integers",)))
_reg(LegendEntry("X0_143", "GIVENS", "constant", ("V",), "Df", "GIVEN",
                 "The modular curve X0(143): genus 13, four cusps.",
                 example="from mtft.modular_curve import X0",
                 upstream=("N_143",)))
_reg(LegendEntry("genus_13", "GIVENS", "constant", ("V",), "Pr", "EXACT",
                 "genus(X0(143)) = 13. The geometric backbone number.",
                 upstream=("X0_143",), ref="LMFDB 143.2"))
_reg(LegendEntry("index_168", "GIVENS", "constant", ("II",), "Pr", "EXACT",
                 "[SL2(Z):Gamma0(143)] = 168 = |PSL(2,7)| = genus^2 - 1.",
                 upstream=("X0_143",)))
_reg(LegendEntry("dim_S2_11", "GIVENS", "constant", ("III",), "Pr", "EXACT",
                 "dim S2^new(Gamma0(143)) = 11; Galois orbits [1,4,6].",
                 upstream=("X0_143",), ref="LMFDB"))
_reg(LegendEntry("monster_order", "GIVENS", "constant", ("III",), "Pr", "EXACT",
                 "|M| ~ 8.08e53 — Monster group order; dim V-natural = 196883.",
                 upstream=("integers",), ref="Griess 1982; moonshine"))
_reg(LegendEntry("w_n", "GIVENS", "definition", ("I", "II", "III"), "Df", "EXACT",
                 "w_n = sum_{d|n} (log d)/d — the holonomy weights. THE input.",
                 example="mtft.arithmetic.weights(n_max)",
                 upstream=("integers",)))
_reg(LegendEntry("tano_weight_lattice", "GIVENS", "definition",
                 ("I", "II", "III"), "Df", "EXACT",
                 "Two-species lattice w^(a,b): skeleton (Lambda, zero-tuned) "
                 "vs bulk (log, zero-blind); unifies stiffness, bulk, and Z_D "
                 "as lattice points.",
                 upstream=("w_n",), ref="L1/L2 draft Df 0 (two-engine, Jul 2026)"))

# ═══════════════════════════════════════════════════════════════
#  MARQUEE ENTRIES BY TIER (curated; introspection covers the rest)
# ═══════════════════════════════════════════════════════════════

_reg(LegendEntry("alpha_inverse", "3", "identity", ("I", "II", "III", "IV", "V"),
                 "Pr", "CERTIFIED(3.5ppm)",
                 "alpha^-1 = ln|M| + genus - 1/11 + O(1e-4) = 137.0355...",
                 example="python -m mtft verify",
                 upstream=("monster_order", "genus_13", "dim_S2_11"),
                 ref="Paper 27; corrected ln|M| (audit B2)"))
_reg(LegendEntry("X0_143_engine", "1", "engine", ("III", "IV"), "Pr", "EXACT",
                 "ModularCurve engine for X0(143): genus, cusps, Hecke "
                 "spectrum, homology; newform orbits [1,4,6] LMFDB-anchored "
                 "in x0_143.py.",
                 example="mtft.X0(143).summary()",
                 upstream=("X0_143",)))
_reg(LegendEntry("HosotaniMTFT", "2", "engine", ("I", "III", "V"), "Pp", "PHENO",
                 "Gauge-Higgs unification: Higgs as A_tau holonomy; "
                 "center-projected effective potential.",
                 example="mtft.HosotaniMTFT().find_vacuum()",
                 upstream=("w_n",)))
_reg(LegendEntry("mu_stiffness", "5c", "identity", ("I", "II", "III", "V"),
                 "Pr", "EXACT",
                 "mu_N(y) = sum n^2 w_n e^{-2pi y n}(1 - cos 2pi n/N): "
                 "the defined Laplace-ensemble stiffness diagnostic (the papers' 'mass gap'); neither the Hessian "
                 "of the current single-trace Polyakov action nor a spectral gap — CC-35.",
                 example="mtft.tower / viz.make_hero",
                 upstream=("w_n",)))
_reg(LegendEntry("filtered_moment_identity", "5d", "identity",
                 ("I", "III", "IV", "V"), "Pr", "EXACT",
                 "mu_N(y) = (1/4pi^2)[T''(y) - Re T''(y - i/N)] — the stiffness "
                 "as twisted-minus-untwisted curvature. Machine precision. (CC-35: not a spectral gap.)",
                 example="mtft.filtered_moment_identity(0.18174, N=3)",
                 upstream=("mu_stiffness",), ref="v0.7.1; N=3 = SU(3) center"))
_reg(LegendEntry("y_c", "5c", "constant", ("V",), "Pr", "CERTIFIED",
                 "Confinement depth y_conf = 0.18174 (canonical; "
                 "CriticalDepths). Bulk zero of the stiffness landscape.",
                 upstream=("mu_stiffness",)))
_reg(LegendEntry("corrected_rh_diagnostic", "5d", "diagnostic",
                 ("I", "III", "IV", "V"), "Pr", "DIAGNOSTIC",
                 "Th 1: RH <=> limsup |(kappa^L - kappa_Main)(2pi y)^{-3/2}| "
                 "< inf. Supersedes the false kappa>=0 propositions. "
                 "CC-74 (2026-11-28): RH is now a theorem (mtft.rh_status), so D is bounded.",
                 example="mtft.corrected_rh_diagnostic(...)",
                 upstream=("tano_weight_lattice",),
                 ref="L1/L2 draft Th 1; conspiracy/crossover scans"))
_reg(LegendEntry("Z_D_closed_form", "9", "identity", ("III", "IV"), "Pr", "EXACT",
                 "Z_D(beta) = sum w_n n^-beta = -zeta(beta) zeta'(beta+1). "
                 "The Dirichlet ensemble has a closed form.",
                 example="mtft.dirichlet_ensemble(beta)",
                 upstream=("w_n",), ref="arithmetic_wick; audit-verified"))
_reg(LegendEntry("dirichlet_curvature", "5d", "identity", ("IV", "V"),
                 "Pr", "EXACT",
                 "g_D(beta) = d2 log zeta(beta) + d2 log(-zeta'(beta+1)) — "
                 "Fisher-Rao curvature splits: prime piece + zeta' piece.",
                 example="mtft.dirichlet_curvature(3.0)",
                 upstream=("Z_D_closed_form",),
                 ref="Speiser (1935) lives in the zeta' piece"))
_reg(LegendEntry("marked_gas", "5d", "ensemble", ("IV", "V"), "Pr", "EXACT",
                 "Marked primon gas: Gibbs state rho_n = (log n) n^-(beta+1) / "
                 "(-zeta'(beta+1)) on l2(N>=2); H = log Q; spectrum "
                 "E_n = (beta+1) log n - log log n; prime-shift isometries.",
                 example="mtft.marked_gas.gates()",
                 upstream=("Z_D_closed_form",),
                 ref="Marked Primon Gas note v0.1.1 (July 2026)"))
_reg(LegendEntry("kms_flow", "5d", "identity", ("IV", "V"), "Pr",
                 "CERTIFIED(1e-12)",
                 "Modular flow alpha_t = Ad e^{itK} satisfies KMS at t+i "
                 "termwise: rho_n e^{-Delta E_n} = rho_{pn}; the wrong-sign "
                 "control (t-i) fails by 4.574, as it must.",
                 example="mtft.marked_gas.kms_check(p=2, beta=2.0, t=1.0)",
                 upstream=("marked_gas",),
                 ref="note v0.1.1 sec.5; BC twist vanishes in the UV"))
_reg(LegendEntry("cold_gas_amplitude", "5d", "identity", ("III", "IV"), "Pr",
                 "EXACT",
                 "Cold gas: A_n ~ B n^alpha / Gamma(alpha+1) with "
                 "alpha = -zeta'(2), B = e^{-zeta''(2)} (gamma-cancellation); "
                 "certified 0.14040 vs closed form 0.14027492... (0.09%) at "
                 "N=1e5, converging from above.",
                 example="mtft.marked_gas.cold_gas_report(100_000)",
                 upstream=("Z_D_closed_form",),
                 ref="note v0.1.1 sec.6; Karamata Tauberian"))
_reg(LegendEntry("spectral_edge_soft", "5d", "diagnostic", ("IV", "V"), "Pr",
                 "DIAGNOSTIC",
                 "Edge softness at (beta+1) log p: mass(gap<eps) = "
                 "[M^-beta (log M/beta + 1/beta^2) + O(log M M^-beta-1)] / "
                 "(-zeta'(beta+1)), M = exp(log p/(e^eps-1)); per-level "
                 "convention pinned.",
                 example="mtft.marked_gas.edge_mass(p=2, beta=2.0, eps=0.1)",
                 upstream=("marked_gas",),
                 ref="note v0.1.1; audit Addendum U.4 (the auditor's law)"))
_reg(LegendEntry("hadamard_zetaprime_check", "5d", "identity", ("III", "IV", "V"),
                 "Pr", "CERTIFIED(1e-5)",
                 "d2 log(-zeta'(s)) = 2/(s-1)^2 - sum_{rho'}(s-rho')^-2 over "
                 "the certified 19-zero census; use s in [3,10] "
                 "(conditioning).",
                 example="mtft.hadamard_zetaprime_check(3.0)",
                 upstream=("dirichlet_curvature",), ref="v0.7.1 Addendum I"))
_reg(LegendEntry("li_lambda", "10", "identity", ("I", "III", "IV", "V"),
                 "Pr", "EXACT",
                 "Li coefficients lambda_n: Taylor family of log xi at s=1; "
                 "three cross-certified methods; lambda_1 = 1+gamma/2-ln(4pi)/2.",
                 example="mtft.li_criterion_report(12)",
                 upstream=("integers",),
                 ref="Bombieri-Lagarias caveat attached to every report"))
_reg(LegendEntry("li_lambda_zero_sum", "10", "diagnostic", ("I", "III"),
                 "Pr", "DIAGNOSTIC",
                 "Truncated zero-sum: monotone lower bounds; tail is "
                 "density-dominated (S(T) ~ 0.1% at gamma~236).",
                 example="mtft.li_lambda_zero_sum(3, 100)",
                 upstream=("li_lambda",)))
_reg(LegendEntry("falsify_engine", "5b", "engine", ("I", "IV"), "Pp", "PHENO",
                 "23 pre-registered zero-parameter predictions; ppm ledger; "
                 "no cherry-picking.",
                 example="mtft.falsify.honest_report()",
                 upstream=("alpha_inverse", "mu_stiffness")))
_reg(LegendEntry("monster_hash", "7", "engine", ("I", "II", "III", "IV"),
                 "Heur", "DIAGNOSTIC",
                 "SL(2,Z)-sponge hash; 49.95% avalanche; research-grade "
                 "(collision-resistance gap documented).",
                 example="from mtft.monster_hash import MonsterHash",
                 upstream=("X0_143",)))
_reg(LegendEntry("decompose_turing_machine", "9", "definition",
                 ("I", "II", "III", "IV", "V"), "Df", "EXACT",
                 "A Turing machine as a five-primitive AG object; "
                 "computation generated, not imported.",
                 example="mtft.decompose_turing_machine()",
                 upstream=("integers",), ref="arithmetic_machine v0.7.0"))
_reg(LegendEntry("lhcb_bridge", "8", "engine", ("IV",), "Pp", "PHENO",
                 "ROOT-ntuple confrontation via uproot; Run 1 open data "
                 "(DOI-cited) in scope.",
                 example="from mtft.lhcb_analysis import ...",
                 upstream=("falsify_engine",)))

# ── Tier 11: Certificates & Standards (July 2026) ─────────────

_reg(LegendEntry("jc_counterexample", "11", "certificate",
                 ("I", "II", "III", "IV"), "Cert", "EXACT",
                 "The degree-7 Jacobian Conjecture counterexample "
                 "(Alpoge/Claude Fable 5, Jul 20 2026): det DF = -2, "
                 "degree 3, S3 monodromy, missed curve. Self-certifying; "
                 "re-derived dependency-free on every call. JC false n>=3.",
                 example="mtft.jc_verify_all(verbose=True)",
                 upstream=("integers",),
                 ref="scripts/jc/; 7*6*4=168 flagged AG-D5, dismissed"))
_reg(LegendEntry("binned_log_slope", "11", "standard", ("I", "IV"),
                 "Df", "EXACT",
                 "A.7 slope estimator: terminal-bin guard (min_bin) kills "
                 "the 0.035 leverage bias.",
                 example="mtft.binned_log_slope(ys, vals)",
                 upstream=("integers",), ref="estimator_standards; L1/L2 A.7"))
_reg(LegendEntry("stride_resonance_check", "11", "standard", ("I", "II"),
                 "Df", "EXACT",
                 "Flags sliding-window strides near-resonant with a known "
                 "oscillation (gamma_3 x 6-decade: 54.994 cycles, the trap).",
                 example="mtft.stride_resonance_check(25.0109, 6.0)",
                 upstream=("integers",)))

TIER_TITLES = {
    "GIVENS": "THE GIVENS — older than the universe",
    "0": "Constants & Arithmetic", "1": "Modular Geometry & Forms",
    "2": "Gauge-Higgs", "3": "Phenomenology", "4": "Lattice & Fermions",
    "5": "Bridges & Dark Sector", "5b": "Falsifiability",
    "5c": "Multi-N Tower", "5d": "Riemann / Speiser-Hadamard",
    "5e": "LHC Materials", "6": "Quantum", "7": "Cryptography",
    "8": "LHC Confrontation", "9": "Computation & Wick",
    "10": "Critical Ensemble (Li)", "11": "Certificates & Standards",
}


# ═══════════════════════════════════════════════════════════════
#  VIEWS
# ═══════════════════════════════════════════════════════════════

def _entry_line(e: LegendEntry) -> str:
    tag = _c(e.tag, f"[{e.tag:>4s}]")
    gl = f"{e.glyphs:<5s}"
    ex = e.exactness.split("(")[0]
    return f"  {tag} {gl} {e.name:<28s} {ex:<10s} {e.nature}"


def legend_map() -> str:
    """The map: all registered entries grouped by tier."""
    tiers: Dict[str, List[LegendEntry]] = {}
    for e in REGISTRY.values():
        tiers.setdefault(e.tier, []).append(e)
    order = ["GIVENS"] + sorted((t for t in tiers if t != "GIVENS"),
                                key=lambda s: (len(s), s))
    out = [_c("bold", "MTFT LEGEND — map key to the arithmetic territory"),
           _c("dim", "  glyphs: * ITERATE  / DIVIDE  S ASSEMBLE  "
                     "^ EXTRACT  d CURVE"),
           _c("dim", "  tags:   Df Pp Pr Conj Heur Cert   ·   "
                     "trace NAME follows any chain to N"), ""]
    for t in order:
        out.append(_c("bold", f"─── Tier {t}: {TIER_TITLES.get(t, '')} ───"))
        for e in sorted(tiers[t], key=lambda x: x.name):
            out.append(_entry_line(e))
        out.append("")
    return "\n".join(out)


def card(name: str) -> str:
    """Full detail for one entry (falls back to live introspection)."""
    e = REGISTRY.get(name)
    if e is None:
        return _introspect_card(name)
    lines = [
        _c("bold", f"{e.name}") + f"   {_c(e.tag, '[' + e.tag + ']')} "
        f"{e.exactness}   tier {e.tier} · {e.kind}",
        f"  primitives : {e.glyphs}  "
        + " ".join(PRIMITIVE_NAMES[p] for p in e.primitives),
        f"  nature     : {e.nature}",
    ]
    if e.example:
        lines.append(f"  usage      : {e.example}")
    if e.upstream:
        lines.append(f"  upstream   : {', '.join(e.upstream)}")
    if e.ref:
        lines.append(f"  ref        : {e.ref}")
    return "\n".join(lines)


def _introspect_card(name: str) -> str:
    """Unregistered names: live signature + docstring first line."""
    try:
        import mtft as _m
        obj = getattr(_m, name)
    except Exception:
        return f"  '{name}' not in registry and not an mtft export."
    import inspect
    try:
        sig = str(inspect.signature(obj))
    except (TypeError, ValueError):
        sig = ""
    doc = (inspect.getdoc(obj) or "").split("\n")[0]
    return (f"{name}{sig}   [UNREGISTERED — introspected]\n"
            f"  {doc}\n"
            f"  (curated legend entry pending; epistemic tag unknown)")


def trace(name: str, _depth: int = 0,
          _path: Tuple[str, ...] = ()) -> str:
    """Walk provenance to arithmetic or explicitly declared external givens.
    Shared ancestors are allowed; only a cycle on the current path is cut.
    """
    e = REGISTRY.get(name)
    pad = "   " * _depth + ("└─ " if _depth else "")
    if e is None:
        return f"{pad}{name}  [unregistered]"
    line = (f"{pad}{_c(e.tag, e.name)}  "
            f"{_c('dim', '[' + e.tag + ', ' + e.exactness + ']')}")
    out = [line]
    if name in _path:
        out.append("   " * (_depth + 1) + "└─ (cycle — cut)")
        return "\n".join(out)
    for up in e.upstream:
        out.append(trace(up, _depth + 1, _path + (name,)))
    if not e.upstream and name == "integers":
        out.append("   " * (_depth + 1)
                   + _c("dim", "└─ end of chain. It was always the integers."))
    elif not e.upstream and e.exactness == "GIVEN":
        out.append("   " * (_depth + 1)
                   + _c("dim", "└─ external reference input; not an MTFT derivation."))
    return "\n".join(out)


def status(filter_tag: Optional[str] = None) -> str:
    """Epistemic audit of the registered surface."""
    entries = list(REGISTRY.values())
    if filter_tag:
        entries = [e for e in entries
                   if e.tag == filter_tag
                   or e.exactness.split("(")[0] == filter_tag]
        hdr = f"entries with tag/exactness = {filter_tag}"
    else:
        hdr = "epistemic audit of the registered surface"
    out = [_c("bold", f"LEGEND STATUS — {hdr}"), ""]
    if filter_tag:
        for e in sorted(entries, key=lambda x: (x.tier, x.name)):
            out.append(_entry_line(e))
    else:
        by_tag: Dict[str, int] = {}
        by_ex: Dict[str, int] = {}
        for e in entries:
            by_tag[e.tag] = by_tag.get(e.tag, 0) + 1
            by_ex[e.exactness.split("(")[0]] = \
                by_ex.get(e.exactness.split("(")[0], 0) + 1
        out.append("  by tag:      "
                   + "  ".join(f"{_c(t, t)}={by_tag.get(t, 0)}" for t in TAGS))
        out.append("  by exactness: "
                   + "  ".join(f"{x}={by_ex.get(x, 0)}" for x in EXACTNESS))
        out.append(f"  total registered: {len(entries)} "
                   f"(unregistered exports fall back to introspection)")
    return "\n".join(out)


def search(term: str) -> str:
    t = term.lower()
    hits = [e for e in REGISTRY.values()
            if t in e.name.lower() or t in e.nature.lower()]
    if not hits:
        return f"  no legend entries matching '{term}'"
    return "\n".join(_entry_line(e)
                     for e in sorted(hits, key=lambda x: x.name))


def what(name: str) -> None:
    """REPL-speed: print the card."""
    print(card(name))


def legend() -> None:
    """REPL-speed: print the map."""
    print(legend_map())



# ── Tier 0b ancestry registrations (combinatorial, v0.13.0) ──
from mtft.combinatorial import ANCESTRY_LEGEND as _ANCESTRY_LEGEND
for _d in _ANCESTRY_LEGEND:
    if _d["name"] not in REGISTRY:
        _reg(LegendEntry(**_d))

# ── Tier 12 promotion registrations (v0.14.0) ─────────────────
# Constants nominated by INTEGRATION v0.14.0 (auditor-composed entries;
# values certified in mtft.moments / mtft.curvature / mtft.eisenstein).
PROMOTION_LEGEND: Tuple[Dict[str, object], ...] = (
    dict(name="tano_second_moment_closed_form", tier="0", kind="constant",
         primitives=("I", "IV"), tag="Pr", exactness="EXACT",
         nature="<w^2>_beta = zeta''(v)C0 − 2 zeta'(v)C1 + zeta(v)C2, "
                "v = beta+2, C-blocks in zeta(beta+1), zeta(2beta+2). "
                "chi_w = T − zeta'(beta+1)^2; Cov(log n, w) = zeta''(beta+1). "
                "Cold values T(1) = 1.70276979154901697001, "
                "chi_w(1) = 0.82377306237833093427.",
         example="mtft.moments.weight_second_moment(1)",
         upstream=("w_n",), ref="studies/promotion_2026aug/w2_susceptibility.py"),
    dict(name="hessian_cancellation_theorem", tier="0", kind="identity",
         primitives=("IV",), tag="Pr", exactness="EXACT",
         nature="For a Hessian metric the Brioschi second-derivative block "
                "is −1/2 k4 + k4 − 1/2 k4 = 0: the fourth cumulant "
                "contributes NOTHING to the curvature of any exponential "
                "family. Gaussian convention lock K = −1/2.",
         example="mtft.curvature.gaussian_family_curvature()",
         upstream=("tano_second_moment_closed_form",),
         ref="studies/promotion_2026aug/curvature_tano_manifold.py (11 gates)"),
    dict(name="hagedorn_slope_A", tier="0", kind="constant",
         primitives=("IV",), tag="Pr", exactness="CERTIFIED(1e-28)",
         nature="dK/dbeta at the Hagedorn edge: A = (zeta''(2) kappa3_cold − "
                "kappa_wwl_cold chi_cold) / (2 chi_cold^2) = "
                "0.423657463797093480081718158187. The wall is approached "
                "FLAT, linearly from positive curvature.",
         example="mtft.curvature.hagedorn_slope()",
         upstream=("hessian_cancellation_theorem",),
         ref="studies/promotion_2026aug/curvature_tano_manifold.py G5"),
    dict(name="curvature_profile_milestones", tier="0", kind="constant",
         primitives=("IV",), tag="Pr", exactness="CERTIFIED(1e-9)",
         nature="The (beta, lambda=0) profile: positive dome, summit "
                "beta* = 4.593591164956, K* = 1.19569598199193852905; "
                "flat temperature beta_0 = 8.8565170425 (sign change).",
         example="mtft.curvature.gaussian_curvature(4.593591164956)",
         upstream=("hessian_cancellation_theorem",),
         ref="studies/promotion_2026aug/curvature_tano_manifold.py G6"),
    dict(name="cold_dive_law", tier="0", kind="constant",
         primitives=("IV",), tag="Pr", exactness="CERTIFIED(1e-15)",
         nature="Cold tail K ~ −c (6/5)^beta, c = 0.270126465305424759517602 "
                "[RETRACTED by CC-04: six-atom beta=200 extraction carried "
                "atom-6 contamination (5/6)^200 = 1.46e-16; correct closed "
                "form in cold_amplitude_closed_form_CC04]; "
                "rate 6/5 = Boltzmann ratio of the first new prime (5) to "
                "the first mixed composite (6). Rigidity locks: K = 1/4 "
                "identically on {1,2,3} and {1,2,3,4} (atom 4 inert); "
                "atom 5 flips the sign. Deep-cold geometry = geometry of "
                "the first six integers.",
         example="mtft.curvature.finite_atom_curvature(60, (1,2,3,4,5,6))",
         upstream=("hessian_cancellation_theorem",),
         ref="studies/promotion_2026aug/curvature_tano_manifold.py G7"),
    dict(name="congruence_primes_X0143", tier="1", kind="constant",
         primitives=("II", "III"), tag="Pr", exactness="CERTIFIED(Sturm for 5; census E2-sampled)",
         nature="Eisenstein congruence norm-moduli of the four Hecke "
                "blocks of X0(143): 143a1 → 1 (no congruence), 11a1 ghost "
                "→ 5 (= Mazur numerator((11−1)/12), Sturm-certified), "
                "f2 quartic → 7, f3 sextic → 12 = 2^2·3.",
         example="mtft.eisenstein.congruence_census()",
         upstream=("X0_143_engine",),
         ref="studies/promotion_2026aug/x0143_hecke_particles.py; "
             "studies/promotion_2026aug/eisenstein_congruences.py"),
)
for _d in PROMOTION_LEGEND:
    if _d["name"] not in REGISTRY:
        _reg(LegendEntry(**_d))

# ── Tier 13 v0.15.0 registrations (certification wave) ─────────
V0150_LEGEND: Tuple[Dict[str, object], ...] = (
    dict(name="wseries_shift_chain_CC02", tier="0", kind="identity",
         primitives=("I",), tag="Pr", exactness="EXACT",
         nature="sum w_n n^-s = F(s+1) = −zeta(s)·zeta'(s+1) (CC-02; "
                "Paper 1 Prop 1.5's −zeta'(s+1) is the summand series, "
                "AG Pr 4.1.4 mistranscribes). Three-route E2: sieve "
                "7.1e-15, s=3 numeric 5.2e-12, F-consistency.",
         example="mtft.weil.w_series_check(3)",
         upstream=("w_n",),
         ref="studies/v0150_2026aug/CC-02_wseries_shift_chain.md"),
    dict(name="curvature_rigidity_theorem", tier="0", kind="identity",
         primitives=("IV",), tag="Pr", exactness="EXACT",
         nature="A 2-dim discrete exponential family supported on one "
                "affine line plus exactly one off-line point has K = 1/4 "
                "identically (warped form ds^2 = dy^2 + cos^2(y/2) drho^2). "
                "{1,2,3,4} is in the class: X_4 = 2 X_2 exactly. Out-of-"
                "sample {1,2,4,8}, {1,2,4,16} to 1e-115; sharpness gated "
                "both directions. Classify with rigidity_class().",
         example="mtft.curvature.rigidity_class([(0,0),(1,0),(0,1)])  # -> 1",
         upstream=("hessian_cancellation_theorem",),
         ref="studies/v0150_2026aug/arithmetic_area_geometry.py A1-A6"),
    dict(name="cold_amplitude_closed_form_CC04", tier="0", kind="constant",
         primitives=("IV",), tag="Pr", exactness="EXACT",
         nature="c = (9 L5^2)/(25 L2 L3) [1 − (9/5) L5/L3 + (4/5) L5/L2] "
                "= 0.27012646530542495706433719670365 (CC-04; supersedes "
                "cold_dive_law's retracted 16th digit). Cold core "
                "{1,2,3,5}, rate 6/5 = 36/30.",
         example="mtft.curvature.cold_amplitude()",
         upstream=("cold_dive_law",),
         ref="studies/v0150_2026aug/CC-04_cold_amplitude.md"),
    dict(name="weil_compressed_form_W1", tier="5d", kind="identity",
         primitives=("I", "V"), tag="Cert", exactness="E2(3.472e-09)",
         nature="Gabor-compressed Weil form: prime side vs zero side of "
                "the band-limited kernel agree to 3.472e-09 (W1-P1, "
                "pre-registered <= 1e-5); C/N = 0.73398 in [0.729, 0.739] "
                "(W1-P2, anchor 0.734). Lemma 3.2 re-proved independently. "
                "Fourth column of the Three Ensembles table.",
         example="python -m pytest tests/test_weil.py",
         upstream=("hadamard_zetaprime_check",),
         ref="studies/v0150_2026aug/W1_weil_compression_study.md"),
    dict(name="c9b_period_sign_adjudication", tier="1", kind="identity",
         primitives=("II", "III"), tag="Cert", exactness="EXACT + E2(1e-7)",
         nature="Re lambda_1 = −1/2 EXACTLY for the 143a1 period lattice "
                "(Route A: exact rational Manin symbols). Route B "
                "(q-expansion slash-integrals, own a_n sieve, no PARI "
                "mfsymboleval) reproduces v6 per_277 to 1e-7; {1/38,2/77} "
                "= −per_11 to 4e-15 by Manin integrality. v6 sign "
                "CORRECT; Paper 33 v2 archive needs sign-only correction.",
         example="studies/v0150_2026aug/c9b_exact_symbol.py",
         upstream=("X0_143_engine",),
         ref="studies/v0150_2026aug/c9b_exact_symbol.json; c9b_routeB.json"),
)
for _d in V0150_LEGEND:
    if _d["name"] not in REGISTRY:
        _reg(LegendEntry(**_d))


# ── v0.32.0 registrations: surface engines, research gates, corrections ──
V0320_LEGEND = (
    dict(name="al_lift_on_S0", tier="1", kind="identity", primitives=("II", "V"), tag="Pr", exactness="EXACT",
         nature="Atkin–Lehner lift to the half-forms H^0(S0), section normalisation: A^2 = +1, B^2 = -1, [A,B] = -1 (D8).",
         example="mtft.surface.arithspin.al_lift_on_S0()", upstream=("X0_143",), ref="TRI-02; docs/SM/REVIEW_V0311_RESPONSE.md"),
    dict(name="theta_compatible_al_lift", tier="1", kind="identity", primitives=("II", "V"), tag="Pr", exactness="EXACT",
         nature="CC-27: the lift compatible with the square map S0^2 -> K (omega = eta(t)^2 eta(11t)^2 dt, W11* omega = -omega, "
                "W13* omega = 13 u^2 omega) is A~ = iA, B~ = B: all squares -1, Q8.  Sym^2 intertwiner is the gate.",
         example="mtft.surface.arithspin.check_theta_square_map()", upstream=("al_lift_on_S0",), ref="handoff audit §3; tests/test_surface_cc27_q8.py"),
    dict(name="spin_circle_cohomology", tier="1", kind="identity", primitives=("II", "V"), tag="Pr", exactness="EXACT",
         nature="Rank-one local systems on the spin circle bundle (Euler 12) of X0(143): fiber holonomy != 1 => acyclic; "
                "degrees +-3, +-6 lose every bulk mode (SC7-01 physical gate FAIL, computation PASS).",
         example="mtft.surface.spin_circle.m1_sector_cohomology(3)", upstream=("genus_13",), ref="studies/handoff_2026-09-18_v0314_to_AXG04/01_SC7_01"),
    dict(name="crt_dessin_143", tier="0", kind="identity", primitives=("II",), tag="Pr", exactness="EXACT",
         nature="P^1(Z/143) = P^1(F11) x P^1(F13) (idempotents 78, 66); T-cycles give the cusp widths 1, 11, 13, 143; 84 edges, 56 triangles, genus 13.",
         example="mtft.surface.crt_dessin.dessin()", upstream=("index_168",), ref="HOPF-02 §§1–3"),
    dict(name="hodge_block_projectors", tier="1", kind="identity", primitives=("III", "V"), tag="Pr", exactness="EXACT",
         nature="Rational projectors P12 (sextic block) and P14 (complement) of T2 on H_1 by Bezout; S(H^1) = S^11 * S^13 = S^25; "
                "quartic block admits no T2-commuting quaternionic structure (real eigenspaces of dimension 2).",
         example="mtft.surface.hodge_blocks.coprime_block_projectors()", upstream=("dim_S2_11",), ref="HOPF-02 §§2, 7"),
    dict(name="stack_anomaly_polynomial", tier="2", kind="identity", primitives=("II",), tag="Pr", exactness="EXACT",
         nature="Cubic/gravity/mixed anomaly polynomials of a line-flux stack model; M1: P = r1 Q1 + r2 Q2, kernel of the primitive "
                "shift matrix K = span{phase, Y, B-L}, SNF (1,1); nu^c nu^c not integer-dressable (bare Majorana forbidden).",
         example="mtft.research.anomalies.anomaly_polynomials(...)", upstream=("X0_143",), ref="AXG-01 §3; docs/SM/WAVE_B_ENGINES.md"),
    dict(name="mode_operator_certificates", tier="2", kind="identity", primitives=("II", "V"), tag="Pr", exactness="EXACT",
         nature="Index vs cohomology on S0 twists: O(P) -> (2,1) (mirror pair), O(P+Q-R) -> (1,0) (pure); M1 family h^0 = 3 pure; "
                "elementary-scalar Bochner bound 2 pi |d|/A (= 1/4 for d = -6: the magnetic-mesh Landau value).",
         example="mtft.research.mode_operators.s0_twist_cohomology([i/sqrt13, -i/sqrt13], 1)", upstream=("al_lift_on_S0",), ref="AXG-03 §6, AXG-04 §3; KKT01/02"),
    dict(name="route2_gate_battery", tier="11", kind="standard", primitives=("II", "V"), tag="Cert", exactness="EXACT gates, OPEN physics",
         nature="Gate 4 route 2: one parent x three internal modes must pass the C3X gates (local factorization, integral lattice, "
                "Spin x Z_n, bordism, 6D chirality, background).  M1 today: 4D anomaly/lattice/flux/modes PASS; Z3, 6D lift, "
                "chirality, radius FAIL/OPEN.  Every gate returns a witness; no viable boolean.",
         example="mtft.research.pipeline.m1_gate_report()", upstream=("stack_anomaly_polynomial", "mode_operator_certificates"), ref="docs/SM/WAVE_C_GATES.md"),
    dict(name="c3x_benchmark", tier="11", kind="standard", primitives=("II",), tag="Cert", exactness="EXACT gates; families INPUT",
         nature="AXG-04 candidate SU3 x SU2 x U1_h x U1_X: I8 = (W + 9h^2)(3C + W + eta - 27h^2 - 6x^2); even unimodular Omega; "
                "Omega_7^Spin(BG) = 0 (ranks 2, 7); AdS control lambda4 = -1/R^2 - 2 rho_F/M.  Benchmark record, not the target.",
         example="mtft.research.pipeline.c3x_gate_report()", upstream=("route2_gate_battery",), ref="studies/handoff_2026-09-18_v0314_to_AXG04/06_AXG_04"),
    dict(name="cc26_normalisation", tier="11", kind="standard", primitives=("V",), tag="Cert", exactness="EXACT identity; DIAGNOSTIC numbers",
         nature="Kinetic normalisation is A = L^-1 with A N A^dag = I; the v0.30.6–0.31.1 transpose produced spurious hierarchies. "
                "Corrected M1/M2 ratios are O(1) (anarchic), confirmed by kinetic-orthonormal FEM eigenmodes to 1–3%.",
         example="mtft.surface.hym.normalisation_is_basis_invariant(...)", upstream=("X0_143",), ref="docs/SM/CC26_NORMALISATION_RETRACTION.md; KKT02"),
    dict(name="magnetic_bochner_spectrum", tier="4", kind="ensemble", primitives=("V",), tag="Cert", exactness="DIAGNOSTIC (Landau levels EXACT)",
         nature="P1 Peierls FEM for the Bochner Laplacian of O(D) in the compact metric; holomorphic sections appear as a Landau level "
                "2 pi deg/A with multiplicity h^0 (Riemann–Roch realised spectrally); M1 family tower first excitation 0.023.",
         example="mtft.surface.magnetic.m1_towers()", upstream=("genus_13",), ref="docs/SM/KKT01_MAGNETIC_TOWERS_REPORT.md"),
)
for _d in V0320_LEGEND:
    if _d["name"] not in REGISTRY:
        _reg(LegendEntry(**_d))


# ── v0.32.1 registrations ──
V0321_LEGEND = (
    dict(name="r2c01_chirality_no_go", tier="2", kind="identity", primitives=("II",), tag="Pr", exactness="EXACT (conditional on the declared class)",
         nature="M1 with one 6D Weyl field per sector: preserving the six family indices forces all family chiralities +1, while the four "
                "elementary-scalar Yukawa contractions need opposite pairs: 1024 / 16 / 64 / 0.  Vector (internal-gauge) Higgs allowed.",
         example="mtft.research.chirality.m1_scalar_higgs_no_go()", upstream=("route2_gate_battery",), ref="docs/SM/R2C01_CHIRALITY_REGISTER.md"),
    dict(name="oloid_fricke_triangle_involution", tier="0", kind="identity", primitives=("I",), tag="Pr", exactness="EXACT",
         nature="w(q) = -q/(1+q) (oloid contact parameters; Fricke involution of the elliptic family) is conjugate via n = -1/(q+2) to the "
                "triangle reflection n -> -1-n preserving T(n) = n(n+1)/2.  Shared algebra; no dynamical lift.",
         example="mtft.research.involutions.involution_checks()", upstream=("integers",), ref="docs/SM/OLOID_HODGE_RECONCILIATION.md"),
)
for _d in V0321_LEGEND:
    if _d["name"] not in REGISTRY:
        _reg(LegendEntry(**_d))


V0321B_LEGEND = (
    dict(name="vector_higgs_tachyon", tier="2", kind="identity", primitives=("V",), tag="Pr", exactness="EXACT (identity); DIAGNOSTIC (FEM)",
         nature="Internal-vector Higgs mass operator m^2 = Bochner(deg 30) - 2(2 pi|d|/A) + K; curvature terms cancel on K = -1: "
                "m^2_LLL = -2 pi |d_L|/A = -1/4, 18-fold; Yukawa = gauge coupling, y_t/g_4 = kappa s_max ~ 0.63 (0.42–0.87).",
         example="mtft.research.vector_higgs.tachyon_mass2(-6)", upstream=("r2c01_chirality_no_go", "magnetic_bochner_spectrum"), ref="docs/SM/R2C02_VECTOR_HIGGS_REGISTER.md"),
)
for _d in V0321B_LEGEND:
    if _d["name"] not in REGISTRY:
        _reg(LegendEntry(**_d))


V0321C_LEGEND = (
    dict(name="r2c03_anomaly_lift", tier="2", kind="identity", primitives=("II",), tag="Pr", exactness="EXACT",
         nature="kappa = 1 (y = g4 sqrt(A) I); p2 cancellation needs n_T - n_T' = n_grav/4 (M1 survivors 24 -> 6, 16 -> 4; no gravitino); "
                "the U(1)_L–SU(3)^3 term -f_L D3 is sourced by Q alone and irreducible: no Hom-type 6D completion of M1 preserves the families.",
         example="mtft.research.gravitational_anomaly.hom_type_obstruction()", upstream=("r2c01_chirality_no_go", "vector_higgs_tachyon"), ref="docs/SM/R2C03_ANOMALY_LIFT_REGISTER.md"),
)
for _d in V0321C_LEGEND:
    if _d["name"] not in REGISTRY:
        _reg(LegendEntry(**_d))


V0321D_LEGEND = (
    dict(name="hom_type_obstruction_theorem", tier="2", kind="identity", primitives=("II",), tag="Pr", exactness="EXACT (Hom-type content)",
         nature="Every U(1)_x paired with colour in a family sector carries an irreducible U(1)_x–SU(3)^3 term; hypercharge needs U(1)_{a,b,d}: "
                "no Hom-type unitary-stack flux model with SM bifundamental families is a consistent 6D gauge theory (CC-29 corrected).",
         example="mtft.research.gravitational_anomaly.colour_cubic_without_U1L()", upstream=("r2c03_anomaly_lift",), ref="docs/SM/CC29_R2C04_REGISTER.md"),
    dict(name="e7_three_27_families", tier="2", kind="identity", primitives=("II", "V"), tag="Pr", exactness="EXACT (index); record M3 OPEN",
         nature="E7 -> E6 x U(1): one complex 27 block with flux O(P1+P2+P3) gives three pure 27's (16+10+1 of SO(10) each); no cubic or "
                "independent quartic Casimir; gravitational anomaly needs a SUSY completion (H = 377).",
         example="mtft.research.unified_parent.e7_three_27_families()", upstream=("hom_type_obstruction_theorem", "mode_operator_certificates"), ref="docs/SM/CC29_R2C04_REGISTER.md"),
    dict(name="radion_brans_dicke", tier="5", kind="identity", primitives=("V",), tag="Pr", exactness="EXACT",
         nature="KK reduction over a curve is scalar–tensor with omega_BD = -1/2 for the area modulus: a massless radion fails Cassini; "
                "stabilisation is required.  1/g4^2 = A/g6^2: the internal area is the gauge sector's vacuum permittivity.",
         example="mtft.research.compactification.radion_brans_dicke(2)", upstream=("X0_143",), ref="docs/SM/CC29_R2C04_REGISTER.md"),
)
for _d in V0321D_LEGEND:
    if _d["name"] not in REGISTRY:
        _reg(LegendEntry(**_d))


V0321E_LEGEND = (
    dict(name="flux_block_polarisations", tier="2", kind="identity", primitives=("V",), tag="Pr", exactness="EXACT (mesh-verified)",
         nature="A gauge block of degree d has Landau levels at m^2 = +-d/24: tachyonic with |d| + 12 modes, massive with 12 - |d| + h0(O(|d| pts)). "
                "M1: 18 @ -1/4, 7 @ +1/4; M3: 15 @ -1/8, 10 @ +1/8.  Every flux-charged block recombines at M_KK; a light Higgs needs d = 0.",
         example="mtft.research.vector_higgs.block_spectrum(3)", upstream=("vector_higgs_tachyon", "e7_three_27_families"), ref="docs/SM/R2C05_POLARISATION_REGISTER.md"),
)
for _d in V0321E_LEGEND:
    if _d["name"] not in REGISTRY:
        _reg(LegendEntry(**_d))


V0321F_LEGEND = (
    dict(name="telescoping_theorem", tier="2", kind="identity", primitives=("II", "V"), tag="Pr", exactness="EXACT",
         nature="Gauge-vertex Yukawa: d_H = -(d1 + d2); chiral families of index 3 force d_H = -6, m_H^2 = -1/4, Higgs index -6 (M1's six doublet "
                "pairs); hypercharges +-1/2 forced; E7 lacks the charge -2 block.  On a curve chirality = Higgs mass: no leading-order EW hierarchy.",
         example="mtft.research.yukawa_triangle.light_higgs_no_go()", upstream=("flux_block_polarisations", "r2c01_chirality_no_go"), ref="docs/SM/R2C06_TELESCOPING_REGISTER.md"),
)
for _d in V0321F_LEGEND:
    if _d["name"] not in REGISTRY:
        _reg(LegendEntry(**_d))


V0321G_LEGEND = (
    dict(name="product_surface_decoupling", tier="2", kind="identity", primitives=("II", "V"), tag="Pr", exactness="EXACT arithmetic; record M4 OPEN",
         nature="On X0(143) x 143a1 a bundle M (x) N has index dM dN and slope dM A_E + dN A_X: the family bundle (3,-1) keeps index 3 while the "
                "Higgs block (-6,2) is slope-free at A_X = 3 A_E (36 massless modes); off the locus the EW scale is the Kaehler deviation.",
         example="mtft.research.product_surface.m4_record()", upstream=("telescoping_theorem", "e7_three_27_families"), ref="docs/SM/R2C07_PRODUCT_SURFACE_REGISTER.md"),
)
for _d in V0321G_LEGEND:
    if _d["name"] not in REGISTRY:
        _reg(LegendEntry(**_d))


V0321H_LEGEND = (
    dict(name="surface_yukawa_selection_rule", tier="2", kind="identity", primitives=("II", "V"), tag="Pr", exactness="EXACT",
         nature="On X0(143) x 143a1 a gauge-vertex Yukawa needs opposite Kuenneth parities (the (0,2)-form valued in K); curve x curve pairs are "
                "never slope-free; mixed-origin pairs (curve Q, torus u^c) give Higgs (-4,2) or (-2,4) and rank-1 mass matrices at one VEV.",
         example="mtft.research.product_surface.mixed_origin_solutions()", upstream=("product_surface_decoupling",), ref="docs/SM/R2C08_SURFACE_CHIRALITY_REGISTER.md"),
)
for _d in V0321H_LEGEND:
    if _d["name"] not in REGISTRY:
        _reg(LegendEntry(**_d))


V0321I_LEGEND = (
    dict(name="theta_torus_factor_143a1", tier="2", kind="identity", primitives=("I", "V"), tag="Pr", exactness="EXACT structure; numerics to 1e-25",
         nature="tau(143a1) = 1/2 + 1.0233i from j = -262144/1859; theta bases orthogonal, products close (classical, reproduced); torus Yukawa "
                "factors rank 2 (S1) / rank 3 (S2); u^c curve factor H^0(S0(P)) = 2 bounds the up mass rank by 2: m_u = 0 at leading order.",
         example="mtft.research.theta_torus.torus_factor(1, 2)", upstream=("surface_yukawa_selection_rule",), ref="docs/SM/R2C09_THETA_TORUS_REGISTER.md"),
)
for _d in V0321I_LEGEND:
    if _d["name"] not in REGISTRY:
        _reg(LegendEntry(**_d))

# ═══════════════════════════════════════════════════════════════
#  v0.33.0 (2026-09-23) — the theorem compendium's exact inputs and
#  corrections applied to the toolset (CC-33; D4 method note)
# ═══════════════════════════════════════════════════════════════

V0330_LEGEND = (
    dict(name="cc33_tensor_coefficient", tier="2", kind="identity", primitives=("II",), tag="Pr", exactness="EXACT",
         nature="The self-dual tensor's p2 coefficient is -7/360 (28 Weyl units; the +1/360 of R2C-03 was its p1^2 coefficient): cancelling "
                "the p2 term needs n_grav = 0 mod 28 (CC-33; supersedes r2c03_anomaly_lift's n_grav/4 rule). None of M1's ledger-preserving "
                "assignments 24/22/18/16 survives; pure-gaugino rule dim(adj) = 0 mod 28 fails for E6, E7, E8. Witnesses: the genera, 273 = 245 + 28, 1/48 = 30/1440.",
         example="mtft.research.gravitational_anomaly.tensor_coefficient_witnesses()", upstream=("r2c03_anomaly_lift",), ref="docs/SM/CC33_TENSOR_COEFFICIENT.md"),
    dict(name="x0143_gonality_bound", tier="1", kind="identity", primitives=("II", "V"), tag="Pr", exactness="EXACT",
         nature="#X0(143)(F_2) = 4 and #X0(143)(F_4) = 18 from the certified T_2 (Eichler–Shimura), matched by the supersingular count 14 + 4 cusps; "
                "a g^1_e with e <= 3 would force <= 15 points, so X0(143) is neither hyperelliptic nor trigonal (gonality >= 4) and h^0(O(D)) = 1 "
                "for every effective D of degree <= 3 (h^0(O(sum P)) = 1 proved); second route: the canonical ideal is generated by quadrics (Petri). "
                "h^0(O(2 sum P)) = 1 is proved by w13_quotient_petri.",
         example="mtft.hecke.gonality_lower_bound()", upstream=("genus_13", "X0_143"), ref="docs/SM/V0330_COMPENDIUM_NOTES.md"),
    dict(name="w13_quotient_petri", tier="1", kind="identity", primitives=("II", "V"), tag="Pr", exactness="EXACT",
         nature="The genus-6 quotient Y = X0(143)/W13 has canonical ideal generated by its 6 quadrics (cubic products rank 31, quartic 91, mod two "
                "primes and over Q): by Petri, Y is neither hyperelliptic, trigonal nor a plane quintic, so h^0(O_Y(D)) = 1 for effective deg D <= 3. "
                "Since pi^* O_Y(Q1+Q2+Q3) = O_X(2 sum P) and the anti-invariant part is fixed by x0143_gonality_bound, h^0(O_X(2 sum P)) = 1: "
                "M1's massive polarisation multiplicity 7 = 6 + 1 is exact. Closes the last open value of R2C-05.",
         example="mtft.canonical.gates.gate_petri_w13_quotient()", upstream=("x0143_gonality_bound",), ref="docs/SM/V0330_COMPENDIUM_NOTES.md"),
    dict(name="vector_higgs_kodaira_form", tier="2", kind="identity", primitives=("V", "II"), tag="Pr", exactness="EXACT",
         nature="Both polarisations of a flux block as pointwise identities for every metric: m^2 = 2 d*d - |B| (tachyonic, (0,1)-forms of L_neg) "
                "and 2 dbar*dbar + |B| (massive); the Gaussian curvature cancels against the curvature of Lambda^{0,1}. Checked in closed form on "
                "sphere (Brandt–Neri–Coleman), flat torus (Nielsen–Olesen) and genus 13; the R2C-02 formula is restricted to d < 0 (CC-30).",
         example="mtft.research.vector_higgs.kodaira_forms(-6)", upstream=("vector_higgs_tachyon", "flux_block_polarisations"), ref="docs/SM/V0330_COMPENDIUM_NOTES.md"),
    dict(name="surface_higgs_slope_level", tier="2", kind="identity", primitives=("V", "II"), tag="Pr", exactness="EXACT",
         nature="On X0(143) x 143a1 with the product connection the lowest Higgs level is 2 pi mu(L_H)/(A_X A_E): massless exactly on the slope-free "
                "locus (A_X = 2 A_E for S1, A_E/2 for S2), tachyonic for mu < 0 — R2C-07's 'electroweak scale = Kaehler deviation' with a proof.",
         example="mtft.research.product_surface.higgs_slope_mass((-4, 2), (1, 0))", upstream=("product_surface_decoupling", "vector_higgs_kodaira_form"), ref="docs/SM/V0330_COMPENDIUM_NOTES.md"),
    dict(name="up_mass_rank_kunneth", tier="2", kind="identity", primitives=("V", "IV"), tag="Pr", exactness="EXACT",
         nature="rank M <= min(3, 2 * kunneth_rank(v)) for the leading-order up mass matrix (u^c curve factor h^0(S0(P)) = 2): unconditional rank <= 2 "
                "in S2 (curve Higgs factor one-dimensional), while in S1 a Kuenneth-rank-two VEV reaches rank 3; qualifies theta_torus_factor_143a1's "
                "'m_u = 0 at leading order' to Kuenneth-rank-one VEVs in S1.",
         example="mtft.research.theta_torus.up_mass_rank_examples()", upstream=("theta_torus_factor_143a1",), ref="docs/SM/V0330_COMPENDIUM_NOTES.md"),
    dict(name="theta_torus_closed_form", tier="2", kind="identity", primitives=("I", "V"), tag="Cert", exactness="CERTIFIED (two routes, 1e-25)",
         nature="Torus factor B_{j,b} = c_j(b) (2k/((k+1) Im tau))^(1/4) from the theta multiplication formula and the closed-form norms (Im tau/2k)^(1/2); "
                "agrees entrywise with the quadrature route to 1e-25; tau from the q-series of E4^3/Delta agrees with kleinj to 1e-26. Singular values "
                "S1 (1.10302625437, 0.859234662985), S2 (1.12362454225, 0.978985971006, 0.843100702144).",
         example="mtft.research.theta_torus.torus_factor_closed_form(1, 2)", upstream=("theta_torus_factor_143a1",), ref="docs/SM/V0330_COMPENDIUM_NOTES.md"),
    dict(name="surface_block_census", tier="2", kind="identity", primitives=("V", "II"), tag="Pr", exactness="EXACT (ground x Landau products)",
         nature="Every gauge block of a split background on X0(143) x 143a1 has an X-leg and an E-leg; V.2/V.3 on the leg factor and the scalar "
                "Landau level on the other give exact ground levels (units 2 pi/A_E, x = A_E/A_X) with Kuenneth multiplicities, plus the exact "
                "flat-torus ladders. S2 at r = 1/2: 279 negative exact-product directions (Morse index >= 279), 90 of them harmonic — the "
                "coupled-relaxation study's numbers — and 4 + 56 massless Higgs coefficients per component; S1 at r = 2: 99 / 9. No split "
                "background is polystable at any r (three summand slopes never coincide); critical ratios 1/3, 1/2, 3 (S2) and 1/3, 2, 3 (S1).",
         example="mtft.research.product_surface.block_census(1/2, 'S2')", upstream=("surface_higgs_slope_level", "vector_higgs_kodaira_form"), ref="docs/SM/V0330_COMPENDIUM_NOTES.md"),
    dict(name="lie_closure_svd_gate", tier="3", kind="definition", primitives=("III",), tag="Cert", exactness="CERTIFIED (method note)",
         nature="Lie closure by singular-value rank with a spectral-gap gate (close_lie_svd): no small residual is ever normalised; the D4 closure reads "
                "[3, 6, 17, 28, 28] with structure residual 8e-12 and a gap above 1e9 in every round, where the greedy gate sat inside its ambiguity window "
                "on one platform. Method change, not a change of result.",
         example="mtft.liealg.close_lie_svd", upstream=("X0_143",), ref="tests/test_v0230.py"),
)
for _d in V0330_LEGEND:
    if _d["name"] not in REGISTRY:
        _reg(LegendEntry(**_d))

# ═══════════════════════════════════════════════════════════════
#  PV-01 (2026-09-29): parent actions and vacua
# ═══════════════════════════════════════════════════════════════

PV01_LEGEND = (
    dict(name="anomaly_8d_ten_form", tier="2", kind="identity", primitives=("III",), tag="Pr", exactness="EXACT",
         nature="Ten-form anomaly of chiral 8D content by lambda-ring rules on the Chern character: tr_{Lambda^2} F^5 = (N - 16) tr F^5 + 5 tr F tr F^4 "
                "+ 10 tr F^2 tr F^3, Sym^2 with N + 16, adjoint zero. SU(N >= 5): the quintic vanishes iff n_F + (N - 16) n_A + (N + 16) n_S = 0 and the "
                "remainder is s_3 X_4 (one Green-Schwarz 2-form; the cubic Casimir that obstructs 6D is the 8D GS factor); U(N) needs an axion too. "
                "No exact cancellation without GS. No pure gravitational anomaly in 8D.",
         example="mtft.research.anomaly8d.sun_content_conditions(6)", upstream=("cc33_tensor_coefficient",), ref="docs/SM/PV01_PARENT_VACUUM_REGISTER.md"),
    dict(name="b1_split_stack_search", tier="2", kind="identity", primitives=("V", "III"), tag="Cert", exactness="EXACT (finite scan, box 3 / box 4)",
         nature="Split-stack parity lemma (L_i^2 blocks even; only L_i^{+-1} and L_i L_j odd) and the exact search over Lambda^2(N) + (16 - N) N: k = 1, 2 "
                "singlet stacks give no Standard Model; U(8) with three singlet stacks gives exactly three families (60 assignments in box 3, 156 in box 4) "
                "with a rational hypercharge, yet never a Yukawa, a slope-free Higgs and a colour-matched slope at one ratio (r_H = 2 vs r_c = 5/2 at best).",
         example="mtft.research.anomaly8d.b1_trilemma(mtft.research.anomaly8d.b1_scan(3, 3))", upstream=("anomaly_8d_ten_form", "surface_block_census"), ref="docs/SM/PV01_PARENT_VACUUM_REGISTER.md"),
    dict(name="flux_energy_landscape", tier="2", kind="identity", primitives=("V", "I"), tag="Pr", exactness="EXACT",
         nature="int |F|^2 = 4 pi^2 (a^2/r + b^2 r) per line bundle (AM >= GM floor 8 pi^2 |ab| at r = |a/b|); split background E = 4 pi^2 (A/r + B r), "
                "r* = sqrt(A/B), Cauchy-Schwarz excess over the floor; HYM floor [Delta + A_1^2/r + B_1^2 r]/N. S1 and S2 share (A, B) = (19, 11); floors 32/3 "
                "at r = 1 and r = 7; Einstein frame: flux Vol^-2, curvature r^-1/2 Vol^-3/2, no volume stationary point, shape stabilised at fixed volume.",
         example="mtft.research.vacuum_energy.landscape_report('S2')", upstream=("surface_block_census",), ref="docs/SM/PV01_PARENT_VACUUM_REGISTER.md"),
    dict(name="parent_ledger_gates", tier="3", kind="engine", primitives=("III", "V"), tag="Df", exactness="EXACT (verdicts) / OPEN (rows the data do not decide)",
         nature="mtft.parent: a ParentCandidate is finite data; gates() returns True/False/None with witnesses for the ledger rows 1-10 and section C; "
                "ledger_table() and `python -m mtft parent` print the scoreboard over the catalogue (three-stack S1/S2, three B1 U(8) exemplars, M3, C3X).",
         example="python -m mtft parent B1_U8_LAMBDA2_HC", upstream=("b1_split_stack_search", "flux_energy_landscape", "surface_block_census"), ref="docs/SM/PARENT_ACTION_REQUIREMENTS.md"),
)
for _d in PV01_LEGEND:
    if _d["name"] not in REGISTRY:
        _reg(LegendEntry(**_d))

PV02_LEGEND = (
    dict(name="blowup_susy_twist", tier="2", kind="identity", primitives=("V", "II"), tag="Pr", exactness="EXACT (lattice, RR, ampleness); search EXACT in box",
         nature="Bl_p(X0(143) x 143a1): NS contains U (+) <-8> (+) <-1>, K~ = 24 f1 + E (K~^2 = -1, not spin). Supersymmetric twist: adjoint-block "
                "chirality e - 24 b, a coboundary of phi(d) = e - 24 b; exact SM needs n_A = n_B + 1 singlet stacks and >= 6 vector-like doublet pairs. "
                "Kahler class A_X f1 + A_E f2 - eps E ample iff 0 < eps < min(A_X, A_E). 116 D-flat exact-SM split backgrounds in the search box; the "
                "single-line-bundle family v = (1,0,-3) (traceless SU(8) flux, charges 0,1,-1,2,-3) is D-flat on eps = A_E/3 for every r > 1/3.",
         example="mtft.surface.blowup.report(6)", upstream=("parent_ledger_gates", "flux_energy_landscape"), ref="docs/SM/PV02_BLOWUP_SUSY_REGISTER.md"),
)
for _d in PV02_LEGEND:
    if _d["name"] not in REGISTRY:
        _reg(LegendEntry(**_d))

CC35_LEGEND = (
    dict(name="cc35_reflection_positivity", tier="2", kind="identity", primitives=("III",), tag="Pr", exactness="EXACT (lemma, first order, repair) / NUMERICAL (thresholds)",
         nature="CC-35: reflection positivity of the MTFT lattice action retracted from PROVEN to OPEN. Tr U^n is a virtual character "
                "(Tr U^2 = chi_Sym2 - chi_Lambda2), so c >= 0 does not ensure positive-definiteness for arbitrary powers and groups. "
                "SU(2), n=2 is an exception; the default tower still has negative coefficients. "
                "At kappa = 1, y = 0.18174 the Polyakov kernel has coefficients -0.0047 (SU(3) 3bar), -0.0040 (adjoint), -0.0059 (SU(2) spin 1/2): "
                "site-reflection positivity fails at strong coupling. Link reflections and the gauge-invariant sector: open. mu_N is a stiffness, not a gap. "
                "Repair: weights on chi_Sym^n (positive-definite, exact).",
         example="mtft.research.reflection_positivity.cc35_report()", upstream=("mu_stiffness", "anomaly_8d_ten_form"), ref="docs/SM/CC35_REFLECTION_POSITIVITY.md"),
)
for _d in CC35_LEGEND:
    if _d["name"] not in REGISTRY:
        _reg(LegendEntry(**_d))

CC69_LEGEND = (
    dict(name="cc69_repaired_action", tier="2", kind="identity", primitives=("III",), tag="Pr", exactness="EXACT (positivity, centre symmetry, N-ality) / NUMERICAL (sizes)",
         nature="CC-69 (2026-10-17): CC-35's character repair adopted. The programme's lattice action puts the arithmetic tower on plaquettes as "
                "(kappa/N) sum_{n>=2} a_n (d_n - Re chi_Sym^n(U)) beside the Wilson term. Its weight is a positive-type class function (every "
                "character coefficient >= 0, checked to 1e-16 for kappa <= 1000), so Osterwalder-Seiler gives link-reflection positivity, a positive "
                "transfer matrix and a strong-coupling mass gap and area law; the continuum limit with a uniform gap stays open, as for every lattice "
                "action. Plaquettes are centre-blind, so centre symmetry is restored (both Polyakov-line placements broke it: 0.066 kappa and 0.176 kappa "
                "per site on SU(3)). Sym^n has N-ality n mod N: the n-th weight couples to the centre-vortex class of its index. At kappa = 1 the tower "
                "moves u_f = c_f/c_0 by 0.8% (SU(3)) to 1.8% (SU(2)), worth Delta beta = 0.05-0.06; kappa = 9.3 for 10% at beta = 5.7; alone it gives "
                "u_f = 7e-5, O(kappa^2). y_c = 0.18174 plays no role here. The gap of the repaired action is Wilson's gap, corrected at the per-cent level.",
         example="mtft.research.repaired_action.report()", upstream=("cc35_reflection_positivity",), ref="docs/SM/CC69_REPAIRED_ACTION.md"),
)
for _d in CC69_LEGEND:
    if _d["name"] not in REGISTRY:
        _reg(LegendEntry(**_d))

# ═══════════════════════════════════════════════════════════════
#  PG-01 (2026-10-12): the weights as the energy of the primon gas
# ═══════════════════════════════════════════════════════════════

PG01_LEGEND = (
    dict(name="divisor_gas_energy", tier="0", kind="identity", primitives=("II", "III"), tag="Pr", exactness="EXACT",
         nature="w_n = sum_{d|n} log d . d^-1 = -d/dbeta sigma_{-beta}(n) at beta = 1: the energy numerator of n's divisor gas at the Hagedorn "
                "temperature (the primon gas restricted to the sub-states of n, energy log d, Boltzmann factor 1/d). The loggy laws are the gas's "
                "additivity: log(mn) = log m + log n.",
         example="mtft.divisor_gas.divisor_gas(143)", upstream=("w_n",), ref="docs/SM/PG01_ENERGY_TWO_CLOCKS.md"),
    dict(name="two_primon_energies", tier="0", kind="identity", primitives=("IV", "V"), tag="Pr", exactness="EXACT",
         nature="The marked ensemble's internal energy U_D(beta) = <log n>_D = -d log(-zeta(beta) zeta'(beta+1))/dbeta beside the unmarked gas's "
                "U = -zeta'/zeta = sum Lambda(n) n^-beta (von Mangoldt; poles at the zeros). Exactly U_D = U - zeta''(beta+1)/zeta'(beta+1): the "
                "marked energy keeps every pole of U at the zeros of zeta (residue -1) and adds poles at the zeros of zeta' shifted by one. What is "
                "RH-blind is Z_D itself (poles only at s = 1 and, double, at s = 0; it vanishes at the zeros) and the summatory function "
                "sum_{n<=x} w_n = -zeta'(2) x + O(log^2 x), whose mean adds -log^2 x/4 - (ln 2 pi) log x/2 + c0, c0 = (zeta''(0) - gamma_1)/2 "
                "— not the energy (CC-65; CC-68 "
                "removed an O(1) remainder that cannot hold, since the sum jumps by the unbounded w_n). Both partition functions have their first "
                "singularity at the Hagedorn wall beta = 1.",
         example="mtft.divisor_gas.marked_energy_decomposition(2.0)", upstream=("Z_D_closed_form", "w_n"), ref="docs/SM/PG01_ENERGY_TWO_CLOCKS.md"),
    dict(name="mean_weight_glaisher", tier="0", kind="constant", primitives=("IV",), tag="Pr", exactness="EXACT",
         nature="-zeta'(2) = (pi^2/6)(12 ln A - gamma - ln 2 pi) = 0.9375482543..., A the Glaisher–Kinkelin constant: the density of the weights, "
                "sum_{n<=x} w_n ~ -zeta'(2) x, in Glaisher's constant. The 12 multiplying ln A is -1/zeta(-1) = 2 pi^2/zeta(2), the functional "
                "equation at s = 2; the prefactor is zeta(2). The error of the density is O(log^2 x/x), with mean -log^2 x/(4x) - (ln 2 pi) log x/(2x) "
                "from the double pole of Z_D at s = 0; a sharper pointwise bound is not proved (CC-68).",
         example="mtft.divisor_gas.mean_weight_glaisher()", upstream=("mean_tano_weight",), ref="docs/SM/PG01_ENERGY_TWO_CLOCKS.md"),
    dict(name="alphabet_negative_values", tier="0", kind="identity", primitives=("IV",), tag="Pr", exactness="EXACT",
         nature="W(-k) = -zeta(-k) zeta'(1-k) = zeta(-k) (ln A_{k-1} - B_k H_{k-1}/k): the alphabet at the negative integers is Bernoulli times the log "
                "of a Bendersky–Glaisher constant — (the regularised sum of n^k) x (the regularised sum of n^{k-1} log n); the Bendersky identity is "
                "the definition of A_{k-1} rearranged, the closed forms at odd k are the functional equation for zeta'(-2m). W(-1) = -(ln 2 pi)/24 "
                "(PV-02's identity, now read), W(-2m) = 0, W(-3) = zeta(3)/(480 pi^2), W(-5) = zeta(5)/(336 pi^4); Glaisher's A itself sits at "
                "W'(-2) = (zeta(3)/4 pi^2)(1/12 - ln A).",
         example="mtft.divisor_gas.alphabet_negative_values()", upstream=("Z_D_closed_form",), ref="docs/SM/PG01_ENERGY_TWO_CLOCKS.md"),
    dict(name="clock_is_zeta_minus_one", tier="0", kind="identity", primitives=("II",), tag="Pr", exactness="EXACT",
         nature="chi(SL(2,Z)) = 1/4 + 1/6 - 1/2 = -1/12 is the rational (Wall–Serre) Euler characteristic of the amalgam Z/4 *_{Z/2} Z/6 of GF-01, "
                "equal to zeta(-1) by the K = Q case of Harder's theorem chi(SL_2(O_K)) = zeta_K(-1); eta's q^{1/24} is the zeta-regularised "
                "(1/2) sum n = zeta(-1)/2; the genus formula g - 1 = -mu chi - nu_2/4 - nu_3/3 - c/2 is orbifold Gauss–Bonnet and gives 168/12 - 2 = 12 "
                "at level 143. That |SL(2,Z)^ab| = 12 = 1/|chi| is a coincidence of size, not a map (AG-D5; CC-65).",
         example="mtft.divisor_gas.euler_characteristic_is_zeta_minus_one(143)", upstream=("N_143",), ref="docs/SM/PG01_ENERGY_TWO_CLOCKS.md"),
)
for _d in PG01_LEGEND:
    if _d["name"] not in REGISTRY:
        _reg(LegendEntry(**_d))

# ═══════════════════════════════════════════════════════════════
#  External interaction reference (source inputs, not arithmetic predictions)
# ═══════════════════════════════════════════════════════════════

_reg(LegendEntry(
    "sm_reference_inputs", "GIVENS", "definition", (), "Df", "GIVEN",
    "Pinned MadGraph SM UFO snapshot, including its input parameters, gauge and omissions. "
    "External Standard Model reference; no MTFT derivation implied.",
    ref="docs/SM/INTERACTION_ATLAS.md"))
_reg(LegendEntry(
    "sm_interaction_atlas", "2", "engine", ("III",), "Df", "DIAGNOSTIC",
    "Searchable vertex diagrams, symbolic tensors and source hashes; MTFT mapping ledger "
    "requires evidence and records numerical benchmark gates. All shipped mappings are unmapped.",
    example="python -m mtft.interactions render -o atlas-output/index.html",
    upstream=("sm_reference_inputs",), ref="docs/SM/INTERACTION_ATLAS.md"))

# ═══════════════════════════════════════════════════════════════
#  CLI
# ═══════════════════════════════════════════════════════════════

if __name__ == "__main__":
    args = sys.argv[1:]
    if not args:
        print(legend_map())
    elif args[0] == "card" and len(args) > 1:
        print(card(args[1]))
    elif args[0] == "trace" and len(args) > 1:
        print(trace(args[1]))
    elif args[0] == "status":
        print(status(args[1] if len(args) > 1 else None))
    elif args[0] == "search" and len(args) > 1:
        print(search(" ".join(args[1:])))
    else:
        print("usage: python -m mtft.legend "
              "[card NAME | trace NAME | status [TAG] | search TERM]")
