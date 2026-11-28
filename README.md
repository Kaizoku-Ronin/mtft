# MTFT — Modular Time Field Theory

[![PyPI](https://img.shields.io/pypi/v/mtft.svg?color=blue)](https://pypi.org/project/mtft/)
[![Python 3.9+](https://img.shields.io/badge/python-3.9%2B-blue.svg)](https://www.python.org/downloads/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

MTFT is a research toolkit for arithmetic weights, modular geometry, spectral
dynamics and tests of proposed connections to physics. Its central objects are

\[
w_n=\sum_{d\mid n}\frac{\log d}{d},\qquad X_0(143),\qquad 143=11\times13.
\]

The software has grown from stiffness and phenomenology tools into an exact
arithmetic and modular-surface laboratory: Hecke operators, canonical rings,
periods and Hodge structures, spin characteristics, field dynamics, Yukawa
tensors, anomaly tests and model-selection gates. It also includes experimental
cryptography, arithmetic computation, sonification and visualization tools.

**Research status:** integer-derived formulas, numerical certificates and
physical hypotheses have different evidence requirements. MTFT does not yet
supply a validated Standard Model or a general simulator of matter. The new
interaction atlas provides external SM targets against which future MTFT
derivations can be checked. Its reference parameters are not MTFT predictions.

**Start here:** [Capability index](docs/CAPABILITIES.md) ·
[SM interaction atlas](docs/SM/INTERACTION_ATLAS.md) ·
[Research and correction registers](docs/SM/) ·
[Release history](docs/changelog/README.md) · [Examples](examples/README.md)

## Install

```bash
python -m pip install --upgrade mtft
```

For development, including changes not yet released on PyPI:

```bash
git clone https://github.com/Kaizoku-Ronin/mtft.git
cd mtft
python -m venv .venv
# Linux/macOS:
source .venv/bin/activate
# Windows PowerShell instead:
# .venv\Scripts\Activate.ps1
python -m pip install -e ".[dev,full]"
```

| Dependency set | Purpose |
|---|---|
| Base package | NumPy, SciPy, SymPy and mpmath: everything the package computes with |
| `mtft[full]` | Matplotlib, for the drawings `mtft.viz` makes when asked (`plot=True`) |
| `mtft[viz]` | Matplotlib and Plotly visualization helpers |
| `mtft[dev]` | pytest, coverage and Ruff |
| `mtft[lhc]` | uproot and Awkward for the optional ROOT/LHCb analysis bridge |
| PARI/GP, installed separately | Recompute GP-dependent modular-symbol and period data |
| MadGraph5_aMC@NLO, installed separately | Optional SM process-diagram/code generation |

The bundled SM atlas works offline with the base install. Many geometry engines
can use frozen data without PARI/GP; regenerating those records is separate work.

## Quick start

```python
import mtft
from mtft.interactions import load_catalog, select_vertices

C = mtft.X0(143)
print(C.genus)                         # 13
print(mtft.dedekind_eta(1j))
print(mtft.filtered_moment_identity(0.18174, N=3))

# Inspect the SM reference without computing an MTFT amplitude.
catalog = load_catalog()
print(len(select_vertices(catalog, sector="qcd")))  # 8 for this model

# Existing phenomenology comparison, with its own assumptions and inputs:
print(mtft.falsify.honest_report())
```

```bash
python -m mtft info
python -m mtft report
python -m mtft.legend search Hodge
python -m mtft.legend card surface_higgs_slope_level
python -m mtft.interactions render -o atlas-output/index.html
```

Open `atlas-output/index.html` in a browser. Search vertices, inspect diagrams
and symbolic tensors, filter sectors, follow related MTFT research and export
the reference or evidence ledger. The atlas contains **153 reference vertices**
from a pinned stock model and explicitly lists its omissions. It does not
represent every possible SM process diagram. See the
[atlas guide](docs/SM/INTERACTION_ATLAS.md) for evidence statuses, import limits,
scope, licenses and MadGraph integration.

A [prebuilt offline atlas](viz/sm_interaction_atlas.html) is also included:
download the HTML file and open it directly, without installing MTFT.

## What the package can do

The table groups the complete module surface by task. The
[generated module index](docs/CAPABILITIES.md) links every public module to its
source and entry points, covering both older tools and current research code.

| Work area | Capabilities and principal modules |
|---|---|
| Arithmetic foundations | Constants, divisor-log weights, filtered moments and combinatorial ancestry: `constants`, `arithmetic`, `combinatorial` |
| Modular functions and curves | SL(2,ℤ), eta/modular forms, X₀(N), newform data and X₀(143) anchors: `modular`, `modular_curve`, `forms`, `x0_143`, `levels`, `coset_reps` |
| Riemann and ensembles | Explicit formula, ζ′/Speiser diagnostics, Dirichlet curvature, Li coefficients and compressed Weil forms: `riemann`, `arithmetic_wick`, `critical_ensemble`, `weil` |
| Weight moments and information geometry | Closed-form moments, statistical metrics, curvature and stiffness landscapes: `moments`, `curvature`, `info_geometry`, `jacobian`, `tower` |
| Spectral dynamics | Marked primon gas, KMS diagnostics, internal/coupled chains, gap extraction and exceptional-point studies: `marked_gas`, `marked_gap`, `chain`, `coupled`, `ep`, `expansion`, `exception_spectrum` |
| Mellin and L-function channels | Bulk/skeleton peel, Dirichlet channels, GL(2) diagnostics and analytic benchmarks: `peel`, `lchannels`, `gl2_peel`, `hardy_ramanujan` |
| Hecke and integral arithmetic | Manin symbols, Hecke blocks, Eisenstein congruences, cuspidal torsion, codifferents and integer lattices: `hecke`, `eisenstein`, `cuspidal`, `codifferent`, `integral_lattice`, `quadratic_forms` |
| Canonical geometry | Canonical ideals, quadrics, Atkin–Lehner descent, mod-p and Petri gates: [`canonical`](src/mtft/canonical/) |
| Periods and Hodge geometry | Period matrices, symplectic frames, polarization, Bergman density, Hamiltonian channels and stability: [`periods`](src/mtft/periods/), `hodge_polarization`, `al_morphology` |
| Homology, spin and theta | Integral homology, affine spin actions, Arf parity, theta functions and finite Kakeya diagnostics: [`homology`](src/mtft/homology/), [`thetachar`](src/mtft/thetachar/), `thetafun`, `kakeya` |
| Discrete and boundary geometry | Origami/dimers, insertion calculus, boundary diagnostics and finite graph tools: [`origami`](src/mtft/origami/), [`boundary`](src/mtft/boundary/) |
| Modular-surface geometry | Manin meshes, cycle lattices, exact transport, Hodge frames, marked/oldform sectors, CRT dessins, spin circles and Hopf bookkeeping: [`surface`](src/mtft/surface/) |
| Fields on the surface | Yang–Mills partition functions, line operators, Ising models, Hamiltonian evolution, FEM Laplace/Bochner spectra, Petersson and HYM normalization: `surface.gauge`, `.ising`, `.dynamics`, `.spectral`, `.magnetic`, `.petersson`, `.hym` |
| Laplace spectrum and closed lines | Maass cusp forms of Γ₀(143) by Hejhal's method with trace-formula gates on completeness, the Ford domain, the scattering matrix and the lattice comparison with its sealed forecasts; closed geodesics with their thirty integers, crossings and linking numbers: [`maass`](src/mtft/maass/), [`lines`](src/mtft/lines/) |
| Matrix kernel and quantities | One real 2 × 2 matrix read eight ways and the lattice of physical quantities, the Modular Plane lab's kernel: [`plane`](src/mtft/plane/) |
| Knotted weak fields | The (p, q) knotted light fields and the tube round a core line, the squared hopfion's lines of force as an integrable system, a tetrad frozen into the null flow, and the gravity ledger with its negatives; weak waves on flat space, Newton's constant not derived: [`gravity`](src/mtft/gravity/) |
| Fluxes and Yukawa tensors | Spin/CM data, Riemann–Roch spaces, canonical multiplication tensors, flux scans and condensation: `surface.arithspin`, `.rrspace`, `.yukawa`, `.smflux`, `.condensation` |
| Parent-theory gates | Parent records, anomaly polynomials, charge lattices, discrete/bordism tests, tensor factorization, mode/chirality gates and compactification: [`research`](src/mtft/research/) |
| Product-surface research | Vector Higgs operators, X₀(143)×E slopes/indices, Künneth selection rules and torus theta factors: `research.vector_higgs`, `.product_surface`, `.yukawa_triangle`, `.theta_torus`, `.unified_parent`, `.involutions` |
| SM interaction reference | Pinned UFO vertices, tensor/parameter data, SVG/HTML diagrams and an evidence ledger: [`interactions`](docs/SM/INTERACTION_ATLAS.md) |
| Physics phenomenology | Particle data/embeddings, Hosotani mechanism, Koide relations, decay, dimensional bridges, cosmology/dark-sector models and comparison reports: `particles`, `hosotani`, `koide`, `decay`, `dimensional_bridge`, `cosmology`, `dark_sector`, `falsify`, `verify` |
| Lattice, algebra and materials | Lattice gauge experiments, Burning Ship models, Lie-algebra closure/SVD gates and material-property diagnostics: `lattice`, `burning_ship`, `liealg`, `tano_metric` |
| Quantum and experimental cryptography | Qudits/holonomy gates, arithmetic codes, SL(2,ℤ)-sponge experiments and Jacobian orders: `quantum`, `crypto`, `monster_hash`; research implementations, not a security certification |
| Arithmetic computation | Primitive signatures, Turing-machine decompositions, halting diagnostics and the package's exact-polynomial certificate: `arithmetic_machine`, `busy_beaver`, `jc_counterexample` |
| Provenance and usability | Epistemic metadata, constant ledgers, estimator standards, PARI runner, plots and sonification: `legend`, `ledger`, `ledger_peel`, `estimator_standards`, `gprun`, `viz`, `music` |
| Experimental data bridge | Optional ROOT-file/LHCb analysis via uproot and Awkward: `lhcb_analysis` |

The original three-ensemble route remains available:

| Assembly | Object | Tools |
|---|---|---|
| Laplace | Weighted theta sums and filtered curvature | `weighted_theta`, `filtered_moment_identity`, `peel` |
| Dirichlet | −ζ(β)ζ′(β+1) and its log curvature | `dirichlet_curvature`, `hadamard_zetaprime_check`, `marked_gas` |
| Critical | Li coefficients from log ξ | `li_criterion_report`, `critical_ensemble` |
| Weil extension | Compressed explicit-formula quadratic form | `weil` |

Finite scans and truncated tests remain diagnostics unless their documented
theorem or error bound supports a stronger conclusion.

## Read the evidence and corrections

The Legend is a curated map, with tags `Df`, `Pp`, `Pr`, `Conj`, `Heur`, `Cert`
and labels such as `EXACT`, `CERTIFIED`, `DIAGNOSTIC`, `PHENO` and `GIVEN`.
It does not yet contain a hand-written entry for every callable.

```bash
python -m mtft.legend status
python -m mtft.legend trace alpha_inverse
python -m mtft.legend trace sm_interaction_atlas
```

The atlas trace terminates at **external SM reference inputs**. Its data is
not presented as an arithmetic derivation. A passed software test verifies its
stated calculation, not an unrestricted claim of physical validity.

For the current v1.2.x research line (v1.2.0 adds the twist space of X₀(143) and its landscape, charges at the cusps, the four seats, the heights and the Higgs on the curve, the flavour floors, the forecast ledger and the RH upgrades, listed in [the v1.2.0 changelog](docs/changelog/CHANGELOG_v120.md); v1.1.0 added the Maass spectrum of Γ₀(143), the closed lines of its unit tangent bundle, the lattice comparison with its sealed forecasts, the Modular Plane's kernel and knotted weak fields, listed in [the v1.1.0 changelog](docs/changelog/CHANGELOG_v110.md); v1.0.0 shipped the matter programme, Matter-01 to GC-02 with the corrections CC-36 to CC-70, and Sphereland, listed in [the v1.0.0 changelog](docs/changelog/CHANGELOG_v100.md); the parent-action gates, the blow-up branch and CC-35 came in [v0.34.0](docs/changelog/CHANGELOG_v0340.md), and later work goes to [Unreleased](docs/changelog/UNRELEASED.md)), start with:

- [Matter programme map](docs/SM/MATTER_PUZZLE_MAP.md) and [ledger](docs/SM/MATTER_LEDGER.md):
  the pieces of the Standard-Model-building programme in dependency order, and
  every claim with its class, status, module, test and correction.
- [Compendium implementation notes](docs/SM/V0330_COMPENDIUM_NOTES.md): exact
  inputs, operator conventions, rank qualifications and independent routes.
- [CC-33 tensor coefficient correction](docs/SM/CC33_TENSOR_COEFFICIENT.md):
  the corrected six-dimensional gravitational-anomaly obstruction.
- [CC-26 normalization retraction](docs/SM/CC26_NORMALISATION_RETRACTION.md):
  an earlier Yukawa normalization claim and its corrected interpretation.
- [Wave C gates](docs/SM/WAVE_C_GATES.md),
  [chirality register](docs/SM/R2C01_CHIRALITY_REGISTER.md) and
  [product-surface register](docs/SM/R2C07_PRODUCT_SURFACE_REGISTER.md).
- New in v1.2.0, *Twists, charges at the cusps and the Higgs on the curve*:
  the twist space and its landscape in `mtft.lines` — [twists](docs/tools/ZT01_TWISTS.md), [the intersection form](docs/tools/IF01_INTERSECTION.md),
  [walls](docs/tools/WL01_WALLS.md), [the twist energy](docs/tools/TE01_TWIST_ENERGY.md) and [its eight symmetries](docs/tools/TS01_TWIST_SYMMETRIES.md) — with
  [twist costs](docs/tools/TC01_TWIST_COSTS.md) and [genus signs](docs/tools/KN01_GENUS_SIGNS.md); [charges at the cusps](docs/tools/MU01_MODULAR_UNITS.md)
  (`mtft.modular_units`) and [the four seats](docs/tools/SE01_SEATS.md) (`mtft.seats`); [heights](docs/tools/HT01_HEIGHTS.md),
  [the Higgs zero mode](docs/tools/ZM01_ZERO_MODE.md) and [the flavour floors](docs/tools/FO01_FLAVOUR_FLOORS.md); [the visibility law](docs/tools/VS01_VISIBILITY.md),
  [CC-73](docs/tools/BB01_RELABELING.md), [the forecast ledger](docs/tools/FC01_FORECASTS.md) (`mtft.forecasts`), and [CC-74 and CC-75](docs/tools/RS01_RH_STATUS.md)
  (`mtft.rh_status`): the Lean proof of RH certified on 21 November 2026 makes the package's RH-conditional statements theorems, each with a tag
  for the external proof. None of that proof is MTFT's work, and GL(2) stays conditional.
- New in v1.1.0:
  [the Maass spectrum of Γ₀(143)](docs/SM/MA01_MAASS_SPECTRUM.md) (`mtft.maass`: 41 cusp forms below R = 2 and 42 of the η-twist below R = 1.8 by
  Hejhal's method, with completeness gated by trace formulas below R = 1.959 and 1.607); [the closed lines](docs/SM/LN01_CLOSED_LINES.md) (`mtft.lines`: thirty integers for every closed
  line, their crossings and linking numbers); [H24 against the lattice](docs/SM/GB01_GLUEBALL_COMPARISON.md), a negative result, and
  [its two sealed forecasts, looked up](docs/SM/GB02_E5_SEALED_FORECASTS.md) (`mtft.maass.glueballs`); `mtft.plane`, one matrix read
  eight ways ([its record against the lab's own code](studies/plane_2026nov/README.md)); and
  [knotted weak fields](docs/gravity/KNOTTED_FIELDS.md) with [the gravity ledger](docs/gravity/GRAVITY_LEDGER.md)
  (`mtft.gravity`: weak waves on flat space; Newton's constant is not derived).

Historical results and frozen handoffs stay in `studies/`. They may contain
superseded hypotheses and release-specific scripts; their original bytes and
correction trail matter. New atlas mappings require explicit evidence.

## Visuals and long calculations

![Stiffness landscape](https://raw.githubusercontent.com/Kaizoku-Ronin/mtft/main/viz/hero_stiffness.png)

The [visualization gallery](viz/README.md) includes the stiffness navigator,
modular-surface and tiling components, arithmetic fingerprints and drawn-loop
tools. The graph-clock wavepacket animation is a model evolution on the
X₀(143) dual graph, not a simulation of experimentally established matter:

![Wavepacket on the X₀(143) graph](https://raw.githubusercontent.com/Kaizoku-Ronin/mtft/main/viz/wavepacket_X0143.gif)

[Sphereland](viz/sphereland/index.html) is the visual companion: a single
self-contained page of twenty-five instruments, from spheres and the laws of
motion through knots one dimension up and the modular torus to mass gaps.
Every panel is labelled by layer (structure, model, derived, hypothesis), and
its numbers are computed in the page or certified by the
[check scripts](viz/sphereland/checks/README.md) beside it. It lives in the
repository only, not in the sdist or the wheel.

Instrument 22, the modular flip. A torus can be filled in two ways: cap the
space circle and the world is confined and gapped; cap the time circle and it
is a fluid. The shortest cycle always caps, so the map of which filling wins
over the half-plane is the Farey tiling, with the Hawking–Page point at i and
the Fricke point of X₀(143) at i/√143:

<p align="center">
<img src="https://raw.githubusercontent.com/Kaizoku-Ronin/mtft/main/viz/sphereland/figs/i22_two_fillings.png" width="49%" alt="Instrument 22: the boundary torus and its two fillings, confined and deconfined">
<img src="https://raw.githubusercontent.com/Kaizoku-Ronin/mtft/main/viz/sphereland/figs/i22_which_filling_wins.png" width="49%" alt="Instrument 22: which filling wins, everywhere on the half-plane">
</p>

Three more, beside this release's tools: a closed geodesic of the modular
surface drawn as a knot in the complement of the trefoil (instrument 10;
`mtft.lines` works with the closed lines over Γ₀(143), their crossings and
linking numbers); the Maass cusp forms of the modular surface and their count
against Weyl's law (instrument 24; `mtft.maass` computes those of Γ₀(143)); and
Neptune and Pluto in 3:2 resonance, a torus knot (instrument 18;
`mtft.gravity` follows lines of force round nested tori):

<p align="center">
<img src="https://raw.githubusercontent.com/Kaizoku-Ronin/mtft/main/viz/sphereland/figs/i10_modular_knot.png" width="32%" alt="Instrument 10: the modular knot of A = L²R in the complement of the trefoil">
<img src="https://raw.githubusercontent.com/Kaizoku-Ronin/mtft/main/viz/sphereland/figs/i24_modular_spectrum.png" width="32%" alt="Instrument 24: Maass cusp forms of the modular surface and Weyl's law">
<img src="https://raw.githubusercontent.com/Kaizoku-Ronin/mtft/main/viz/sphereland/figs/i18_resonance_knot.png" width="32%" alt="Instrument 18: the 3:2 resonance of Neptune and Pluto as the torus knot T(3,2)">
</p>

For long PARI/GP work:

```bash
python -m mtft.gprun
```

The local browser runner locates `gp` (or the executable specified by `MTFT_GP`),
freezes the input script, stamps its hash and GP version, streams output to
disk, and records exit status. See [PARI scripts](scripts/pari/README.md) and
the [study guide](studies/README.md). Hours-long studies are separate from
routine tests; choose a study's documented parameters and preserve its logs.

## Test and maintain

```bash
# Atlas and its integration:
python -m pytest tests/test_interactions.py tests/test_tier11_and_legend.py -q
# Routine suite excluding tests marked slow (some unmarked tests still take minutes):
python -m pytest tests/ -m "not slow" -q
# The existing release gate:
python -m pytest tests/ -q
# Update or check the module index:
python scripts/build_capability_index.py
python scripts/build_capability_index.py --check
```

Optional dependencies and PARI/GP affect skips. Some research tests also use
their own opt-ins, such as `MTFT_SLOW=1` for the full theta census. Follow the
test/study's instructions rather than treating one command as every archived
experiment. No fixed test-count badge is maintained here.

Release notes are organized in [`docs/changelog/`](docs/changelog/README.md),
with a separate [unreleased record](docs/changelog/UNRELEASED.md). Publishing
uses the existing [release workflow](PUBLISHING.md); the package version,
`__init__` version and `CITATION.cff` must agree before a release.

## Citation and license

See [`CITATION.cff`](CITATION.cff) and [`LICENSE`](LICENSE) (MIT).
The external MadGraph reference retains its
[upstream license](src/mtft/interactions/_data/MADGRAPH_LICENSE.txt).


## Matter-01: electromagnetic U(1) reference

The [Matter-01 report](docs/SM/MATTER01_REPORT.md) records a massive tree-level
`e- e+ -> gamma gamma` benchmark, an independent scalar oracle, conditional
mode/gauge normalization, and a B3 vacuum audit. Electron mass and alpha are
supplied reference inputs; a physical MTFT electron and massless photon remain
OPEN. The audit also distinguishes net family indices from full cohomology.

Open the [offline U(1) lab](viz/matter01_u1_lab.html) or
[scientific overview](viz/matter01_u1_overview.png). Reproduce the focused gate:

```bash
python -m pip install -r studies/matter01/requirements.txt
python studies/matter01/run_all.py
# After installing this source checkout with pip install -e .:
python -m mtft.matter benchmark --sqrt-s-gev 0.01 --cos-theta 0.37 --output benchmark.json
python -m mtft.matter report --output qed_report.json
```

The focused gate does not substitute for the full MTFT release suite. Source,
checks, logs and derivations are in
[`studies/matter01/`](studies/matter01/).

## Matter-02: exact collinear modes and a bulk coupling

The [Matter-02 report](docs/SM/MATTER02_REPORT.md) specifies a cusp blow-up
representative and computes its actual cohomology dimensions. An exact
holomorphic lepton–Higgs coupling has rank at least three. Physical family
selection, a Higgs vacuum, normalized masses and the photon mass kernel remain
open. Both index orientations are documented explicitly.

Open [the mode lab](viz/matter02_mode_lab.html), or reproduce the focused
certificates, regressions and figures with:

```bash
python studies/matter02/run_all.py
python -m mtft.matter.collinear --output collinear_report.json
```

The standard-library cohomology and Yukawa scripts are under
`studies/matter02/`; the photon audit uses the repository's existing SymPy
dependency.

## Matter-03: a paired Higgs branch and the light-mode gate

The [Matter-03 report](docs/SM/MATTER03_REPORT.md) excludes a nonzero single
directed Higgs vacuum in the unchanged full B3 background and constructs a
paired classical branch. Its specific deformed charged complex retains 237
degree-one classes per electric-charge sign. Even an arbitrary aligned pair
in the same spaces retains at least 160; family selection requires a further
change to the construction. A Higgs scale and physical surface metrics remain
open. The new `mtft.matter.kinetics` API normalizes lower-index superpotential
tensors only with explicitly supplied Grams, direction, vev and parent factor.

Open [the offline Higgs lab](viz/matter03_higgs_lab.html) or run:

```bash
python studies/matter03/run_all.py
python -m mtft.matter.higgs_vacuum --output higgs_vacuum.json
python -m mtft.matter.charged_modes --output charged_modes.json
```

The [study guide](studies/matter03/README.md) identifies the exact conditional
proofs, finite diagnostics and focused regressions. No observed masses are
implied, and the focused gate is not the full release certification.

## The matter programme: Matter-04 to GC-02

`python -m mtft matter puzzle` (or the generated [programme map](docs/SM/MATTER_PUZZLE_MAP.md)) lines up the
ten pieces of the Standard-Model-building programme in dependency order, with their statuses, sub-puzzles,
pre-registered tests and recorded negatives. The [ledger](docs/SM/MATTER_LEDGER.md) lists every claim with its
class, status, module and test; corrections are append-only (CC-36 to CC-70; CC-69, the lattice action's repair, is a Legend entry); the latest waves are VE-01, the vacuum energy, and GC-02, the two-scale matching. The
[integration notes](docs/SM/MATTER_PROGRAMME_INTEGRATION_NOTES.md) are written for the audit, and every wave is in
[the v1.0.0 changelog](docs/changelog/CHANGELOG_v100.md), one report per wave in `docs/SM/`.

```bash
python -m mtft matter puzzle --open      # what is still open
python -m mtft matter ledger --status caveat
python -m mtft matter atlas              # PG-01's vacuum atlas, with the Wilson-line torus census
python -c "from mtft.matter import ledger, puzzle; print(ledger.check(), puzzle.check())"
```

Two offline pages draw fields on a torus: [the force on the Wilson-line torus](viz/wilson_line_torus.html)
(PG-01, section 5) and [field-line islands at the Farey rationals](viz/field_line_islands.html).
