"""ZM-01: the Higgs zero mode on X₀(143) with a height on its line (mtft.surface.zero_mode; records FF-32, FF-33)."""
import numpy as np
import pytest

import mtft.modular_units as MU
import mtft.surface.zero_mode as ZM


@pytest.fixture(scope="module")
def coarse():
    return ZM.ZeroModeSolver(h=0.6, nx=3)                                       # 6,136 nodes; about 12 s


@pytest.fixture(scope="module")
def ref():
    return ZM.reference()


def test_reference_rebuilds_from_the_lab_files(ref):
    import hashlib
    import importlib.util
    import json
    from pathlib import Path
    root = Path(__file__).resolve().parents[1]
    lab = root / "studies" / "heights_2026nov" / "lab"
    if not lab.is_dir():
        pytest.skip("the studies tier is not beside the tests (an installed copy)")
    spec = importlib.util.spec_from_file_location("build_zero_mode_reference", lab.parent / "build_zero_mode_reference.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    shipped = json.loads((Path(ZM.__file__).parent / "_data" / "zero_mode_reference.json").read_text(encoding="utf-8"))
    assert mod.build(lab) == shipped
    for name, sha in shipped["sources_sha1"].items():
        assert hashlib.sha1((lab / name).read_bytes()).hexdigest() == sha


def _fourth(ref, name, A):
    return next(r for r in ref["profiles"][name]["fourth_mesh"] if r["A"] == A)


def test_mesh_area_and_the_reference_file(coarse, ref):
    m = coarse.mesh
    assert m.G == 6136 and m.liouville["residual"] < 1e-8
    assert abs(m.area / ZM.GAUSS_BONNET_AREA - 1) < 0.015                       # Gauss–Bonnet: 48π
    assert sorted(m.cusp_index) == [1, 11, 13, 143] and ZM.CUSP_OF_WIDTH[1] == "inf"
    assert set(ref["profiles"]) == {"f11_13", "rand34", "f11_family"}
    assert ref["meshes"]["fourth_mesh"]["nodes"] == 283719 and len(ref["sources_sha1"]) == 4
    for p in ref["profiles"].values():
        assert p["c"].shape == (13,) and len(p["third_mesh"]) >= 7 and len(p["fourth_mesh"]) >= 10
    assert ref["profiles"]["f11_13"]["cusp_orders"] == {"inf": 12, "0": 0, "1/11": 0, "1/13": 12}
    # the two finest meshes agree on the generic height (0.6 % up to A = 4.5) and not on the oldform above A = 2.5
    for name, A, tol in (("rand34", 2.0, 0.006), ("rand34", 4.0, 0.006), ("f11_13", 1.0, 0.012)):
        t = next(r for r in ref["profiles"][name]["third_mesh"] if r["A"] == A)
        f = _fourth(ref, name, A)
        assert abs(t["eta"] / f["eta"] - 1) < tol and abs(t["C"] / f["C"] - 1) < tol
    t = next(r for r in ref["profiles"]["f11_13"]["third_mesh"] if r["A"] == 3.0)
    assert abs(t["eta"] / _fourth(ref, "f11_13", 3.0)["eta"] - 1) > 0.03        # the recorded caveat, kept as one


def test_ff33s_height_is_the_eta_quotient(coarse, ref):
    c0 = ref["profiles"]["f11_13"]["c"]
    series = np.tensordot(c0, np.array(coarse.coefs), axes=1)                  # Σ c_k f_k as a q-series, index = power of q
    e0, a = MU.F11_13.q_expansion(388)
    want = np.zeros(401)
    want[13:13 + len(a)] = a                                                    # η(13τ)²η(143τ)² = q¹³ − 2q²⁶ − q³⁹ + …
    assert e0 == 13 and abs(series[13]) > 1e3                                   # not vacuous: the recorded c has unit path e-folds
    assert np.max(np.abs(series[:401] / series[13] - want)) < 1e-9
    assert coarse.cusp_orders(c0) == {"inf": 12, "0": 0, "1/11": 0, "1/13": 12}
    assert coarse.zeros(c0) == {"zeros": [], "expected": 0, "complete": True, "cusp_widths": (1, 11)}
    assert abs(coarse.path_efolds(c0) - 1) < 1e-9


def test_generic_height_limit_pins_and_convergence(coarse, ref):
    c = ref["profiles"]["rand34"]["c"]
    info = coarse.zeros(c)
    assert info["complete"] and info["expected"] == 24 and info["cusp_widths"] == ()
    assert all(z["residual"] < 1e-6 for z in info["zeros"])
    flat = coarse.solve(c, 0.01)                                                # no height: the constant
    assert abs(flat["eta"] - 1) < 2e-3 and abs(flat["C"] - 1) < 2e-3 and abs(flat["E_over_area"] - 1) < 2e-3
    r = coarse.solve(c, 2.0)
    assert r["n_zeros"] == 24 and r["capped"] == 0 and r["cusp_extended"] == []
    assert r["eta"] == pytest.approx(5.933844407292697, rel=1e-6)              # found on this mesh, 28 November 2026
    assert r["C"] == pytest.approx(0.23487804736051415, rel=1e-6)
    f = _fourth(ref, "rand34", 2.0)                                             # 283,719 nodes: 6.0905 and 0.2370
    assert abs(r["eta"] / f["eta"] - 1) < 0.035 and abs(r["C"] / f["C"] - 1) < 0.035
    rows = coarse.table(c, [1.0, 2.0])
    assert rows[1]["eta"] == r["eta"] and rows[0]["eta"] < rows[1]["eta"] and rows[0]["C"] > rows[1]["C"]
    # the Higgs is not the constant any more: it has left the cusp at 0 for the zeros of the height
    assert abs(r["cusps"][143]["phi"]) < 0.5 < abs(r["cusps"][1]["phi"])


def test_cusp_extension_puts_the_higgs_on_the_cusps_where_the_height_vanishes(coarse, ref):
    r = coarse.solve(ref["profiles"]["f11_13"]["c"], 1.0)
    assert r["n_zeros"] == 0 and r["cusp_extended"] == [1, 11] and r["capped"] > 0
    assert abs(abs(r["cusps"][1]["phi"]) - 1) < 1e-12 and abs(abs(r["cusps"][11]["phi"]) - 1) < 1e-12
    assert abs(r["cusps"][13]["phi"]) < 0.01 and abs(r["cusps"][143]["phi"]) < 0.01
    # the caveat, gated as a caveat: on a mesh this coarse the oldform's lever is far from the fine meshes' 1.8152
    assert abs(r["eta"] / _fourth(ref, "f11_13", 1.0)["eta"] - 1) > 0.1


def test_error_paths(coarse, ref):
    c = ref["profiles"]["rand34"]["c"]
    zs = coarse.zeros(c)["zeros"]
    with pytest.raises(ValueError):
        coarse.solve(c, 2.0, zeros=zs[:-1])                                     # a zero short
    with pytest.raises(ValueError):
        ZM.Height(coarse.mesh, coarse.FQ, c, 1.0, 0.0)
    with pytest.raises(ValueError):
        coarse.mesh.horocycle_ids(7)
    H = ZM.Height(coarse.mesh, coarse.FQ, c, 1.0, coarse.path_efolds(c))
    with pytest.raises(ValueError):
        ZM.solve(coarse.mesh, H, [], coarse.probes)                             # nothing pins φ
    with pytest.raises(ValueError):
        ZM.solve(coarse.mesh, H, zs, ZM.Probes(coarse.mesh, points=[("elsewhere", ZM.P2)], cusp_widths=(1,)))
    with pytest.raises(ValueError):
        ZM.solve(coarse.mesh, H, zs, ZM.Probes(coarse.mesh, points=[("P2", ZM.P2)], cusp_widths=(143,)))


@pytest.mark.slow
def test_w143_gate_and_the_port_on_a_finer_mesh(ref):
    S = ZM.ZeroModeSolver(h=0.35, nx=5)                                         # 15,475 nodes
    assert abs(S.mesh.area / ZM.GAUSS_BONNET_AREA - 1) < 0.015
    r = S.solve(ref["profiles"]["rand34"]["c"], 2.0)
    assert r["eta"] == pytest.approx(5.899158864362379, rel=1e-8)              # the lab's library on this mesh
    assert r["C"] == pytest.approx(0.24148840109000244, rel=1e-8)
    # a height that is one Atkin–Lehner eigenform: |φ| is the same at all four cusps
    done = 0
    for i in (1, 3, 4):
        e = np.zeros(13, complex)
        e[i] = 1.0
        assert tuple(int(x) for x in S.labels[i]) == (1, -1) and sum(S.cusp_orders(e).values()) == 0
        assert S.zeros(e)["complete"]
        v = [abs(x["phi"]) for x in S.solve(e, 1.0)["cusps"].values()]
        assert len(v) == 4 and max(v) / min(v) - 1 < 0.02                       # found: 0.85 %, 0.58 %, 1.5 %
        done += 1
    assert done == 3
    # a height that is not an eigenform does not have that symmetry
    v = [abs(x["phi"]) for x in r["cusps"].values()]
    assert max(v) / min(v) > 2


@pytest.mark.slow
def test_registered_mesh_against_the_frozen_tables(ref):
    S = ZM.ZeroModeSolver(h=0.2, nx=8)                                          # 39,484 nodes; about 70 s
    assert S.mesh.G == 39484 and abs(S.mesh.area / ZM.GAUSS_BONNET_AREA - 1) < 0.005
    for A in (2.0, 4.0):                                                        # the generic height: within 3 %
        r, f = S.solve(ref["profiles"]["rand34"]["c"], A), _fourth(ref, "rand34", A)
        assert abs(r["eta"] / f["eta"] - 1) < 0.03 and abs(r["C"] / f["C"] - 1) < 0.03
    # the height that vanishes at two cusps: this mesh is not enough (found: −6 %, −27 %, −49 % in the lever)
    off = []
    for A in (1.0, 2.0, 3.0):
        r, f = S.solve(ref["profiles"]["f11_13"]["c"], A), _fourth(ref, "f11_13", A)
        off.append(r["eta"] / f["eta"] - 1)
    assert -0.10 < off[0] < -0.03 and -0.35 < off[1] < -0.2 and off[2] < -0.4
