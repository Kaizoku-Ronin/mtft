"""TS-01 (mtft.lines.symmetries): the eight symmetries of the twists.  Numbers from records FF-21, FF-22, FF-25 and FF-26
(MTFT Python project, claude/experiments/); the slow tests recompute the classes to 16, all 2²⁶ stabilisers and a landscape."""
import numpy as np
import pytest

from mtft.lines import symmetries as S
from mtft.lines import twists as T

FF25_CENSUS = {      # subgroup (codes: bit 0 W11, bit 1 W13, bit 2 R) -> (fixed dimension, twists with exactly that stabiliser)
    (0,): (26, 62_841_856),
    (0, 3): (22, 4_182_272),
    (0, 1): (14, 12_032), (0, 2): (14, 12_032), (0, 4): (14, 12_032),
    (0, 5): (14, 12_032), (0, 6): (14, 12_032), (0, 7): (14, 12_032),
    (0, 1, 2, 3): (12, 3_968), (0, 3, 4, 7): (12, 3_968), (0, 3, 5, 6): (12, 3_968),
    (0, 1, 4, 5): (8, 128), (0, 1, 6, 7): (8, 128), (0, 2, 4, 6): (8, 128), (0, 2, 5, 7): (8, 128),
    (0, 1, 2, 3, 4, 5, 6, 7): (7, 128),
}

FF26_FORMS = {       # the reduced forms of the 20 fixed points of W143 and their genus signs (FF-26 T3)
    (1, 0, 143): 1, (3, 2, 48): 1, (3, -2, 48): 1, (9, 2, 16): 1, (9, -2, 16): 1,
    (11, 0, 13): -1, (7, 4, 21): -1, (7, -4, 21): -1, (8, 6, 19): -1, (8, -6, 19): -1,
    (1, 1, 36): 1, (3, 1, 12): 1, (3, -1, 12): 1, (4, 1, 9): 1, (4, -1, 9): 1,
    (2, 1, 18): -1, (2, -1, 18): -1, (6, 1, 6): -1, (6, 5, 7): -1, (6, -5, 7): -1,
}

FF22_FIXED = {"W11": 107, "W13": 169, "W143": 4873, "R": 205, "RW11": 113, "RW13": 123, "RW143": 203}

FF25_VACUA = [       # r = 230, energy: cost (V − V_min)/|V_min|, orbit size, stabiliser; the first eleven orbits in order.
    (0.0, 2, "{1, W11, R, RW11}"), (8.44e-6, 2, "{1, W13, RW11, RW143}"), (3.52e-4, 2, "{1, W13, R, RW13}"),
    (3.63e-4, 2, "{1, W11, RW13, RW143}"), (2.046e-3, 2, "{1, W143, RW11, RW13}"), (2.184e-3, 2, "{1, W143, RW11, RW13}"),
    (2.231e-3, 4, "{1, RW11}"), (2.241e-3, 4, "{1, R}"),
    (2.2432e-3, 2, "{1, W143, RW11, RW13}"), (2.2458e-3, 4, "{1, RW143}"),     # not in FF-25's table (wave 15 found them)
    (2.319e-3, 8, "{1}"),
]


def _par(x):
    return bin(x).count("1") & 1


def test_group_law_and_transpose():
    rng = np.random.default_rng(1)
    zs = [int(v) for v in rng.integers(1, 1 << 26, 40)]
    ys = [int(v) for v in rng.integers(1, 1 << 26, 40)]
    for z in zs:
        for g in range(8):
            assert S.act(g, S.act(g, z)) == z
            for h in range(8):
                assert S.act(g, S.act(h, z)) == S.act(S.compose(g, h), z)
    for z, y in zip(zs, ys):
        for g in range(8):
            assert _par(S.act(g, z) & y) == _par(z & S.act_on_class(g, y))      # ζ(gγ) = (ζ∘g)(γ)
    assert S.act(1, 5) == T.act("W11", 5) and S.act(4, 5) == T.act("mirror", 5)


def test_census_ff25_and_thetachar():
    c = S.census()
    assert c == FF25_CENSUS
    assert len(S.subgroups()) == 16
    assert sum(v[1] for v in c.values()) == 1 << 26
    th = S.check_thetachar()
    assert th["agree"]
    assert th["orbits by size (ours, thetachar)"][8] == (7_855_232, 7_855_232)
    assert S.cp_keepers() == 28_672                                         # 4.27e-4 of all twists (FF-25)


def test_stabilisers_of_recorded_twists():
    assert S.stabiliser(0) == tuple(range(8))
    assert S.stabiliser(29019058) == (0, 3, 5, 6)                           # FF-25's cheapest CP-breaking twist
    assert S.stabiliser_code(29019058) == 1 + 8 + 32 + 64


def test_systole_permutations():
    perms = {S.name(g): S.systole_permutation(g) for g in range(1, 8)}
    assert perms["W11"] == perms["W13"] == (1, 0, 3, 2)
    assert perms["W143"] == (0, 1, 2, 3)
    assert perms["R"] == perms["RW143"] == (3, 2, 1, 0)
    assert perms["RW11"] == perms["RW13"] == (2, 3, 0, 1)
    for k, s in enumerate(S._systoles()):
        assert S.systole_pattern(s) == 0                                     # the systoles do not meet mod 2


def test_class_action_and_pairing_to_12():
    a = S.check_class_action(12.0)
    assert a["classes"] > 1000 and a["disagreements"] == 0
    p = S.check_pairing_theorem(12.0)
    assert p["exceptions"] == 0
    for g, d in p["systoles flipped, by element"].items():
        assert d[3] == d[4] == 0
        if g != "W143":
            assert d[1] == 0


def test_fricke_points():
    P = S.fricke_points()
    assert len(P) == 20
    assert {p["form"]: p["genus sign"] for p in P} == FF26_FORMS
    assert sum(p["discriminant"] == -572 for p in P) == 10
    assert P[0]["form"] == (1, 0, 143) and P[0]["class bits"] == 0 and P[0]["d"] == 1
    part = S.fricke_partners()
    assert all(part[part[k]] == k != part[k] for k in range(20))
    assert all(P[k]["genus sign"] == -P[j]["genus sign"] for k, j in enumerate(part))
    assert S.check_fricke_partners()["agree"]
    for p, v in zip(P, S.u_signs()):
        assert abs(v - p["genus sign"]) < 1e-20


def test_lefschetz_of_recorded_twists():
    assert S.lefschetz(29019058) == {"T": 0, "curve copies (even, odd)": (6, 6), "n+ - n-": 0, "even": True,
                                     "forced half-form zero modes": 0}
    w = S.lefschetz(33196637)                                               # φ1·φB, the winding of u mod 2
    assert w["n+ - n-"] == -5 and not w["even"]
    assert S.fibre_signs(33196637) == tuple(p["genus sign"] for p in S.fricke_points())
    moved = next(z for z in range(1, 1 << 12) if S.act(3, z) != z)
    with pytest.raises(ValueError):
        S.fibre_signs(moved)
    B = S.fixed_basis(3)
    assert len(B) == 22 and all(S.act(3, b) == b for b in B)
    assert T.rank_f2(B) == 22


def test_fibre_census_ff26():
    f = S.fibre_census()
    assert f["fixed twists"] == 1 << 22
    assert f["T multiple of 4 except at O"] and f["sum s c multiple of 4"]
    assert min(f["T values"]) == -16 and max(f["T values"]) == 20
    assert f["rank of the signs"] == 18 and f["nontrivial signs"] == 19
    assert f["every sign +"] == 16
    assert f["n+ - n- range"] == (-5, 4)
    assert f["even"] == 2_101_248                                           # thetachar: W11*W13 even
    assert f["even among the Atkin-Lehner-fixed"] == (3072, 4096)
    assert f["even among the invariant"] == (96, 128)                       # thetachar: joint even
    assert f["at least one forced zero mode"] == 2_716_256 and f["five forced zero modes"] == 16


def test_pull_ff21():
    b = S.pull_bound(230.0)
    assert abs(b["one stage (a systole class)"] / 2.90143e-5 - 1) < 1e-5
    assert max(abs(x - 1) for x in b["stages equal"]) < 1e-12
    assert b["bound as a share of a stage"] < 0.00112
    re, im = b["direction of a stage (Re, Im)"]
    assert abs(re) < 1e-12 * abs(im)                                        # along Im τ: the mirror kills the Re part


def test_pull_is_hold():
    from mtft.lines import twist_energy as TE
    for z in (29019058, 33196637, 12345677):
        h = TE.hold(TE.relative_heat_trace(z)[1], 230.0)["|grad V|_hyp (analytic)"]
        assert abs(S.pull(z) / h - 1) < 1e-9


def test_lift_charges_ff26():
    L = S.LIFT_CHARGES
    assert L["phi (the Higgs)"] == ("dz∧dw", "-", "+")
    for f in ("eta (gaugino)", "psi, curve leg", "psi, torus leg", "chi"):
        assert L[f][2] in ("+i", "-i")                                      # W̃² = −1 on fermions
    for f in ("A_mu; A, torus leg", "A, curve leg", "phi (the Higgs)"):
        assert L[f][2] in ("+", "-")


@pytest.mark.slow
def test_classes_to_16_ff21_ff22():
    a = S.check_class_action(16.0)
    assert a == {"classes": 75_927, "disagreements": 0}
    assert S.class_census(16.0) == FF22_FIXED
    p = S.check_pairing_theorem(16.0)
    assert p["exceptions"] == 0
    assert p["systoles flipped, by element"]["W143"] == [1805, 2328, 740, 0, 0]
    g = S.least_geodesics_by_pattern(16.0)
    pair = {frozenset(k for k in range(4) if (q >> k) & 1): v for q, v in g.items() if bin(q).count("1") == 2}
    assert {k: v["trace"] for k, v in pair.items()} == {frozenset({1, 2}): 51, frozenset({0, 3}): 51, frozenset({0, 2}): 119,
                                                        frozenset({1, 3}): 119, frozenset({0, 1}): 273, frozenset({2, 3}): 273}
    assert pair[frozenset({0, 2})]["fixed by"] == ("RW13",)
    assert pair[frozenset({0, 1})]["fixed by"] == ("W11", "W13", "W143")
    w = S.least_walls_by_pattern(16.0)
    L = 2.633915793849633
    assert np.allclose(w["least wall by number flipped"], [L, 2 * L, 7.862881886598606, 13.130713474297874, 15.725763773197212])
    assert w["classes by number flipped"] == [50_897, 54_936, 14_384, 608, 1]
    assert abs(w["least wall per pattern"][0b0011] - 4 * L) < 1e-9           # two one-stage walls beat trace 273


@pytest.mark.slow
def test_stabiliser_tables_equal_census():
    c = S.census_from_codes(S.stabiliser_codes())
    assert all(c[H] == v[1] for H, v in FF25_CENSUS.items())


@pytest.mark.slow
def test_first_vacua_ff25():
    from mtft.lines import twist_energy as TE
    V = TE.landscape(230.0, "energy")
    codes = S.stabiliser_codes()
    got = S.vacua(V, codes, 11)
    for g, (cost, orbit, stab) in zip(got, FF25_VACUA):
        assert (g["orbit"], g["stabiliser"]) == (orbit, stab)
        assert abs(g["cost"] - cost) <= 5e-3 * cost + 1e-12
    assert S.lowest_with_stabiliser(V, codes, (0, 3, 5, 6))[0] in {S.act(g, 29019058) for g in range(8)}
