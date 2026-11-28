"""HT-01: heights on the five stacks, the eight lines and the pair map (mtft.matter.heights; record FF-28)."""
import random

import pytest
import sympy as sp

import mtft.matter.background as BG
import mtft.matter.heights as HT
import mtft.modular_units as MU


def test_pair_map_rank_two_routes_and_kernel():
    random.seed(28)
    cases = 0
    for e in range(1, 8):
        for k in range(e + 1):
            f = [0] * k + [random.choice([-9, -7, -5, -3, -2, -1, 1, 2, 3, 5, 7, 9]) for _ in range(8)]
            M, rows, cols = HT.pair_matrix(e, f)
            rank = M.rank() if M.shape[0] and M.shape[1] else 0
            assert rank == HT.pair_rank(e, k) == ((e - k) * (e - k - 1) // 2 if e - k >= 2 else 0)
            assert len(cols) == e * (e + 1) // 2 and len(rows) == e * (e - 1) // 2
            if e <= 5:
                assert M == HT.pair_matrix_residue(e, f)
            if k == 0:                                                         # all pairs lifted; the top jets stay massless
                ker = M.nullspace() if M.shape[0] else [sp.eye(len(cols))[:, i] for i in range(len(cols))]
                top = [j for j, (a, b) in enumerate(cols) if a + b == e - 1]
                assert len(ker) == e and sorted({j for v in ker for j in range(len(cols)) if v[j] != 0}) == top
            cases += 1
    assert cases == 35
    # the value pairs each monomial with itself, and nothing else
    M, rows, cols = HT.pair_matrix(6, [1, 0, 0, 0, 0, 0])
    assert all((M[i, j] == 1) == (rows[i] == cols[j]) for i in range(len(rows)) for j in range(len(cols)))
    # a symbolic height: the first Taylor coefficient pairs degree d with degree d + 1
    f0, f1 = sp.symbols("f0 f1")
    M, rows, cols = HT.pair_matrix(3, [f0, f1])
    assert M[rows.index((1, 0)), cols.index((0, 0))] == f1 and M[rows.index((1, 0)), cols.index((1, 0))] == f0
    assert HT.pair_rank(2, 1) == 0                                             # charge 2, a height vanishing there: nothing lifted


def test_jet_vacuum_lift_form_is_ff28s():
    B = BG.PRESETS["matter04"]
    charges = {g: B.e[g][0] for g in ("4", "L", "R")}
    assert charges == HT.JET_VACUUM_CHARGES
    npairs = HT.line_pairs(charges)
    assert list(npairs.values()) == [18, 6, 9, 9, 3, 3, 30, 30]
    L = HT.lift_form(npairs)
    assert L["pairs"] == 108 and L["top_direction"] == "T'" and L["off_diagonal"] < 1e-12
    assert L["eigenvalues"] == pytest.approx([72, 42, 24, 12], abs=1e-9)
    assert L["per_direction"] == pytest.approx({"T'": 72, "T_3R": 42, "T": 24, "B-L": 12}, abs=1e-9)
    assert L["lifted_alone"] == {"T'": 108, "T_3R": 84, "T": 48, "B-L": 48}  # T′ alone lifts all; T lifts 48


def test_tp01_two_points():
    cusp = HT.lift_form(HT.line_pairs(HT.TP01_CHARGES["P1"]))
    home = HT.lift_form(HT.line_pairs(HT.TP01_CHARGES["P2"]))
    assert cusp["pairs"] == 40 and cusp["eigenvalues"] == pytest.approx([28, 16, 8, 4], abs=1e-9)
    assert home["pairs"] == 4 and home["eigenvalues"] == pytest.approx([4, 2, 0, 0], abs=1e-9)
    assert HT.line_pairs(HT.TP01_CHARGES["P2"]) == {"Q": 0, "l": 0, "d^c": 0, "u^c": 0, "e^c": 0, "nu^c": 0, "H_d": 2, "H_u": 2}


def test_four_independent_sum_rules():
    hs = {s: sp.Symbol("h_" + s) for s in HT.STACKS}
    d = HT.line_differences(hs)
    assert all(sp.simplify(r) == 0 for r in HT.sum_rule_residuals(d))
    assert sp.Matrix([[sp.diff(d[n], hs[s]) for s in HT.STACKS] for n in HT.LINES]).rank() == 4
    assert sp.Matrix([[r.get(n, 0) for n in HT.LINES] for r in HT.SUM_RULES]).rank() == 4      # four, independent
    # the consequences the record quotes, with the Higgs lines' sign as FF-28's results have it
    assert sp.simplify((d["d^c"] - d["u^c"]) - (d["e^c"] - d["nu^c"])) == 0
    assert sp.simplify((d["e^c"] - d["nu^c"]) - (d["H_d"] - d["H_u"])) == 0
    assert sp.simplify((d["e^c"] - d["nu^c"]) + (d["H_d"] - d["H_u"])) != 0                    # the plan's sign: wrong
    assert sp.simplify((d["Q"] - d["l"]) - (d["d^c"] - d["e^c"])) == 0
    # masses that do not come from heights break a rule
    masses = {n: 1.0 for n in HT.LINES}
    assert any(abs(r) > 0.5 for r in HT.sum_rule_residuals(masses))
    # NU-01's Dirac pairing is the ν^c line's difference
    assert d["nu^c"] == hs["A1"] - hs["A2"]


def test_fricke_parity_at_the_home():
    import mpmath as mp
    assert HT.taylor_orders_at_fricke_point(-1, 6) == [0, 2, 4, 6]             # odd form: a value
    assert HT.taylor_orders_at_fricke_point(+1, 6) == [1, 3, 5]                # even form: none
    with mp.workdps(30):
        home = mp.mpc(0, 1 / mp.sqrt(143))
        a, b = MU.F11.value(home), MU.F11_13.value(home)
        assert abs(a - 13 * b) / abs(a) < 1e-25                                # f₁₁(τ) − 13 f₁₁(13τ): Fricke-even, vanishes
        assert abs(abs(a + 13 * b) / abs(a) - 2) < 1e-25                       # f₁₁(τ) + 13 f₁₁(13τ): Fricke-odd, does not
    # the signs: W₁₄₃ = W₁₁W₁₃ acts on the two combinations by +1 and −1
    img13, c13 = MU.F11.atkin_lehner(13)
    img11, c11 = MU.F11.atkin_lehner(11)
    assert img13 == MU.F11_13 and c13.as_fraction() == 13 and img11 == MU.F11 and c11.as_fraction() == -1


def test_error_paths():
    with pytest.raises(ValueError):
        HT.line_differences({"c": 1, "A1": 1})
    with pytest.raises(ValueError):
        HT.sum_rule_residuals({"Q": 1})
    with pytest.raises(ValueError):
        HT.line_pairs({"4": 0, "L": 1})
    with pytest.raises(ValueError):
        HT.lift_form({"Q": 1})
    for bad in (0, -1, 2.5):
        with pytest.raises(ValueError):
            HT.pair_matrix(bad, [1, 2, 3])
        with pytest.raises(ValueError):
            HT.pair_matrix_residue(bad, [1, 2, 3])
    with pytest.raises(ValueError):
        HT.pair_matrix(5, [1])                                                 # too few Taylor coefficients
    with pytest.raises(ValueError):
        HT.pair_rank(0, 0)
    with pytest.raises(ValueError):
        HT.taylor_orders_at_fricke_point(0)
