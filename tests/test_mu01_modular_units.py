"""MU-01: η-quotients, charges at the cusps and the cuspidal group by a third route (mtft.modular_units)."""
import random
from fractions import Fraction as Fr

import pytest

import mtft.cuspidal as CU
import mtft.levels as LV
import mtft.modular_units as MU
from mtft.lines import rademacher as R

# ── the units of the records ────────────────────────────────────────────────────────────────────────────────────────

def test_v_is_a_unit_with_charges_six_six_minus_six_minus_six():
    v = MU.V143
    L = v.ligozat()
    assert v.weight == 0 and L["sum_delta"] and L["sum_codelta"] and L["trivial_character"] and L["sums"] == (-144, 144)
    assert v.is_unit()
    assert v.divisor() == {1: 6, 11: 6, 13: -6, 143: -6}          # +6 at 0 and 1/11, −6 at 1/13 and ∞
    assert MU.U143.divisor() == {1: 5, 11: -5, 13: -5, 143: 5}    # FF-23 S4
    assert MU.U143.r == R.UNITS["phi1"]


def test_orders_measured_from_values_agree_with_ligozat():
    # second route: the modulus of η alone, no order formula.  Not vacuous: the numbers are ±6 and ±5, not zero.
    for g, want in ((MU.V143, {1: 6, 11: 6, 13: -6, 143: -6}), (MU.U143, {1: 5, 11: -5, 13: -5, 143: 5})):
        for c, o in want.items():
            assert abs(MU.numeric_order(g, c) - o) < 2e-3
    with pytest.raises(NotImplementedError):
        MU.numeric_order(MU.EtaQuotient(4, {1: 8, 4: -8}), 1)
    with pytest.raises(ValueError):
        MU.numeric_order(MU.F11, 1)


def test_two_derivations_of_the_order_at_a_cusp():
    # Ligozat's formula at the cusp N/Q against the q-order at ∞ of the Atkin–Lehner image (different code paths)
    rng = random.Random(7)
    for N in (15, 35, 105, 143, 2 * 3 * 5 * 7):
        D = MU.divisors(N)
        for _ in range(10):
            g = MU.EtaQuotient(N, {d: rng.randint(-3, 3) for d in D})
            for Q in MU.hall_divisors(N):
                image = MU.EtaQuotient(N, {MU.star(Q, d): e for d, e in g.r.items()})
                assert g.order(N // Q) == image.q_expansion(1)[0]


# ── the group ───────────────────────────────────────────────────────────────────────────────────────────────────────

def test_cuspidal_group_of_143_from_units():
    G = MU.cuspidal_group_from_units(143)
    assert G["structure"] == [10, 420] and G["order"] == 4200
    assert G["per_cusp_orders"] == {1: 420, 11: 60, 13: 70}
    assert len(G["basis"]) == 3 and all(b.is_unit() for b in G["basis"])


@pytest.mark.parametrize("N", [15, 33, 35, 105, 143])
def test_third_route_agrees_with_the_two_modular_symbol_routes(N):
    a, b = MU.cuspidal_group_from_units(N), CU.cuspidal_group(N)
    assert b["gates"]["two_route_agreement"]
    assert a["structure"] == b["structure"] and a["order"] == b["order"]
    assert a["order"] > 1                                           # not vacuous
    if N == 143:
        assert b["per_cusp_orders"] == {"[C13 - C143]": 70, "[C11 - C143]": 60, "[C1 - C143]": 420}


def test_prime_levels_give_the_numerator_of_p_minus_1_over_12():
    for p in (11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 101):
        assert MU.class_order(p, {1: 1, p: -1}) == Fr(p - 1, 12).numerator
        assert MU.cuspidal_group_from_units(p)["order"] == Fr(p - 1, 12).numerator
    assert MU.cuspidal_group_from_units(1)["order"] == 1
    assert MU.charge_table(11)["patterns"] == []                   # two cusps: no two-against-two pattern


def test_least_units_and_the_three_patterns_of_143():
    m, g = MU.least_unit(143, {1: 1, 11: 1, 13: -1, 143: -1})
    assert m == 6 and g == MU.V143
    assert MU.class_order(143, {1: 1, 11: 1, 13: -1, 143: -1}) == 6
    T = MU.charge_table(143)
    found = {tuple(t["plus"]): (t["order"], t["unit"]) for t in T["patterns"]}
    assert found[(1, 11)] == (6, MU.V143)
    assert found[(11, 13)] == (5, MU.U143 ** -1)
    assert found[(1, 13)] == (35, MU.EtaQuotient(143, {1: 6, 11: -6, 13: 6, 143: -6}))
    for t in T["patterns"]:                                         # each unit carries order × pattern
        div = t["unit"].divisor()
        assert all(div[c] == t["order"] for c in t["plus"]) and all(div[c] == -t["order"] for c in t["minus"])
    with pytest.raises(ValueError):
        MU.class_order(143, {1: 1, 11: 1})                         # charges must sum to zero
    with pytest.raises(ValueError):
        MU.class_order(143, {7: 1, 143: -1})                       # 7 is not a cusp
    with pytest.raises(NotImplementedError):
        MU.class_order(12, {1: 1, 12: -1})
    with pytest.raises(NotImplementedError):
        MU.least_unit(12, {1: 1, 12: -1})
    with pytest.raises(NotImplementedError):
        MU.cuspidal_group_from_units(12)


# ── Atkin–Lehner ────────────────────────────────────────────────────────────────────────────────────────────────────

def test_al_matrices_are_in_sl2_and_move_delta_as_claimed():
    import mpmath as mp
    for N, Q in ((143, 11), (143, 13), (143, 143), (105, 3), (105, 35), (30, 6)):
        (A, B), (C, D) = MU.wq_matrix(N, Q)
        assert A * D - B * C == Q and A % Q == 0 and D % Q == 0 and C % N == 0 and C > 0
        with mp.workdps(30):
            tau = mp.mpc("0.123", "0.456")
            for d, ((a, b), (c, e)) in MU.al_matrices(N, Q).items():
                assert a * e - b * c == 1
                z = MU.star(Q, d) * tau
                assert abs(d * (A * tau + B) / (C * tau + D) - (a * z + b) / (c * z + e)) < 1e-25
    with pytest.raises(ValueError):
        MU.wq_matrix(12, 2)                                         # 2 does not exactly divide 12


def test_the_constants_of_v_are_minus_one_minus_thirteen_and_thirteen():
    v = MU.V143
    image, c = v.atkin_lehner(11)
    assert image == v and c.as_fraction() == -1                     # W₁₁ keeps every charge
    image, c = v.atkin_lehner(13)
    assert image == v ** -1 and c.as_fraction() == -13              # W₁₃ reverses them
    image, c = v.atkin_lehner(143)
    assert image == v ** -1 and c.as_fraction() == 13               # so does the Fricke map
    for Q in (11, 13, 143):                                         # second route, 30 digits
        num, spread = MU.al_constant_numeric(v, Q)
        assert spread < 1e-25 and abs(num - v.atkin_lehner(Q)[1].as_complex()) < 1e-25


def test_at_the_fricke_home_v_squared_is_thirteen():
    # v(Wτ)·v(τ) = 13 and the home i/√143 is fixed by W₁₄₃; η is positive on the imaginary axis
    import mpmath as mp
    with mp.workdps(30):
        home = mp.mpc(0, 1 / mp.sqrt(143))
        assert abs(MU.V143.value(home) - mp.sqrt(13)) < 1e-25
        assert abs(MU.V143.log_abs(home) - mp.log(13) / 2) < 1e-25  # the same number by the other evaluation


def test_exact_and_numerical_constants_agree_on_random_units_and_forms():
    rng = random.Random(1028)
    worst, n = 0.0, 0
    for N in (15, 35, 105, 143):
        basis = MU.unit_lattice(N)
        for _ in range(3):
            g = MU.EtaQuotient(N, {})
            for b in basis:
                g = g * b ** rng.randint(-2, 2)
            if not g.r:
                g = basis[0]
            for Q in MU.hall_divisors(N)[1:]:
                num, spread = MU.al_constant_numeric(g, Q)
                worst = max(worst, float(spread), float(abs(g.atkin_lehner(Q)[1].as_complex() - num) / abs(num)))
                n += 1
    assert n >= 40 and worst < 1e-25
    # weight 2: f₁₁(13τ)|W₁₃ = f₁₁(τ)/13 and f₁₁(τ)|W₁₃ = 13 f₁₁(13τ); W₁₁ gives the eigenvalue −1 of 11a1
    image, c = MU.F11_13.atkin_lehner(13)
    assert image == MU.F11 and c.as_fraction() == Fr(1, 13)
    image, c = MU.F11.atkin_lehner(13)
    assert image == MU.F11_13 and c.as_fraction() == 13
    image, c = MU.F11.atkin_lehner(11)
    assert image == MU.F11 and c.as_fraction() == -1
    for g, Q in ((MU.F11_13, 13), (MU.F11, 11), (MU.F11, 143)):
        num, spread = MU.al_constant_numeric(g, Q)
        assert spread < 1e-25 and abs(num - g.atkin_lehner(Q)[1].as_complex()) < 1e-25
    with pytest.raises(ValueError):
        MU.EtaQuotient(143, {1: 1}).atkin_lehner(11)                # weight ½
    with pytest.raises(ValueError):
        MU.al_constant_numeric(MU.EtaQuotient(143, {1: 1}), 11)
    import mpmath as mp
    odd = MU.ALConstant(Fr(2), Fr(1, 3))
    with mp.workdps(30):
        assert odd.as_fraction() is None and abs(abs(odd.as_complex()) ** 2 - 2) < 1e-25


# ── the oldform of FF-33 ────────────────────────────────────────────────────────────────────────────────────────────

def test_the_oldform_height_has_all_its_zeros_at_two_cusps():
    f = MU.F11_13
    assert f.weight == 2 and f.is_modular()
    assert f.differential_divisor() == {1: 0, 11: 0, 13: 12, 143: 12}   # twelve at 1/13, twelve at ∞
    assert sum(f.differential_divisor().values()) == 2 * LV.genus(143) - 2 == 24   # so none inside
    assert MU.F11.differential_divisor() == {1: 12, 11: 12, 13: 0, 143: 0}
    assert MU.F11 / MU.F11_13 == MU.V143 ** 2                       # FF-34's family is f₁₁(13τ)(1 + εv²)
    e0, a = MU.F11.q_expansion(16)
    assert e0 == 1 and a[:14] == [1, -2, -1, 2, 1, 2, -2, 0, -2, -2, 1, -2, 4, 4]   # 11a1: a₂ … a₁₄
    e0, b = f.q_expansion(40)
    assert e0 == 13 and [b[13 * i] for i in range(3)] == [1, -2, -1] and all(b[j] == 0 for j in range(40) if j % 13)
    with pytest.raises(ValueError):
        MU.V143.differential_divisor()
    with pytest.raises(NotImplementedError):
        MU.EtaQuotient(27, {3: 2, 9: 2}).differential_divisor()     # the form of 27a1; 27 is not squarefree


def test_x0_of_11q_has_genus_q():
    for q in (2, 3, 5, 7, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97):
        assert LV.genus(11 * q) == q


# ── the class itself ────────────────────────────────────────────────────────────────────────────────────────────────

def test_algebra_expansions_and_error_paths():
    v, u = MU.V143, MU.U143
    assert (v * u).r == {1: 2, 13: -2} and (v / u).r == {11: 2, 143: -2} and (v ** 0).r == {}
    assert hash(v) == hash(MU.EtaQuotient(143, {143: -1, 13: -1, 11: 1, 1: 1, }))
    assert "143" in repr(v) and v != u
    e0, a = MU.EtaQuotient(1, {1: 24}).q_expansion(6)               # Δ = q − 24q² + 252q³ − 1472q⁴ + 4830q⁵ − 6048q⁶
    assert e0 == 1 and a == [1, -24, 252, -1472, 4830, -6048]
    e0, a = MU.EtaQuotient(1, {1: -1}).q_expansion(8)               # 1/η: the partition numbers
    assert e0 == Fr(-1, 24) and a == [1, 1, 2, 3, 5, 7, 11, 15]
    import mpmath as mp
    with mp.workdps(30):                                            # pinned: the package leaves mpmath's precision global
        tau = mp.mpc("0.2", "0.7")
        assert abs(mp.log(abs(v.value(tau))) - v.log_abs(tau)) < 1e-25   # the two evaluations agree where both converge
    assert MU.divisors(12) == [1, 2, 3, 4, 6, 12] and MU.hall_divisors(12) == [1, 3, 4, 12]
    assert MU.prime_factors(360) == {2: 3, 3: 2, 5: 1} and MU.is_squarefree(143) and not MU.is_squarefree(12)
    assert MU.EtaQuotient(4, {1: 8, 4: -8}).is_unit()
    assert not MU.EtaQuotient(143, {1: 1, 13: -1}).is_unit()        # fails the conditions mod 24
    for bad in (lambda: MU.divisors(0), lambda: MU.EtaQuotient(0, {}), lambda: MU.EtaQuotient(143, {7: 1}),
                lambda: v * MU.EtaQuotient(11, {1: 1}), lambda: v.value(-1j), lambda: v.log_abs(1.0),
                lambda: MU.EtaQuotient(143, {1: 1, 13: -1}).divisor()):
        with pytest.raises(ValueError):
            bad()
    with pytest.raises(TypeError):
        MU.EtaQuotient(143, {1: 0.5})
    with pytest.raises(TypeError):
        v ** 0.5
    with pytest.raises(NotImplementedError):
        MU.EtaQuotient(4, {1: 8, 4: -8}).divisor()
