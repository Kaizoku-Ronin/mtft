"""VS-01: how far Th 1's diagnostic and Li's criterion can see a zero off the line (mtft.visibility)."""
import math

import pytest

import mtft.riemann as R
import mtft.visibility as VS

# claude/rh_path/RH_Path_Assessment_20261120.md, Table A: log10(1/y*), as printed there (one decimal)
TABLE_A = {(30, 0.1): 100.3, (30, 0.25): 40.2, (30, 0.4): 25.2, (100, 0.1): 564.8, (100, 0.25): 225.8, (100, 0.4): 141.1,
           (300, 0.1): 1920.3, (300, 0.25): 768.1, (300, 0.4): 480.1, (1000, 0.1): 6686.0, (1000, 0.25): 2674.4, (1000, 0.4): 1671.5}
# the same record's numbers file: log(1/X*) by direct evaluation
DIRECT = {(30, 0.1): 229.013797, (100, 0.25): 518.159147, (300, 0.4): 1103.626539, (1000, 0.1): 15393.250972}
# Table B: the first n with λ_n < 0
TABLE_B = {(50, 0.1): 342759, (50, 0.25): 126291, (100, 0.1): 1534362, (100, 0.25): 571135, (200, 0.1): 6778303, (200, 0.25): 2542176}


def test_first_zero_coefficient_and_the_package_routine():
    first = VS.log_abs_coefficient(complex(0.5, float(VS.GAMMA_1)))
    assert abs(float(first) - (-18.43125721367503)) < 1e-10                    # the record's log|c_ρ₁|
    for g in (30, 100, 300):
        for d in (0.1, 0.25, 0.4):
            rho = complex(0.5 + d, g)
            assert abs(math.log(abs(R.zero_coefficient(rho))) - float(VS.log_abs_coefficient(rho))) < 1e-8


def test_table_a_and_the_bracket():
    for (g, d), want in TABLE_A.items():
        v = VS.visibility_depth(g, d)
        assert abs(v["log10_inv_y_direct"] - want) < 0.051                    # the table is printed to one decimal
        lo, hi = v["log_inv_X"]
        assert lo < v["direct"] < hi and 0 < hi - lo < 25                     # direct value inside a bracket that is not empty
    for (g, d), want in DIRECT.items():
        assert abs(VS.visibility_depth(g, d)["direct"] - want) < 1e-5


def test_at_the_verified_height_only_the_bracket_is_available():
    want = {0.1: 2.05e13, 0.25: 8.19e12, 0.49: 4.18e12}
    for d, w in want.items():
        v = VS.visibility_depth(VS.VERIFIED_HEIGHT, d)
        assert v["direct"] is None
        lo, hi = v["log10_inv_y"]
        assert lo < hi and abs(lo / w - 1) < 2e-3 and abs(hi / w - 1) < 2e-3
    # the leading law at that height: πγ/(2δ)
    v = VS.visibility_depth(VS.VERIFIED_HEIGHT, 0.1)
    assert abs(VS.visibility_depth_leading(VS.VERIFIED_HEIGHT, 0.1) / v["log_inv_X"][0] - 1) < 1e-10


def test_the_leading_law_at_height_1000():
    for d in (0.1, 0.25, 0.4):
        ratio = VS.visibility_depth_leading(1000, d) / VS.visibility_depth(1000, d)["direct"]
        assert 1.0 < ratio < 1.007                                             # found: 1.0060, 1.0062, 1.0064


def test_table_b_scan_and_closed_form():
    for (g, d), want in TABLE_B.items():
        assert VS.li_first_negative_scan(g, d) == want
        assert abs(VS.li_first_negative(g, d) / want - 1) < 2e-3
    n = TABLE_B[(50, 0.1)]                                                     # the sign changes exactly there
    total = VS.li_bulk([n - 1, n]) + VS.li_quadruplet_term([n - 1, n], 50, 0.1)
    assert total[0] >= 0 > total[1]
    assert VS.li_first_negative_scan(50, 0.1, cap=1000) is None
    far = VS.li_first_negative(VS.VERIFIED_HEIGHT, 0.49, dps=80)
    assert abs(far / 1.1949316418206039e27 - 1) < 1e-9


def test_error_paths():
    for g, d in ((30, 0.0), (30, 0.5), (30, -0.1), (0, 0.1), (-5, 0.1)):
        with pytest.raises(ValueError):
            VS.visibility_depth(g, d)
        with pytest.raises(ValueError):
            VS.visibility_depth_leading(g, d)
        with pytest.raises(ValueError):
            VS.li_first_negative(g, d)
    with pytest.raises(ValueError):
        VS.log_abs_coefficient_bracket(complex(0.5, 30))                       # on the line: no bracket
