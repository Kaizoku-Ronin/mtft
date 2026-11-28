"""FO-01 (mtft.matter.flavour_floors): the flavour floors, the Higgs lever and the split budget.  Numbers from records FF-29 to
FF-35 (MTFT Python project, claude/experiments/)."""
import math
import random
from itertools import groupby

import pytest

from mtft.matter import flavour_floors as F

C2 = 0.4711648002416495             # mtft.seats' cusp–home overlap, checked in test_overlap_from_the_seats


def test_inputs_from_the_package():
    i = F.inputs()
    assert abs(i["q_u"] - 0.003620) < 5e-7 and abs(i["q_d"] - 0.019231) < 5e-7 and abs(i["R_lep"] - 3.0920) < 5e-5
    assert i["vcb_window"] == (0.030, 0.055)


def test_level0_floors_ff30():
    i, L = F.inputs(), F.level0_floors()
    assert [round(L[k], 4) for k in ("charm", "strange", "muon")] == [0.0604, 0.1414, 0.2593]
    assert abs(L["charm"] - 0.060384) < 5e-7
    for k, q in (("charm", i["q_u"]), ("strange", i["q_d"]), ("muon", i["q_e"])):
        assert abs(F.texture(L[k], L[k])["ratio"] - q) < 1e-14
    assert [round(r[2], 4) for r in F.frontier("FF-30 exact floors")["rows"][:3]] == [0.0604, 0.1414, 0.2593]


def test_level2_small_angle_ff29():
    s = F.level2_small_angle()
    assert abs(s["floor"] - 0.43658) < 5e-6 and round(s["z"], 3) == 0.312


def test_texture_exact_forms():
    rng = random.Random(17)
    for _ in range(2000):
        a, b = rng.uniform(0, 3), rng.uniform(0, 3)
        t = F.texture(a, b)
        assert abs(t["s1"] * t["s2"] - a * b) < 1e-12 * (1 + a * b)
        assert abs(t["s1"] ** 2 + t["s2"] ** 2 - (1 + a * a + b * b)) < 1e-11 * (1 + a * a + b * b)
        assert t["s1"] ** 2 >= 1 + b * b - 1e-12 and t["s1"] ** 2 >= 1 + a * a - 1e-12          # FF-33 S1
    t = F.texture(0.02, 0.03)
    assert abs(t["theta_L"] - 0.02) < 2e-3 * 0.02 and abs(t["ratio"] - 0.0006) < 2e-3 * 0.0006    # small angles hold when small


def test_vcb_and_c():
    lo, hi = F.vcb_span(0.14, 0.09)
    for phi in (0.0, 1.0, math.pi):
        assert lo - 1e-15 <= F.vcb(0.14, 0.09, phi) <= hi + 1e-15
    assert abs(F.ub_ratio(0.02, 0.05) - math.sin(0.02) / 0.05) < 1e-15


def test_overlap_from_the_seats():
    assert abs(F.overlap_c2() - C2) < 1e-12 and round(C2, 4) == 0.4712


def test_bergman_bound_and_the_top_ff30():
    c = math.sqrt(C2)
    assert abs(F.bergman_bound(c, C2) ** 2 - 13) < 1e-12                      # the peak
    assert all(F.bergman_bound(e, C2) <= math.sqrt(13) + 1e-12 for e in (0, 0.3, 1, 3, 30))
    two = F.frontier("FF-30 two profiles, r = 230")["eta_u T0"]["levels 1, 2, 3 quarks"]
    got = [round(F.top_yukawa(two / F.T0(p), c2=C2), 2) for p in F.POINTS]
    assert got == [1.96, 2.21, 1.62, 1.90]                                    # FF-30 F3: y_t,max with two profiles
    one = [round(F.top_yukawa(0.4910 / F.T0(p), c2=C2), 2) for p in ("curved 230", "flat 230")]
    assert one == [0.19, 0.22]                                                # one profile, Level 2
    lo, hi = F.lever_for(F.bergman_bound(1.27, C2), C2)
    assert abs(hi - 1.27) < 1e-9 and lo < c < hi


def test_tan_beta_ff30():
    Cu, Cd = F.bergman_bound(1.27, C2), F.bergman_bound(33.3, C2)
    assert round(Cd, 3) == 0.080
    assert abs(F.tan_beta(Cd, Cu) - 1.91) < 0.02 * 1.91
    assert F.bt_ratio(1.87, 1.87 / 1.76) == pytest.approx(1.76)


def test_heights_and_the_split_budget_ff30_ff31():
    h = {"c": 0, "L": 0, "A2": 0, "B": 3.61, "A1": 1.805}                      # FF-30's Level-2 optimum, read as dots
    s = F.split_budget(h)
    row = F.frontier("FF-30 heights at the optimum (e-folds)")["rows"][0]
    got = [s["efolds"][k] for k in ("Q", "u^c", "d^c", "l", "nu^c", "H_u", "H_d")]
    assert all(abs(g - r) <= 0.006 for g, r in zip(got, row[1:]))
    assert s["budget holds"] and s["unit-base bounds hold"]
    assert abs(math.exp(s["A_d + A_u"]) - 37.0) < 0.1 and 33.3 / 1.27 < math.exp(s["A_d + A_u"])
    rng = random.Random(31)
    for _ in range(500):                                                      # the inequalities hold for any heights
        hh = {k: complex(rng.gauss(0, 2), rng.gauss(0, 2)) for k in ("c", "A1", "L", "B", "A2")}
        s = F.split_budget(hh, theta=rng.uniform(0, 2 * math.pi))
        assert s["budget holds"] and s["unit-base bounds hold"]


def test_lever_surplus_ff33():
    tu = [round(F.thresholds(p)["tau_u"], 2) for p in F.POINTS]
    td = [round(F.thresholds(p)["tau_d"], 2) for p in F.POINTS]
    assert tu[:3] == [0.48, 0.16, 0.87] and abs(tu[3] - 0.55) <= 0.011      # FF-33: 0.55 (T0 is frozen to three digits)
    assert td == [3.28, 2.96, 3.67, 3.35]
    assert round(F.lever_surplus(3.35, 4.18), 2) == -1.76                     # FF-32's winner fails the charm (FF-33 S2)
    assert F.two_dimensional_sigma(0.25, 4.0) == -2.0


def test_frozen_tables():
    names = F.frontier()
    assert "FF-35 R1 the top's frontier" in names and "provenance" in names and "hypotheses" in names
    rows = F.frontier("FF-35 T2 best over floors >= m")["rows"]
    for _, g in groupby(rows, key=lambda r: r[0]):
        g = list(g)
        assert all(a[2] >= b[2] for a, b in zip(g, g[1:]))                    # "best over floors ≥ m" falls with m
    r2 = F.frontier("FF-31 R2 ratio (y_t), b-tau on")["rows"]
    assert all(r2[i][j] >= r2[i + 1][j] for i in range(2) for j in range(1, 9))
    assert set(F.frontier("hypotheses")) == {"FF30-H1", "FF31-H1", "FF33-H1", "FF35-H1"}
