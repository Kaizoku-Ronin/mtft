"""SE-01 (mtft.seats): the four seats of X₀(143).  Numbers from records FF-24 and FF-28 (MTFT Python project,
claude/experiments/); the continuum's weights at the Fricke point are the slow test."""
import math

import mpmath as mp
import numpy as np
import pytest

from mtft import seats as SE

PF = complex(0, 1 / math.sqrt(143))

FF24_C2 = {"u.e.mm.1": 1.098, "u.e.pp.1": 2.073, "u.e.pp.2": 0.413, "u.e.mm.2": 3.141, "u.e.mm.3": 0.490, "u.e.pp.3": 5.614,
           "u.e.mm.4": 7.184, "u.e.mm.5": 4.816, "u.e.mm.6": 0.3225, "u.e.pp.4": 9.724, "u.e.mm.7": 0.822}
# u.e.mm.6: FF-24 printed 0.323; the tool gives 0.32247, with the norm stable to 1e-11 in the quadrature order (wave 16 record)

FF24_JETS = {  # the lowest form of each class at p_F, mean square 1: (jet, size) in X = x/y_F, Y = (y − y_F)/y_F
    "u.e.pp.1": ("value", 1.440), "u.e.mm.1": ("value", 1.048), "u.e.pm.1": ("d/dY", 0.988), "u.e.mp.1": ("d/dY", 0.460),
    "u.o.mp.1": ("d/dX", 1.976), "u.o.pm.1": ("d/dX", 0.165), "u.o.pp.1": ("d2/dXdY", 0.603), "u.o.mm.1": ("d2/dXdY", 1.222),
}


def test_scattering_on_seat_vectors():
    with mp.workdps(30):
        for s in (mp.mpc(0.7, 3), mp.mpf(2.3)):
            assert max(SE.check_scattering(s).values()) < 1e-25
        for e in SE.SEATS:                                                  # unitary on the line, and −1 at its foot
            for r in (0.3, 2.0):
                assert abs(abs(SE.scattering(mp.mpc(0.5, r), e)) - 1) < 1e-25
            assert abs(SE.scattering(mp.mpc(0.5, 1e-15), e) + 1) < 1e-12


def test_two_routes_to_the_seat_series():
    with mp.workdps(25):
        z, s = mp.mpc(-0.21, 0.05), mp.mpc(2, 1)
        for e in SE.SEATS:
            a, b = SE.eisenstein(z, s, e), SE.eisenstein_from_cusps(z, s, e)
            assert abs(a - b) < 1e-18 * abs(a)


def test_zero_energy_members_ff24():
    with mp.workdps(30):
        z, h = mp.mpc(0.013, 0.071), mp.mpf("1e-8")
        for e, ff24 in (((-1, 1), -0.022601), ((1, -1), -0.022382), ((-1, -1), 0.141944), ((1, 1), None)):
            a = (SE.eisenstein(z, 1 + h, e) + SE.eisenstein(z, 1 - h, e)) / 2
            k = SE.zero_energy(z, e)
            assert abs(a - k) < 1e-14
            if ff24 is not None:
                assert abs(float(k) - ff24) < 5e-7
        r = (SE.eisenstein(z, 1 + h, (1, 1)) - SE.zero_energy(z, (1, 1))) * h
        assert abs(r - SE.residue_first_seat()) < 1e-12
        u = mp.eta(z) * mp.eta(143 * z) / (mp.eta(11 * z) * mp.eta(13 * z))
        assert abs(SE.zero_energy(z, (-1, -1)) + mp.log(abs(u)) / (10 * mp.pi)) < 1e-25


def test_delays_and_resonances():
    with mp.workdps(30):
        d = {e: float(SE.delay(e)) for e in SE.SEATS}
        assert [round(d[e], 2) for e in SE.SEATS] == [3.79, 6.97, 6.88, 10.06]
        for e in SE.SEATS:
            assert abs(d[e] - d[(1, 1)] - float(SE.delay_difference(e))) < 1e-12
        assert abs(SE.delay_difference((-1, -1)) - 6.263853) < 1e-6
        s, lam = SE.zeta_resonance(1)
        assert abs(s.real - 0.25) < 1e-25 and abs(lam - mp.mpc(50.1351, 3.53368)) < 1e-4
        comb = SE.comb_resonances((-1, 1), 1)
        assert abs(comb[1][1].imag - 2 * mp.pi / mp.log(11)) < 1e-25       # 2.620: ε₁₁ = −1, k = 1


def test_fixed_points_exact():
    from mtft.lines import symmetries as S
    P = SE.fixed_points(143)
    assert len(P) == 20 == SE.fixed_point_count(143)
    kF = {SE.point_key((143 * p["d"], -286 * p["b"], (1 + 143 * p["b"] ** 2) // p["d"])) for p in S.fricke_points()}
    assert {p["key"] for p in P} == kF
    P13 = SE.fixed_points(13)
    assert len(P13) == 4 == SE.fixed_point_count(13)
    keys = [p["key"] for p in P13]
    assert [keys.index(SE.mirror_image(p)) for p in P13] == [1, 0, 3, 2]       # two mirror pairs
    assert SE.fixed_points(11) == () and SE.fixed_point_count(11) == 0
    for p in P:                                                               # each key is a point: moving by Γ₀(143) keeps it
        A, B, C = p["form"]
        assert SE.point_key(SE._transform((A, B, C), ((1, 1), (0, 1)))) == p["key"]
        assert SE.point_key(SE._transform((A, B, C), ((2, 1), (143, 72)))) == p["key"]


def test_jets_parity_at_the_fricke_points():
    _, labels = SE.cusp_forms()
    for p in SE.fixed_points(143)[:6]:
        J = SE.jets(p["tau"], 4)
        for i, (e11, e13) in enumerate(labels):
            bad = J[i][[0, 2, 4]] if e11 * e13 == 1 else J[i][[1, 3]]
            assert np.abs(bad).max() < 1e-9 * np.abs(J[i]).max()


def test_gram_and_closed_forms_ff28():
    G = SE.gram()
    _, labels = SE.cusp_forms()
    assert [sum(1 for l in labels if l == e) for e in SE.SEATS] == [1, 5, 6, 1]
    d = np.sqrt(np.real(np.diag(G)))
    assert max(abs(G[i, j]) / (d[i] * d[j]) for i in range(13) for j in range(13) if labels[i] != labels[j]) < 1e-12
    c = SE.closed_form_norms()
    assert abs(c["covolume 143a1"] - 3.970917) < 1e-6 and abs(c["covolume 11a1"] - 1.851544) < 1e-6
    for k, v in (("143a1", 0.402338), ("f11 - 13 f11(13τ)", 0.938003), ("f11 + 13 f11(13τ)", 1.688405)):
        a, b = c[k]
        assert abs(a - b) < 1e-10 * b and abs(a - v) < 1e-6
    assert c["a13 of 11a1"] == 4


def test_shares_ff28():
    c = SE.shares(SE.cusp_values(1))
    assert abs(c["K"] - 12.49160) < 1e-5
    assert [round(c[SE.seat_name(e)], 4) for e in SE.SEATS] == [0.1990, 0.3604, 0.3553, 0.0853]
    assert abs(c["Fricke-even"] - 0.2843) < 1e-4
    for Q in (11, 13, 143):                                                  # the same at all four cusps
        assert abs(SE.shares(SE.cusp_values(Q))["Fricke-even"] - c["Fricke-even"]) < 1e-12
    P = SE.fixed_points(143)
    V = SE.values(np.array([p["tau"] for p in P]))
    sh = [SE.shares(V[:, k]) for k in range(20)]
    assert round(sh[0]["(−,+)"], 4) == 0.4915 and round(sh[0]["(+,−)"], 4) == 0.5085
    assert max(s["Fricke-even"] for s in sh) < 1e-15
    vals = sorted(round(s["(−,+)"], 4) for s in sh)
    assert vals == sorted([0.1804] * 4 + [0.4915] * 2 + [0.4937] * 2 + [0.4967] * 4 + [0.4976] * 4 + [0.5000] * 4)
    V13 = SE.values(np.array([p["tau"] for p in SE.fixed_points(13)]))
    for k in range(4):
        s = SE.shares(V13[:, k])
        assert round(s["(+,−)"], 4) == 0.8976 and round(s["(−,−)"], 4) == 0.1024 and s["(+,+)"] + s["(−,+)"] < 1e-15


def test_bergman_correlations_ff28():
    P = SE.fixed_points(143)
    V = SE.values(np.array([p["tau"] for p in P]))
    keys = [p["key"] for p in P]
    for k, p in enumerate(P):
        j = keys.index(SE.involution_image(11, p))
        s = SE.shares(V[:, k])
        assert abs(abs(s["(+,−)"] - s["(−,+)"]) - SE.correlation(V[:, k], V[:, j])) < 1e-12
    c0 = SE.cusp_values(1)
    assert round(SE.correlation(c0, V[:, 0]) ** 2, 3) == 0.471
    assert [round(SE.correlation(c0, SE.cusp_values(Q)) ** 2, 3) for Q in (143, 11, 13)] == [0.186, 0.012, 0.014]
    assert SE.same_point(P[3]["tau"], P[3]["tau"] + 1) and not SE.same_point(P[3]["tau"], P[4]["tau"])
    B = SE.direction(c0)
    assert abs(np.real(B.conj() @ SE.gram() @ B) - SE.kernel(c0)) < 1e-9 * SE.kernel(c0)      # ‖B_p‖² = K(p, p)


def test_maass_jets_ff24():
    for fid, (jet, size) in FF24_JETS.items():
        j = SE.maass_jets(fid, PF)
        assert abs(abs(j[jet]) - size) < 6e-4
        order = ["value", "d/dY", "d/dX"]
        for k in order[: order.index(jet)] if jet in order else order:
            assert abs(j[k]) < 1e-6 * abs(j[jet])


def test_couplings_ff24():
    for fid, c2 in FF24_C2.items():
        assert abs(SE.maass_jets(fid, PF)["value"] ** 2 - c2) < 6e-4
    from mtft.maass import spectrum as SP
    f = SP.form("u.e.mm.1")
    k = 1 / math.sqrt(SE.maass_norm("u.e.mm.1"))
    got = sorted(round(float((k * SP.evaluate(f, p["tau"].real, p["tau"].imag)) ** 2), 3) for p in SE.fixed_points(143))
    assert got == sorted([1.098, 2.959] * 2 + [0.002, 0.155, 3.499, 3.023] * 4)


def test_epstein_identity_ff24():
    with mp.workdps(30):
        for v in SE.epstein_check().values():
            assert v["relative difference"] < 1e-25


@pytest.mark.slow
def test_continuum_at_the_home_ff24():
    with mp.workdps(20):
        pF = mp.mpc(0, 1 / mp.sqrt(143))
        for e in ((-1, 1), (1, -1)):
            assert abs(SE.eisenstein(pF, mp.mpc(0.5, 0.3), e)) < 1e-18
        assert round(SE.continuum_weight(pF, 0.5, (1, 1)), 3) == 0.030
        assert round(SE.continuum_weight(pF, 0.5, (-1, -1)), 3) == 1.127
