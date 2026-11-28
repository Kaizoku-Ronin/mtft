"""Wave 16 gates (SE-01, mtft.seats): the registered forecasts G1–G17 recomputed in one run; numbers to wave16_gates.json."""
import json
import math
import pathlib
import time
from datetime import datetime
from zoneinfo import ZoneInfo

import mpmath as mp
import numpy as np

from mtft import seats as SE
from mtft.lines import symmetries as S

t0 = time.time()
out = {"started": datetime.now(ZoneInfo("America/New_York")).isoformat(timespec="seconds"), "seconds": {}}


def lap(k):
    out["seconds"][k] = round(time.time() - t0, 1)


mp.mp.dps = 30
out["G1 scattering, route 2"] = {"s = 0.7 + 3i": SE.check_scattering(mp.mpc(0.7, 3)), "s = 2.3": SE.check_scattering(2.3)}
pts = ((mp.mpc(0.1, 0.3), mp.mpf(1.3)), (mp.mpc(-0.21, 0.05), mp.mpc(2, 1)), (mp.mpc(0.4, 0.9), mp.mpc(0.5, 2.5)))
out["G2 two routes, relative"] = [[float(abs(SE.eisenstein(z, s, e) - SE.eisenstein_from_cusps(z, s, e)) / abs(SE.eisenstein(z, s, e)))
                                   for e in SE.SEATS] for z, s in pts]
lap("G1 G2")
z = mp.mpc(0.013, 0.071)
h = mp.mpf("1e-8")
g3 = {}
for e in SE.SEATS:
    a = (SE.eisenstein(z, 1 + h, e) + SE.eisenstein(z, 1 - h, e)) / 2
    k = SE.zero_energy(z, e)
    g3[SE.seat_name(e)] = {"series at 1 ± h": float(a.real), "eta products": float(k), "difference": float(abs(a - k))}
g3["(+,+) residue: h·E(1 + h) − h·(constant)"] = float(((SE.eisenstein(z, 1 + h, (1, 1)) - SE.zero_energy(z, (1, 1))) * h).real)
g3["1/(14π)"] = float(SE.residue_first_seat())
out["G3 zero energy at 0.013 + 0.071i"] = g3
out["G4 delays"] = {SE.seat_name(e): [float(SE.delay(e)), float(SE.delay_difference(e))] for e in SE.SEATS}
out["first ζ resonance (s, λ)"] = [str(v) for v in SE.zeta_resonance(1)]
lap("G3 G4")

# G5 fixed points
P = SE.fixed_points(143)
P13 = SE.fixed_points(13)
k13 = [p["key"] for p in P13]
F = S.fricke_points()
kF = {SE.point_key((143 * p["d"], -286 * p["b"], (1 + 143 * p["b"] ** 2) // p["d"])) for p in F}
out["G5"] = {"W143": [len(P), SE.fixed_point_count(143)], "W13": [len(P13), SE.fixed_point_count(13)],
             "W11": [len(SE.fixed_points(11)), SE.fixed_point_count(11)], "same keys as symmetries.fricke_points": {p["key"] for p in P} == kF,
             "W13 mirror images": [k13.index(SE.mirror_image(p)) for p in P13], "W13 under W11": [k13.index(SE.involution_image(11, p)) for p in P13],
             "W13 points": [[p["x"], p["z"], list(p["primitive form"])] for p in P13]}
lap("G5")

# G6 jets
coefs, labels = SE.cusp_forms()
worst = 0.0
for p in P:
    J = SE.jets(p["tau"], 4)
    for i, (e11, e13) in enumerate(labels):
        bad = J[i][[0, 2, 4]] if e11 * e13 == 1 else J[i][[1, 3]]
        worst = max(worst, float(np.abs(bad).max() / np.abs(J[i]).max()))
out["G6 jets: worst forbidden order, relative"] = worst
lap("G6")

# G7 Gram
G = SE.gram("periods")
from mtft.surface import frozen as FR                                            # noqa: E402  (the raw matrix, before symmetrising)
d = FR.x0143()
Q = d["period_Q"]
Pm = Q[:13] + 1j * Q[13:]
V = np.array([[float(x) for x in v] for v in SE._basis()[2]])
Graw = 0.5j * ((V @ Pm) @ np.linalg.inv(d["intersection_cycles"].astype(float)) @ (V @ Pm).conj().T)
dg = np.sqrt(np.real(np.diag(G)))
out["G7"] = {"Hermitian, relative": float(np.abs(Graw - Graw.conj().T).max() / np.abs(Graw).max()),
             "cross-seat correlation": float(max(abs(G[i, j]) / (dg[i] * dg[j]) for i in range(13) for j in range(13) if labels[i] != labels[j])),
             "least eigenvalue": float(np.linalg.eigvalsh(G).min()), "closed forms (route A, closed)": SE.closed_form_norms()}
lap("G7")

# G8–G12 shares and overlaps
VP = SE.values(np.array([p["tau"] for p in P]))
sh = [SE.shares(VP[:, k]) for k in range(20)]
out["G8 shares at the 20 Fricke points"] = [{k: v for k, v in s.items()} for s in sh]
out["G9 the cusp"] = SE.shares(SE.cusp_values(1))
V13 = SE.values(np.array([p["tau"] for p in P13]))
out["G10 the four W13 points"] = [SE.shares(V13[:, k]) for k in range(4)]
kP = [p["key"] for p in P]
img = [kP.index(SE.involution_image(11, p)) for p in P]
out["G11"] = {"W11 partners": img, "worst | |share(+,-) - share(-,+)| - correlation |":
              max(abs(abs(sh[k]["(+,−)"] - sh[k]["(−,+)"]) - SE.correlation(VP[:, k], VP[:, img[k]])) for k in range(20)),
              "at pF": SE.correlation(VP[:, 0], VP[:, img[0]])}
c0 = SE.cusp_values(1)
out["G12"] = {"cusp and home": SE.correlation(c0, VP[:, 0]) ** 2,
              "cusp inf with 0, W11 inf, W13 inf": [SE.correlation(c0, SE.cusp_values(q)) ** 2 for q in (143, 11, 13)]}
lap("G8-G12")

# G13–G15 Maass forms
pF = complex(0, 1 / math.sqrt(143))
out["G13 Maass jets at pF"] = [SE.maass_jets(fid, pF) for fid in
                               ("u.e.pp.1", "u.e.mm.1", "u.e.pm.1", "u.e.mp.1", "u.o.mp.1", "u.o.pm.1", "u.o.pp.1", "u.o.mm.1")]
even = ["u.e.mm.1", "u.e.pp.1", "u.e.pp.2", "u.e.mm.2", "u.e.mm.3", "u.e.pp.3", "u.e.mm.4", "u.e.mm.5", "u.e.mm.6", "u.e.pp.4", "u.e.mm.7"]
c2 = {fid: SE.maass_jets(fid, pF)["value"] ** 2 for fid in even}
out["G14 c^2 at pF"] = {"values": c2, "mean": float(np.mean(list(c2.values())))}
from mtft.maass import spectrum as SP                                            # noqa: E402
f = SP.form("u.e.mm.1")
k = 1 / math.sqrt(SE.maass_norm("u.e.mm.1"))
out["G15 c^2 of u.e.mm.1 at the 20 Fricke points"] = [float((k * SP.evaluate(f, p["tau"].real, p["tau"].imag)) ** 2) for p in P]
lap("G13-G15")

# G16, G17 the continuum at pF
mp.mp.dps = 20
pFm = mp.mpc(0, 1 / mp.sqrt(143))
out["G16"] = {"Fricke-odd seats at pF, s = 0.5 + 0.3i (relative to (+,+))":
              [float(abs(SE.eisenstein(pFm, mp.mpc(0.5, 0.3), e)) / abs(SE.eisenstein(pFm, mp.mpc(0.5, 0.3), (1, 1)))) for e in ((-1, 1), (1, -1))],
              "weight to R = 0.5": {SE.seat_name(e): SE.continuum_weight(pFm, 0.5, e) for e in ((1, 1), (-1, -1))},
              "weight to R = 1.0": {SE.seat_name(e): SE.continuum_weight(pFm, 1.0, e, nodes=32) for e in ((1, 1), (-1, -1))}}
lap("G16")
mp.mp.dps = 30
out["G17 Epstein at s = 2"] = SE.epstein_check()
lap("end")
out["finished"] = datetime.now(ZoneInfo("America/New_York")).isoformat(timespec="seconds")
path = pathlib.Path(__file__).with_name("wave16_gates.json")
path.write_text(json.dumps(out, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else (float(o) if isinstance(o, (np.floating,)) else str(o))))
print(json.dumps({k: out[k] for k in ("seconds", "G14 c^2 at pF", "G16", "G17 Epstein at s = 2")}, indent=1, default=str))
