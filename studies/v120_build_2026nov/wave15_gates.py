"""Wave 15 gates (TS-01, mtft.lines.symmetries): the registered forecasts S1–S10 recomputed in one run; numbers to
wave15_gates.json next to this script.  Run with PYTHONPATH pointing at the package's src."""
import json
import math
import pathlib
import time
from datetime import datetime
from zoneinfo import ZoneInfo

import numpy as np

from mtft.lines import symmetries as S
from mtft.lines import twist_energy as TE
from mtft.lines import walls as WL

t0 = time.time()
out = {"started": datetime.now(ZoneInfo("America/New_York")).isoformat(timespec="seconds"), "seconds": {}}


def lap(k):
    out["seconds"][k] = round(time.time() - t0, 1)


def pat(p):
    return "".join(str(k) for k in range(4) if (p >> k) & 1) or "-"


# S1: the census, its third route, the CP keepers
out["S1 census (dim, exactly)"] = {S.subgroup_name(H): list(v) for H, v in S.census().items()}
out["S1 third route (thetachar)"] = S.check_thetachar()
out["S1 third route (thetachar)"]["orbits by size (ours, thetachar)"] = {
    str(k): v for k, v in out["S1 third route (thetachar)"]["orbits by size (ours, thetachar)"].items()}
out["CP keepers"] = S.cp_keepers()
lap("S1")

# S2, S3: the classes of geodesics to 16
out["S2 class action"] = S.check_class_action(16.0)
lap("S2")
out["S3 classes fixed"] = S.class_census(16.0)
out["S3 pairing theorem"] = S.check_pairing_theorem(16.0)
out["FF-22 shortest single geodesic per pattern"] = {pat(p): v for p, v in S.least_geodesics_by_pattern(16.0).items()}
lap("S3")

# S4
out["S4 systole permutations"] = {S.name(g): S.systole_permutation(g) for g in range(1, 8)}

# S5: least walls per pattern, with the geodesics of a least wall for each pair
lw = S.least_walls_by_pattern(16.0)
ball = WL.wall_ball(16.0)
pairs = {}
for y, (c, lengths) in ball.items():
    if y and bin(S.systole_pattern(y)).count("1") == 2:
        p = S.systole_pattern(y)
        if c < pairs.get(p, (math.inf,))[0]:
            pairs[p] = (c, list(lengths))
out["S5"] = {"least wall by number flipped": lw["least wall by number flipped"],
             "classes by number flipped": lw["classes by number flipped"],
             "least wall per pair, with its geodesics": {pat(p): v for p, v in sorted(pairs.items())}}
lap("S5")

# S6: the pull, and the pull against hold()'s analytic gradient
out["S6 pull bound"] = S.pull_bound(230.0)
rng = np.random.default_rng(15)
zs = [29019058, 33196637] + [int(v) for v in rng.integers(1, 1 << 26, 6)]
cmp = {}
for z in zs:
    D = TE.relative_heat_trace(z)[1]
    h = TE.hold(D, 230.0)["|grad V|_hyp (analytic)"]
    cmp[str(z)] = {"pull": S.pull(z), "hold analytic": h, "relative difference": abs(S.pull(z) - h) / h}
out["S6 pull against hold"] = cmp
lap("S6")

# S7: the 20 fixed points
P = S.fricke_points()
u = S.u_signs()
out["S7"] = {"points": [{"b": p["b"], "d": p["d"], "form": list(p["form"]), "discriminant": p["discriminant"],
                         "genus sign": p["genus sign"], "class bits": p["class bits"], "sqrt13 u": [v.real, v.imag]}
                        for p, v in zip(P, u)],
             "partners": S.fricke_partners(), "partners route 2": S.check_fricke_partners(),
             "max | |sqrt13 u| - 1 |": max(abs(abs(v) - 1) for v in u),
             "sign u = genus sign": all((v.real > 0) == (p["genus sign"] > 0) for v, p in zip(u, P)),
             "partners have opposite genus": all(P[k]["genus sign"] == -P[j]["genus sign"] for k, j in enumerate(S.fricke_partners()))}
lap("S7")

# S8: the W143-fixed twists
fc = S.fibre_census()
fc["T values"] = {str(k): v for k, v in fc["T values"].items()}
out["S8 fibre census"] = fc
lap("S8")

# S9: the cheapest CP-breaking twist and its partner; the winding of u
part = sorted({S.act(g, 29019058) for g in range(8)})
out["S9"] = {str(z): S.lefschetz(z) for z in part + [33196637]}
out["S9"]["stabiliser of 29019058"] = S.subgroup_name(S.stabiliser(29019058))

# S10: the stabiliser of every twist, by tables
codes = S.stabiliser_codes()
lap("S10 tables")
c2 = S.census_from_codes(codes)
out["S10"] = {"by tables": {S.subgroup_name(H): n for H, n in c2.items()},
              "equal to the Möbius census": all(c2[H] == v[1] for H, v in S.census().items())}

# FF-25: the first vacua at r = 230
V = TE.landscape(230.0, "energy")
lap("landscape")
out["FF-25 first vacua (r = 230, energy)"] = S.vacua(V, codes, 9)
j, v = S.lowest_with_stabiliser(V, codes, (0, 3, 5, 6))
out["FF-25 lowest with stabiliser {1, W143, RW11, RW13}"] = [j, (v - np.nanmin(V)) / abs(np.nanmin(V))]
vmin = np.nanmin(V)
cost = (V - vmin) / abs(vmin)
f143 = (codes & np.uint8(1 << 3)) > 0
q = [1, 10, 50, 90, 99]
out["cost quantiles (1, 10, 50, 90, 99 %)"] = {"all twists": np.nanpercentile(cost, q).tolist(),
                                               "W143-fixed": np.nanpercentile(cost[f143], q).tolist()}
lap("end")
out["finished"] = datetime.now(ZoneInfo("America/New_York")).isoformat(timespec="seconds")
path = pathlib.Path(__file__).with_name("wave15_gates.json")
path.write_text(json.dumps(out, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o)))
print(json.dumps({k: out[k] for k in ("seconds", "S5", "S10", "FF-25 first vacua (r = 230, energy)")}, indent=1, default=str))
