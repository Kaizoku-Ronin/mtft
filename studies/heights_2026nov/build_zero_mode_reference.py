"""Cut src/mtft/surface/_data/zero_mode_reference.json from the records' number files (FF-33, FF-34, FF-35).

Usage: python build_zero_mode_reference.py [folder with the number files] [output json]
       (defaults: the lab/ folder beside this script, and the package's data file)

Sources, all from the cusp-extended φ-formulation (the records' route B):
  ff34_tables_0.json, ff34_tables_1.json   third mesh, h = 0.1, nx = 16, 143,448 nodes (FF-34, task T1)
  ff33_post_mesh4_table.json               fourth mesh, h = 0.07, nx = 23, 283,719 nodes: f₁₁(13τ) (FF-33, post-run)
  ff35_post_mesh4.json                     fourth mesh: rand34 and the f₁₁ family at θ = π, ε = 0.03 (FF-35, post-run)
The post-run tables are DIAGNOSTIC in their records.  Here they are the finer-mesh reference of a convergence check.
"""
import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
NAMES = {"f11_13": "Hu_eps0", "rand34": "Hd_rand34", "f11_family": "Hu_f11_th1pi_eps0.03"}
RENAME = {"W13": "1/11", "W11": "1/13"}          # the records name a cusp by the involution that carries ∞ to it
FILES = ("ff34_tables_0.json", "ff34_tables_1.json", "ff33_post_mesh4_table.json", "ff35_post_mesh4.json")


def build(src) -> dict:
    src = Path(src)
    sha = {f: hashlib.sha1((src / f).read_bytes()).hexdigest() for f in FILES}
    third = {}
    for f in FILES[:2]:
        third.update(json.loads((src / f).read_text())["profiles"])
    m4a = json.loads((src / FILES[2]).read_text())
    m4b = json.loads((src / FILES[3]).read_text())
    profiles = {}
    for name, lab in NAMES.items():
        p = third[lab]
        rows3 = [{"A": r["A"], "eta": r["eta"], "C": r["C"], "capped": r["capped"]} for r in p["rows"]]
        if name == "f11_13":
            rows4 = [{"A": r["A"], "eta": r["B"]["eta"], "C": r["B"]["C"], "capped": r["B"]["capped"]}
                     for r in m4a["rows"] if r["profile"] == "max_order_inf"]
        else:
            rows4 = [{"A": r["A"], "eta": r["eta"], "C": r["C"], "capped": r["capped"]} for r in m4b["tables"][lab]]
        profiles[name] = {"record_name": lab, "c_re": p["c_re"], "c_im": p["c_im"], "path_efolds_unit": p["Apath_unit"],
                          "cusp_orders": {RENAME.get(k, k): v for k, v in p["cusp_orders"].items()},
                          "third_mesh": rows3, "fourth_mesh": rows4}
    return {"note": "Zero-mode tables frozen from the records FF-33 to FF-35; see mtft.surface.zero_mode.reference",
            "meshes": {"third_mesh": {"h": 0.1, "nx": 16, "nodes": 143448}, "fourth_mesh": {"h": 0.07, "nx": 23, "nodes": 283719}},
            "sources_sha1": sha, "profiles": profiles}


if __name__ == "__main__":
    source = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "lab"
    out = Path(sys.argv[2]) if len(sys.argv) > 2 else HERE.parents[1] / "src" / "mtft" / "surface" / "_data" / "zero_mode_reference.json"
    data = build(source)
    out.write_text(json.dumps(data, indent=1) + "\n", encoding="utf-8")
    print(out, out.stat().st_size, "bytes;", {k: (len(v["third_mesh"]), len(v["fourth_mesh"])) for k, v in data["profiles"].items()})
