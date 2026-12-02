"""Build the oktopy slide deck: one self-contained HTML page (WebGL particles + HTML slides) with the video's content.

  python3 -I scripts/video/deck.py ASSET_DIR OUT.html

ASSET_DIR is the video's asset folder (data_prep.py: nuclei.npz, facts.json, papers.json, ad.json, forest.json,
calibration.json, matrix.npz, kg.json, composition.json). The method registry is the installed oktopy engine's
methods.toml (oktopy_methods_toml). The page code is scripts/video/deck_template.html; this script only packs the
data into it (public data only)."""
import base64
import json
import os
import sys
import tomllib
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]


def oktopy_methods_toml():
    """The method registry of the installed oktopy engine: this Python's, else the analysis environment's
    ($PDREP_PYTHON, or [envs] python in config/project.toml)."""
    import importlib.util
    import subprocess
    spec = importlib.util.find_spec("oktopy")
    if spec is not None:
        return Path(spec.origin).with_name("methods.toml")
    py = os.environ.get("PDREP_PYTHON") or tomllib.load(open(REPO / "config" / "project.toml", "rb"))["envs"]["python"]
    out = subprocess.run([os.path.expanduser(py), "-I", "-c", "import oktopy, os; print(os.path.dirname(oktopy.__file__))"],
                         capture_output=True, text=True, check=True)
    return Path(out.stdout.strip()) / "methods.toml"
A = Path(sys.argv[1])
OUT = Path(sys.argv[2])
N_NUCLEI = 26000   # nuclei shown in the browser (of 89,996)


def J(name):
    return json.load(open(A / name))


def b64(a):
    return base64.b64encode(np.ascontiguousarray(a).tobytes()).decode()


def nuclei():
    z = dict(np.load(A / "nuclei.npz", allow_pickle=True))
    xyz = z["xyz"]
    lo, hi = np.percentile(xyz, 1, axis=0), np.percentile(xyz, 99, axis=0)
    xyz = (xyz - (lo + hi) / 2) / (hi - lo).max() * 2.2          # as scenes.nuclei()
    rng = np.random.default_rng(0)
    keep = np.sort(rng.choice(len(xyz), N_NUCLEI, replace=False))
    donor = z["donor"].astype(int)
    dis = np.array(z["disease"]).astype(str)
    nd = int(donor.max()) + 1
    counts = np.bincount(donor, minlength=nd)
    dis_donor = [str(dis[donor == d][0]) if (donor == d).any() else "" for d in range(nd)]
    return {"n_total": int(len(xyz)), "xyz": b64(np.round(xyz[keep] * 12000).astype(np.int16)),
            "cls": b64(z["cls"][keep].astype(np.uint8)), "donor": b64(donor[keep].astype(np.uint8)),
            "cls_names": [str(c) for c in z["cls_names"]], "donor_disease": dis_donor, "donor_counts": counts.tolist()}


def registry():
    reg = tomllib.load(open(oktopy_methods_toml(), "rb"))
    rows = [("de.case_control", "Expression change, case vs control"), ("de.continuous", "Change along a disease stage"),
            ("geneset.small", "Two to four named genes"), ("geneset.shift", "A gene programme shifts"),
            ("composition.case_control", "A cell type gains or loses share"), ("state.existence", "A distinct cell state exists"),
            ("trajectory", "Order along a trajectory"), ("spatial.neighbourhood", "Cell types sit together (spatial)"),
            ("atac.da", "Chromatin accessibility (ATAC)"), ("proteomics.da", "Protein abundance (proteomics)")]
    return {"version": reg["version"], "n_tasks": len(reg["task"]),
            "n_methods": sum(len(t["method"]) for t in reg["task"].values()),
            "rows": [{"id": k, "title": title, "methods": [{"id": m["id"], "tier": m["tier"], "status": m["status"]}
                                                          for m in reg["task"][k]["method"]]}
                     for k, title in rows if k in reg["task"]]}


def main():
    facts, ad, papers = J("facts.json"), J("ad.json"), J("papers.json")
    dsinfo = {d["dataset"]: d for d in facts["pd"]["dataset_table"]}
    dsinfo.update({d["dataset"]: d for d in ad["datasets"]})
    mix = [p for pair in zip(papers[:16], ad["papers"] * 2) for p in pair][:22]   # as the video's need scene
    cards = []
    for p in mix:
        d = dsinfo.get(p["paper_id"])
        reg = str(d["regions"]).split(";") if d else []
        cards.append({"author": p["first_author"], "year": p["year"], "journal": p["journal_or_preprint"].split(" (")[0],
                      "title": p["title"], "donors": d["n_donors"] if d else None,
                      "regions": (reg[0] if len(reg) == 1 else f"{len(reg)} regions") if d else ""})
    donors = [d["n_donors"] for d in facts["pd"]["dataset_table"]] + [d["n_donors"] for d in ad["datasets"]]
    nreg = [len(str(d["regions"]).split(";")) for d in facts["pd"]["dataset_table"]] + \
           [len(str(d["regions"]).split(";")) for d in ad["datasets"]]
    comp = J("composition.json")
    corpus = sorted(({"name": k, "donors": dsinfo.get(k, {}).get("n_donors", 0),
                      "comp": {c: float(v) for c, v in comp[k].items()}} for k in comp), key=lambda r: -r["donors"])
    m = np.load(A / "matrix.npz", allow_pickle=True)
    az = m["az"].astype(float)
    kg = J("kg.json")
    f = J("forest.json")
    data = {
        "facts": {"pd": {k: facts["pd"][k] for k in ("papers", "claims", "datasets", "donors", "regions", "verdicts",
                                                    "certainty", "tests", "outcomes")},
                  "ad": facts["ad"]},
        "need": {"cards": cards, "median_donors": float(np.median(donors)), "one_two": int((np.array(nreg) <= 2).sum()),
                 "n_datasets": len(donors)},
        "nuclei": nuclei(),
        "corpus": {"datasets": corpus, "total_nuclei": sum(sum(r["comp"].values()) for r in corpus),
                   "donors": facts["pd"]["donors"], "regions": len(facts["pd"]["regions"])},
        "registry": registry(),
        "calibration": {k: {"hist": J("calibration.json")[k]["hist"], "share05": J("calibration.json")[k]["share05"]}
                        for k in ("random", "score")},
        "matrix": {"rows": [str(r) for r in m["rows"]], "cols": [str(c) for c in m["cols"]],
                   "code": b64(m["code"].astype(np.uint8)), "az": b64(np.round(255 * np.clip(az / max(az.max(), 1e-9), 0, 1)).astype(np.uint8))},
        "forest": {"claim_id": f["claim_id"], "verdict": f["verdict"], "certainty": f["certainty"], "pooled": f["pooled"],
                   "rows": [{"dataset": r["dataset"], "effect": round(r["effect"], 4), "se": round(r["se"], 4),
                             "outcome": r["outcome"]} for r in f["rows"]]},
        "kg": {"nodes": [{"kind": n["kind"], "label": n["label"], "deg": n["deg"], "xyz": [round(v, 3) for v in n["xyz"]]}
                         for n in kg["nodes"]], "edges": kg["edges"]},
        "ad": {"datasets": ad["datasets"]},
    }
    html = (HERE / "deck_template.html").read_text()
    payload = json.dumps(data, separators=(",", ":"), ensure_ascii=False).replace("</", "<\\/")
    html = html.replace("/*__DATA__*/null", payload)
    OUT.write_text(html)
    print(OUT, f"{len(html) / 1e6:.2f} MB")


if __name__ == "__main__":
    main()
