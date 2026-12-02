"""Real data behind the project video (scripts/video): every graph in the video is drawn from these files.

Usage (compute node, analysis environment):
  python -I scripts/video/data_prep.py OUT_DIR
Writes OUT_DIR/assets/: nuclei.npz (a 3D UMAP of wang2024 nuclei, public), facts.json (counts from the PD store without
the private dataset and paper, and from the AD ratings), matrix.npz (published claims x public datasets: outcome and
|z|), forest.json (one claim's per-dataset estimates and pooled estimate), calibration.json (null p-values of the
random-gene set test and the donor score, 2-4 genes), kg.json (a knowledge-graph neighbourhood with a 3D layout),
papers.json (public claim-source papers) and claim_card.json (one claim as structured fields).
Private data (config/project.toml [release]) never enter the assets.
"""
import json
import sqlite3
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from pdrep import config as cfg  # noqa: E402  (the oktopy engine's config, pointed at this repository)

OUT = Path(sys.argv[1]) / "assets"
OUT.mkdir(parents=True, exist_ok=True)
RES = cfg.RESULTS
PRIVATE = {"barbareyes2026"}
AD_REPO = ROOT.parent.parent / "ad_sc_claims"
FEATURE = "ma2025-C11"
NUCLEI_DATASET = "wang2024"
rng = np.random.default_rng(7)


def store():
    return sqlite3.connect(RES / "store" / "claim_store.sqlite")


def facts():
    c = store()
    cl = pd.read_sql("select claim_id, paper, source_dataset, origin, verdict, certainty from claim", c)
    cl = cl[~cl.paper.isin(PRIVATE) & ~cl.source_dataset.fillna("").isin(PRIVATE)]
    pub = cl[cl.origin.eq("published")]
    ds = pd.read_sql("select dataset, paper, regions, n_donors, modality from dataset", c)
    ds = ds[~ds.dataset.isin(PRIVATE)]
    cd = pd.read_sql("select claim_id, dataset, outcome from claim_dataset", c)
    cd = cd[cd.claim_id.isin(pub.claim_id) & ~cd.dataset.isin(PRIVATE) & cd.outcome.ne("not_testable")]
    ad = pd.read_csv(AD_REPO / "claims" / "store" / "claim_rating.tsv", sep="\t")
    ad_ds = pd.read_csv(AD_REPO / "inventory" / "datasets.tsv", sep="\t") if (AD_REPO / "inventory" / "datasets.tsv").is_file() else None
    f = {
        "pd": {"papers": int(pub.paper.nunique()), "claims": int(len(pub)), "datasets": int(len(ds)),
               "donors": int(ds.n_donors.sum()), "regions": sorted({r for x in ds.regions for r in str(x).split(";")}),
               "verdicts": pub.verdict.value_counts().to_dict(), "certainty": pub.certainty.value_counts().to_dict(),
               "tests": int(len(cd)), "outcomes": cd.outcome.value_counts().to_dict(),
               "dataset_table": ds.to_dict("records")},
        "ad": {"claims": int(len(ad)), "papers": int(ad.claim_id.str.split("-").str[0].nunique()),
               "verdicts": ad.verdict.value_counts().to_dict(), "datasets": 5},
    }
    json.dump(f, open(OUT / "facts.json", "w"), indent=1, default=int)
    print("facts", f["pd"]["claims"], f["pd"]["datasets"], f["pd"]["tests"], f["ad"]["claims"])
    src = pd.read_sql("select paper_id, first_author, year, journal_or_preprint, title from source", c)
    src = src[src.paper_id.isin(pub.paper.unique())]
    json.dump(src.to_dict("records"), open(OUT / "papers.json", "w"), indent=1)


OUTCODE = {"reproduced": 4, "direction_only": 3, "not_reproduced": 2, "contradicted": 1}


def matrix():
    c = store()
    cl = pd.read_sql("select claim_id, paper, source_dataset, origin from claim", c)
    pub = cl[cl.origin.eq("published") & ~cl.paper.isin(PRIVATE) & ~cl.source_dataset.fillna("").isin(PRIVATE)]
    cd = pd.read_sql("select claim_id, dataset, outcome, z from claim_dataset", c)
    cd = cd[cd.claim_id.isin(pub.claim_id) & ~cd.dataset.isin(PRIVATE)]
    cd["code"] = cd.outcome.map(OUTCODE).fillna(0).astype(int)
    cd["az"] = cd.z.abs().clip(0, 8).fillna(0)
    best = cd.sort_values("code", ascending=False).drop_duplicates(["claim_id", "dataset"])
    k = best[best.code > 0].groupby("claim_id").size().sort_values(ascending=False)
    rows = list(k.index[:160])
    cols = sorted(best.dataset.unique(), key=lambda d: -(best[best.dataset.eq(d)].code > 0).sum())
    code = best.pivot(index="claim_id", columns="dataset", values="code").reindex(index=rows, columns=cols).fillna(0)
    az = best.pivot(index="claim_id", columns="dataset", values="az").reindex(index=rows, columns=cols).fillna(0)
    np.savez_compressed(OUT / "matrix.npz", code=code.values.astype(np.int8), az=az.values.astype(np.float32),
                        rows=np.array(rows), cols=np.array(cols))
    print("matrix", code.shape, int((code.values > 0).sum()), "tests")


def forest():
    c = store()
    cl = pd.read_sql(f"select claim_id, statement, verdict, certainty, cell_types, regions, genes from claim "
                     f"where claim_id = '{FEATURE}'", c).iloc[0]
    cd = pd.read_sql(f"select dataset, outcome, effect, z, n_case, n_ref, regions_tested, classes_tested "
                     f"from claim_dataset where claim_id = '{FEATURE}'", c)
    cd = cd[~cd.dataset.isin(PRIVATE) & cd.outcome.ne("not_testable") & cd.effect.notna() & cd.z.notna()]
    cd = cd.sort_values("z", ascending=False).drop_duplicates("dataset")
    cd["se"] = (cd.effect.abs() / cd.z.abs().clip(lower=0.05)).clip(upper=3)
    rat = pd.read_csv(ROOT / "claims" / "store" / "claim_rating.tsv", sep="\t").set_index("claim_id")
    r = rat.loc[FEATURE]
    out = {"claim_id": FEATURE, "statement": cl.statement, "verdict": cl.verdict, "certainty": cl.certainty,
           "pooled": {"est": float(r.est), "lo": float(r.lo), "hi": float(r.hi)} if pd.notna(r.est) else None,
           "rows": cd[["dataset", "outcome", "effect", "se", "z", "n_case", "n_ref"]].to_dict("records")}
    json.dump(out, open(OUT / "forest.json", "w"), indent=1, default=float)
    print("forest", FEATURE, len(cd), out["pooled"])


def calibration():
    cal = RES / "robustness" / "calibration"
    rand, score = [], []
    for d in sorted(p for p in cal.iterdir() if p.is_dir() and p.name not in PRIVATE):
        f = d / "sets_null.tsv"
        if f.is_file() and f.stat().st_size > 5:
            t = pd.read_csv(f, sep="\t")
            rand += t[t.n_genes <= 4].p.tolist()
        f = d / "scores_small_null.tsv"
        if f.is_file() and f.stat().st_size > 5:
            t = pd.read_csv(f, sep="\t")
            score += t[t.n_genes <= 4].p.tolist()
    bins = np.linspace(0, 1, 21)
    out = {"bins": bins.tolist(),
           "random": {"n": len(rand), "share05": float(np.mean(np.array(rand) < 0.05)),
                      "hist": np.histogram(rand, bins)[0].tolist()},
           "score": {"n": len(score), "share05": float(np.mean(np.array(score) < 0.05)),
                     "hist": np.histogram(score, bins)[0].tolist()}}
    s = pd.read_csv(RES / "robustness" / "calibration_summary.tsv", sep="\t")
    s = s[~s.dataset.isin(PRIVATE)]
    out["per_dataset"] = s[s.test.isin(["competitive set, 2-4 genes (not primary)", "donor score, 2-4 genes"])][
        ["dataset", "test", "share_p05", "n_null"]].to_dict("records")
    json.dump(out, open(OUT / "calibration.json", "w"), indent=1)
    print("calibration", out["random"]["share05"], out["score"]["share05"])


def kg():
    import networkx as nx
    g = json.load(open(RES / "public" / "release-preview" / "knowledge_graph.json"))
    nodes = {n["id"]: n for n in g.get("nodes", [])}
    edges = g.get("links", g.get("edges", []))
    G = nx.Graph()
    for e in edges:
        s, t = e.get("source"), e.get("target")
        if s in nodes and t in nodes:
            G.add_edge(s, t)
    kinds = pd.Series({k: str(v.get("type", v.get("kind", ""))) for k, v in nodes.items()})
    claims = [n for n in G if kinds.get(n, "") == "claim"]
    papers = ("ma2025", "xu2023", "kamath2022", "wang2024", "smajic2022", "martirosyan2024")
    seed = [n for n in claims if str(n).split(":", 1)[-1].startswith(papers)][:110]
    keep = set(seed)
    for n in seed:
        keep |= {m for m in G.neighbors(n) if kinds.get(m, "") != "claim"}
    H = G.subgraph(keep).copy()
    H = H.subgraph(max(nx.connected_components(H), key=len)).copy()
    pos = nx.spring_layout(H, dim=3, seed=3, iterations=200)
    ids = list(H)
    P = np.array([pos[i] for i in ids])
    P = (P - P.mean(0)) / np.abs(P).max()
    idx = {n: i for i, n in enumerate(ids)}
    out = {"nodes": [{"id": n, "kind": kinds.get(n, ""), "label": str(nodes[n].get("label", n))[:40],
                      "xyz": P[i].round(4).tolist(), "deg": H.degree(n)} for i, n in enumerate(ids)],
           "edges": [[idx[a], idx[b]] for a, b in H.edges()]}
    json.dump(out, open(OUT / "kg.json", "w"))
    print("kg", len(ids), "nodes", H.number_of_edges(), "edges", pd.Series([n["kind"] for n in out["nodes"]]).value_counts().to_dict())


def claim_card():
    import yaml
    claims = yaml.safe_load((ROOT / "claims" / "claims.yaml").read_text())
    c = next(x for x in claims if x["id"] == FEATURE)
    keep = {k: c.get(k) for k in ["id", "statement", "direction", "cell_type", "cell_state", "region", "comparison",
                                  "genes", "test_template", "quote", "quote_location"]}
    json.dump(keep, open(OUT / "claim_card.json", "w"), indent=1, default=str)
    print("claim card", {k: str(v)[:60] for k, v in keep.items()})


def nuclei(n=90000):
    import anndata as ad
    import scanpy as sc
    a = ad.read_h5ad(cfg.HARMONISED / f"{NUCLEI_DATASET}.h5ad", backed="r")
    obs = a.obs
    keep = ~obs.get("enrichment", pd.Series("", index=obs.index)).astype(str).str.lower().eq("sorted").values
    idx = np.where(keep)[0]
    # balanced enough to show rare classes: cap the commonest classes
    cls = obs.cell_class.astype(str).values[idx]
    take = []
    for k in np.unique(cls):
        ii = idx[cls == k]
        take.append(rng.choice(ii, min(len(ii), max(2500, int(n * len(ii) / len(idx)))), replace=False))
    take = np.sort(np.concatenate(take))
    if len(take) > n:
        take = np.sort(rng.choice(take, n, replace=False))
    b = a[take].to_memory()
    sc.pp.normalize_total(b, target_sum=1e4)
    sc.pp.log1p(b)
    sc.pp.highly_variable_genes(b, n_top_genes=2000, flavor="cell_ranger")
    b = b[:, b.var.highly_variable].copy()
    sc.pp.scale(b, max_value=10)
    sc.tl.pca(b, n_comps=30)
    sc.pp.neighbors(b, n_neighbors=20)
    sc.tl.umap(b, n_components=3, min_dist=0.35, random_state=0)
    xyz = b.obsm["X_umap"].astype(np.float32)
    xyz = (xyz - np.median(xyz, 0)) / np.percentile(np.abs(xyz - np.median(xyz, 0)), 99)
    cc = pd.Categorical(b.obs.cell_class.astype(str))
    dn = pd.Categorical(b.obs.donor.astype(str))
    dis = b.obs.disease.astype(str).values
    np.savez_compressed(OUT / "nuclei.npz", xyz=xyz, cls=cc.codes.astype(np.int16), cls_names=np.array(cc.categories),
                        donor=dn.codes.astype(np.int16), donor_names=np.array(dn.categories), disease=dis)
    print("nuclei", xyz.shape, dict(zip(*np.unique(cc, return_counts=True))), "donors", len(dn.categories))


if __name__ == "__main__":
    only = set(sys.argv[2:])
    for fn in (facts, matrix, forest, calibration, kg, claim_card, nuclei):
        if only and fn.__name__ not in only:
            continue
        try:
            fn()
        except Exception as e:  # report and go on: each asset is independent
            print("FAILED", fn.__name__, type(e).__name__, e, flush=True)
