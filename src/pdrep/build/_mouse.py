"""Readers shared by the mouse-model loaders (added 2026-12-12): 10x triplets and 10x h5 files, GEO sample metadata,
and stacking per-library matrices on the union of their genes. Mouse gene symbols are kept as they are (genes are
translated to human only in the cross-species tests, by orthologue)."""
import gzip
import io

import numpy as np
import pandas as pd
import scipy.sparse as sp

OBS = ["donor", "sample", "region", "disease", "disease_raw", "sex", "age", "pmi", "braak_lb", "author_cell_type"]


def soft(path):
    """GEO family soft file -> one row per sample: gsm, title, and each characteristic as a column."""
    rows, cur = [], None
    for line in gzip.open(path, "rt", errors="replace"):
        if line.startswith("^SAMPLE"):
            cur = {"gsm": line.split("=")[1].strip()}
            rows.append(cur)
        elif cur is not None and line.startswith("!Sample_title"):
            cur["title"] = line.split("=", 1)[1].strip()
        elif cur is not None and line.startswith("!Sample_characteristics_ch1"):
            kv = line.split("=", 1)[1].strip().split(":", 1)
            if len(kv) == 2:
                cur[kv[0].strip().lower()] = kv[1].strip()
    return pd.DataFrame(rows)


def read_triplet(read):
    """read(kind) -> bytes of <prefix>_{matrix.mtx.gz, barcodes.tsv.gz, features.tsv.gz}; returns (cells x genes
    CSR, barcodes, gene symbols), Gene Expression features only."""
    import scipy.io
    m = scipy.io.mmread(io.BytesIO(gzip.decompress(read("matrix.mtx.gz")))).T.tocsr()
    b = pd.read_csv(io.BytesIO(read("barcodes.tsv.gz")), compression="gzip", header=None)[0].astype(str).values
    f = pd.read_csv(io.BytesIO(read("features.tsv.gz")), compression="gzip", header=None, sep="\t")
    keep = f[2].eq("Gene Expression").values if f.shape[1] > 2 else np.ones(len(f), bool)
    return m[:, np.where(keep)[0]], b, f.loc[keep, 1].astype(str).values


def read_h5(path):
    """10x filtered_feature_bc_matrix.h5 -> (cells x genes CSR, barcodes, gene symbols), Gene Expression only."""
    import h5py
    with h5py.File(path, "r") as h:
        g = h["matrix"]
        m = sp.csc_matrix((g["data"][:], g["indices"][:], g["indptr"][:]), shape=tuple(g["shape"][:])).T.tocsr()
        b = g["barcodes"][:].astype(str)
        names = g["features"]["name"][:].astype(str)
        ftype = g["features"]["feature_type"][:].astype(str)
    keep = ftype == "Gene Expression"
    return m[:, np.where(keep)[0]], b, names[keep]


def call_cells(m, min_umi=500, min_genes=300):
    """Barcodes kept from an unfiltered matrix: >= min_umi UMIs and >= min_genes genes (a fixed rule, reported)."""
    umi = np.asarray(m.sum(axis=1)).ravel()
    ng = np.asarray((m > 0).sum(axis=1)).ravel()
    return (umi >= min_umi) & (ng >= min_genes)


def stack(parts, dataset):
    """parts: list of (matrix, barcodes, genes, obs dict) -> AnnData on the union of genes, raw integer counts."""
    import anndata as ad
    allg = pd.Index(sorted(set().union(*[set(p[2]) for p in parts])))
    mats, obs = [], []
    for m, b, g, o in parts:
        g = pd.Index(g)
        keep = ~g.duplicated()
        m = m[:, np.where(keep)[0]].tocoo()
        idx = allg.get_indexer(g[keep])
        mats.append(sp.csr_matrix((m.data, (m.row, idx[m.col])), shape=(m.shape[0], len(allg))))
        obs.append(pd.DataFrame({k: v for k, v in o.items()}, index=[f"{o['sample']}:{x}" for x in b]))
    X = sp.vstack(mats, format="csr").astype(np.float32)
    X.data = np.rint(X.data)
    obs = pd.concat(obs)
    for c in OBS:
        if c not in obs:
            obs[c] = np.nan if c in ("age", "pmi", "braak_lb") else "unknown"
    a = ad.AnnData(X, obs=obs, var=pd.DataFrame(index=allg))
    a.obs_names_make_unique()
    print(dataset, a.shape, obs.groupby(["disease"], dropna=False).donor.nunique().to_dict(), flush=True)
    return a
