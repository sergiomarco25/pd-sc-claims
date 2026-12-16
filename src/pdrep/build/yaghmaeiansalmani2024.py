"""yaghmaeiansalmani2024: Yaghmaeian Salmani et al. 2024 (eLife 12:RP89482), mouse midbrain dopamine neurons after a
partial unilateral 6-OHDA lesion, NCBI GEO GSE233866 (raw/yaghmaeiansalmani2024_6ohda/
GSE233866_lesion_intact_counts.csv.gz: genes x nuclei, raw counts). Downloaded 2026-12-12 with approval.
Six female DatCre; TrapC fl/fl mice (P165, 6 weeks after the lesion); nuclei sorted for the mCherry+ dopamine-neuron
reporter, with some non-DA nuclei. Barcode prefixes name side and animal: L<id> lesioned, C<id> contralateral
intact. Units: donor = one side of one mouse; `pair` = the animal (DE within mice, ohda_lesioned_vs_intact).
disease 6-OHDA / 6-OHDA_intact; enrichment "sorted" for every nucleus (as kamath2022): composition is not tissue
composition. No author cell labels in this file: marker clustering.
"""
import gzip

import numpy as np
import pandas as pd
import scipy.sparse as sp

from pdrep.harmonise import RAW

F = RAW / "yaghmaeiansalmani2024_6ohda" / "GSE233866_lesion_intact_counts.csv.gz"
AUTHOR_TO_CLASS = {}


def load():
    import anndata as ad
    with gzip.open(F, "rt") as fh:
        cells = [c.strip('"') for c in fh.readline().rstrip("\n").split(",")]
        first_blank = cells[0] == ""
        cells = cells[1:] if first_blank else cells
        genes, chunks = [], []
        block = []
        for line in fh:
            p = line.rstrip("\n").split(",")
            genes.append(p[0].strip('"'))
            block.append(np.asarray(p[1:], dtype=np.float32))
            if len(block) == 500:
                chunks.append(sp.csr_matrix(np.vstack(block)))
                block = []
        if block:
            chunks.append(sp.csr_matrix(np.vstack(block)))
    X = sp.vstack(chunks, format="csr").T.tocsr()
    assert X.shape == (len(cells), len(genes)), X.shape
    X.data = np.rint(X.data)
    side = pd.Series([c[0] for c in cells])
    animal = pd.Series([c.split("_")[0][1:] for c in cells])
    assert set(side) == {"L", "C"}
    obs = pd.DataFrame({
        "donor": "yaghmaeian_" + animal + "_" + side.map({"L": "les", "C": "int"}),
        "sample": [c.split("_")[0] for c in cells], "pair": "yaghmaeian_" + animal,
        "region": "midbrain", "disease": side.map({"L": "6-OHDA", "C": "6-OHDA_intact"}).values,
        "disease_raw": side.map({"L": "lesioned", "C": "intact"}).values, "sex": "F", "age": 165 / 365.25,
        "pmi": np.nan, "braak_lb": np.nan, "author_cell_type": "unknown", "enrichment": "sorted"}).set_axis(cells)
    a = ad.AnnData(X, obs=obs, var=pd.DataFrame(index=genes))
    a.var_names_make_unique()
    assert a.obs.pair.nunique() == 6 and a.obs.donor.nunique() == 12
    return a
