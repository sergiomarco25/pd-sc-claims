"""vidyadhara2025: Vidyadhara et al. 2025 (Nat Commun; synaptic vesicle endocytosis in mouse models of GBA-linked PD
and DLB), mouse cerebral cortex snRNA-seq, NCBI GEO GSE283187 (raw/vidyadhara2025_gba/GSE283187_RAW.tar, one 10x
matrix per mouse). Downloaded 2026-12-12 with approval. Genotypes (GEO): Gba L444P mutant (4), human SNCA A30P
transgenic (3), double mutant (3), wild-type (4), one Gba heterozygote (disease "other", in no contrast).
disease: Gba_L444P / SNCA_A30P / Gba_L444P+SNCA_A30P / control. Ages and sex are not in GEO (NaN / unknown).
Region: cortex. No author cell labels: marker clustering. Each model is compared with the wild-type mice apart.
"""
import tarfile

import numpy as np

from pdrep.harmonise import RAW
from pdrep.build import _mouse as M

D = RAW / "vidyadhara2025_gba"
AUTHOR_TO_CLASS = {}
GENOTYPE = {"Gba-SNCA double mutant": "Gba_L444P+SNCA_A30P", "Gba mutant": "Gba_L444P", "SNCA tg": "SNCA_A30P",
            "WT": "control", "Gba heterozygote": "other"}


def load():
    meta = M.soft(D / "GSE283187_family.soft.gz").set_index("gsm")
    parts = []
    with tarfile.open(D / "GSE283187_RAW.tar") as t:
        names = set(t.getnames())
        for n in sorted(x for x in names if x.endswith("_matrix.mtx.gz")):
            pre = n[:-len("matrix.mtx.gz")]  # GSM8657353_187_GDPD_
            gsm = pre.split("_")[0]
            r = meta.loc[gsm]
            dis = GENOTYPE[r.genotype.strip()]
            X, b, g = M.read_triplet(lambda kind: t.extractfile(pre + kind).read())
            lib = r.title.split(",")[1].strip()
            parts.append((X, b, g, {"donor": f"vidyadhara_{gsm}", "sample": lib, "region": "cortex", "disease": dis,
                                    "disease_raw": r.genotype, "sex": "unknown", "age": np.nan, "pmi": np.nan,
                                    "braak_lb": np.nan, "author_cell_type": "unknown"}))
    a = M.stack(parts, "vidyadhara2025")
    assert a.obs.donor.nunique() == 15
    return a
