"""castagnola2026: Castagnola et al. 2026 (bioRxiv; microglial sTREM2 and L-DOPA-induced dyskinesia), mouse striatum
snRNA-seq, NCBI GEO GSE324025. Unilateral 6-OHDA lesion; lesioned and contralateral non-lesioned striatum of the same
mouse are separate libraries. Downloaded 2026-12-12 with approval: the two saline-treated paired cohorts only
(raw/castagnola2026_6ohda/<GSM>_<id>_{barcodes,features,matrix}.tsv/mtx.gz):
  cohort A: LID_455/481/486/489/503 (lesioned) and LID_<id>C (non-lesioned), male, 16.6-20.2 months;
  cohort B: L_LG180_<id> (lesioned) and R_LG180_<id> (non-lesioned), saline, GFP-AAV injected, male, 13.9 months.
The L-DOPA, PLX and sTREM2 arms are not used (treatments beyond the lesion).
Units: donor = one side of one mouse (castagnola_<animal>_{les,int}); `pair` = the animal, so the DE cache compares
the two sides within each mouse (contrast ohda_lesioned_vs_intact). disease: 6-OHDA (lesioned side) /
6-OHDA_intact. Age from GEO (months -> years). No author cell labels: classes from marker clustering.
"""
import re

import numpy as np

from pdrep.harmonise import RAW
from pdrep.build import _mouse as M

D = RAW / "castagnola2026_6ohda"
AUTHOR_TO_CLASS = {}


def load():
    meta = M.soft(D / "GSE324025_family.soft.gz").set_index("gsm")
    parts = []
    for f in sorted(D.glob("GSM*_matrix.mtx.gz")):
        pre = f.name[:-len("_matrix.mtx.gz")]
        gsm, lib = pre.split("_", 1)
        r = meta.loc[gsm]
        m = re.match(r"^(?:LID_(\d+)(C?)|([LR])_LG180_(\d+))$", lib)
        assert m, lib
        if m.group(1):
            animal, lesioned = "A" + m.group(1), m.group(2) == ""
        else:
            animal, lesioned = "B" + m.group(4), m.group(3) == "L"
        assert ("non-lesioned" not in r.treatment) == lesioned, (lib, r.treatment)
        X, b, g = M.read_triplet(lambda kind: (D / f"{pre}_{kind}").read_bytes())
        side = "les" if lesioned else "int"
        parts.append((X, b, g, {
            "donor": f"castagnola_{animal}_{side}", "sample": lib, "pair": f"castagnola_{animal}",
            "region": "striatum", "disease": "6-OHDA" if lesioned else "6-OHDA_intact",
            "disease_raw": r.treatment, "sex": "M" if r.sex.lower().startswith("m") else "F",
            "age": float(r.age.rstrip("m")) / 12, "pmi": np.nan, "braak_lb": np.nan, "author_cell_type": "unknown"}))
    a = M.stack(parts, "castagnola2026")
    assert a.obs.pair.nunique() == 9 and a.obs.donor.nunique() == 18
    return a
