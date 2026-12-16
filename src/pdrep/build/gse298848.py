"""gse298848: "A molecular atlas of cellular vulnerability and resilience in the parkinsonian striatum" (GEO
SuperSeries GSE298680; no paper found), mouse striatum snRNA-seq, NCBI GEO GSE298848 (raw/gse298848_6ohda/
GSE298848_RAW.tar: one CellRanger filtered_feature_bc_matrix.h5 per mouse). Downloaded 2026-12-12 with approval.
Two models, kept apart by their own controls (decision 2026-12-12):
  6-OHDA: mild 6-OHDA (0.6 ug) C57BL/6J mice (3) -> disease 6-OHDA; untreated C57BL/6J (control_1-3) -> control;
  MitoPark (DAT-Cre; Tfam fl/fl) at 11, 15 and 18 weeks (3/4/2 mice) -> MitoPark; Cre-negative Tfam fl/fl
  littermates (control_4-7, files C1_S4, C2_S5, C1_S7, C2_S8; ages not given) -> MitoPark_control.
Age: MitoPark weeks from the sample names (-> years); not given for controls or 6-OHDA mice (NaN). Sex not given.
Region: striatum (the series title; GEO lists tissue "Brain"). No author cell labels: marker clustering.
"""
import re
import tarfile

import numpy as np

from pdrep.harmonise import RAW
from pdrep.build import _mouse as M

D = RAW / "gse298848_6ohda"
TAR = D / "GSE298848_RAW.tar"
AUTHOR_TO_CLASS = {}


def load():
    meta = M.soft(D / "GSE298848_family.soft.gz").set_index("gsm")
    out = D / "extracted"
    out.mkdir(exist_ok=True)
    with tarfile.open(TAR) as t:
        for mem in t.getmembers():
            if mem.isfile() and mem.name.endswith(".h5") and "/" not in mem.name and not (out / mem.name).exists():
                t.extract(mem, out)
    parts = []
    for f in sorted(out.glob("GSM*.h5")):
        gsm = f.name.split("_")[0]
        r = meta.loc[gsm]
        name = r.title.split(":")[-1].strip()  # control_1 / mild 6OHDA_1 / MitoPark15_2
        cre_neg = r.genotype.startswith("-/DAT-cre")
        if name.startswith("MitoPark"):
            dis, age = "MitoPark", float(re.match(r"MitoPark(\d+)_", name).group(1)) / 52
        elif "6OHDA" in name:
            dis, age = "6-OHDA", np.nan
        else:
            dis, age = ("MitoPark_control" if cre_neg else "control"), np.nan
        X, b, g = M.read_h5(f)
        parts.append((X, b, g, {"donor": "gse298848_" + name.replace(" ", "_"), "sample": gsm, "region": "striatum",
                                "disease": dis, "disease_raw": f"{r.genotype}; {r.treatment}", "sex": "unknown",
                                "age": age, "pmi": np.nan, "braak_lb": np.nan, "author_cell_type": "unknown"}))
    a = M.stack(parts, "gse298848")
    assert a.obs.donor.nunique() == 19
    return a
