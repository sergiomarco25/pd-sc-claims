"""gse285508: "A vulnerable subtype of dopaminergic neurons drives early motor deficits in Parkinson's disease" (GEO
GSE285508; no paper linked), MitoPark (DAT-Cre; Tfam cKO) and littermate controls, ventral midbrain (SN + VTA)
snRNA-seq at 8, 16 and 24 weeks. Downloaded 2026-12-12 with approval: the 12 MitoPark and 12 littermate-control
libraries (raw/gse285508_mitopark/<GSM>_<RA id>_{barcodes,features,matrix}); the separate C57BL/6 controls were not.
Each library pools two mice of one sex and age: the unit (donor) is the library (gse285508_<RA id>).
disease: MitoPark / MitoPark_control; age from GEO (weeks -> years); sex from GEO. Region "midbrain" (ventral midbrain).
The matrices list every barcode (not cell-called): barcodes with >= 500 UMIs and >= 300 genes are kept (a fixed
rule, to review). No author cell labels: marker clustering.
"""
import re

import numpy as np

from pdrep.harmonise import RAW
from pdrep.build import _mouse as M

D = RAW / "gse285508_mitopark"
AUTHOR_TO_CLASS = {}


def load():
    meta = M.soft(D / "GSE285508_family.soft.gz").set_index("gsm")
    parts = []
    for f in sorted(D.glob("GSM*_matrix.mtx.gz")):
        pre = f.name[:-len("_matrix.mtx.gz")]
        gsm, lib = pre.split("_", 1)
        r = meta.loc[gsm]
        X, b, g = M.read_triplet(lambda kind: (D / f"{pre}_{kind}").read_bytes())
        ok = M.call_cells(X)
        print(lib, f"{ok.sum()} of {len(ok)} barcodes kept", flush=True)
        dis = "MitoPark" if r.genotype.startswith("MitoPark mice") else \
            "MitoPark_control" if "littermate" in r.genotype else None
        assert dis, r.genotype
        parts.append((X[np.where(ok)[0]], b[ok], g, {
            "donor": "gse285508_" + lib, "sample": lib, "region": "midbrain", "disease": dis,
            "disease_raw": r.genotype, "sex": "M" if r.sex.lower().startswith("m") else "F",
            "age": float(re.match(r"(\d+)", r.age).group(1)) / 52, "pmi": np.nan, "braak_lb": np.nan,
            "author_cell_type": "unknown"}))
    a = M.stack(parts, "gse285508")
    assert a.obs.donor.nunique() == 24
    return a
