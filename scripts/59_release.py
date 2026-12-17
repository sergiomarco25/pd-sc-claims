"""Public release of the claim store (claims/COMMUNITY_PLAN.md phase 4): the engine's oktopy.release for this project (see its docstring).

Run: python3 -I scripts/59_release.py VERSION [--previous OLD_STORE] [--out DIR] [--rating-python PATH] [--force]
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import pdrep  # noqa: E402,F401  (points the oktopy engine at this repository: $OKTOPY_PROJECT)
from oktopy.release import *  # noqa: E402,F401,F403
from oktopy.release import main  # noqa: E402
import re  # noqa: E402

import oktopy.release as _release  # noqa: E402

_engine_redact = _release.redact
# The cohort sentence of a claim's context ("Source: cohort ... (donors in these regions: ...); ancestry: ...; brain
# bank: ...") is counted from the source dataset's donors. For a claim whose source dataset is private (claims of the
# published barbareyes2025 paper tested in the private MGH striatum object) those counts come from private data, and the
# engine's redact keeps them (the sentence names the cohort, not the dataset id). Drop the sentence before the engine
# clears the source dataset (found in the 0.10.0 public release, 2026-12-16).
_COHORT = re.compile(r"\s*Source: cohort .*?(?:\.(?=\s+[A-Z])|\.?$)", re.S)


def redact(con, private_ids):
    ids = sorted(private_ids)
    n = 0
    if ids:
        q = ",".join("?" * len(ids))
        for cid, txt in con.execute(f"SELECT claim_id, context_text FROM claim WHERE source_dataset IN ({q})", ids).fetchall():
            if isinstance(txt, str) and _COHORT.search(txt):
                con.execute("UPDATE claim SET context_text = ? WHERE claim_id = ?",
                            (_COHORT.sub(" Source: a cohort whose data are not public.", txt).strip(), cid))
                n += 1
        con.commit()
    # findings of this study: their context counts datasets and donor units of the full store, private ones included;
    # recount them on the public rows (private tests are already removed here)
    m = 0
    own = re.compile(r"this study's donor-level analysis of \d+ datasets \(\d+ case and \d+ reference donor units\)")
    for cid, txt in con.execute("SELECT claim_id, context_text FROM claim").fetchall():
        if isinstance(txt, str) and own.search(txt):
            k, nc, nr = con.execute("SELECT COUNT(DISTINCT dataset), COALESCE(SUM(n_case), 0), COALESCE(SUM(n_ref), 0) "
                                    "FROM claim_dataset WHERE claim_id = ?", (cid,)).fetchone()
            new = own.sub(f"this study's donor-level analysis of {k} datasets ({int(nc)} case and {int(nr)} reference "
                          f"donor units)", txt)
            if new != txt:
                con.execute("UPDATE claim SET context_text = ? WHERE claim_id = ?", (new, cid))
                m += 1
    con.commit()
    # contrasts defined only for the private cohort (its donor groups) and used by no public claim or test
    used = {r[0] for r in con.execute("SELECT contrast FROM claim UNION SELECT contrast FROM claim_dataset")}
    used |= {p for u in list(used) if u for p in u.split("+")}
    v = 0
    for code, case in con.execute("SELECT code, case_group FROM vocab_contrasts").fetchall():
        if code not in used and re.search(r"\bGLIAD\b", str(case)) or (
                code not in used and all(p in {"UPR_vs_other", "Reactive_vs_other"} for p in code.split("+"))):
            con.execute("DELETE FROM vocab_contrasts WHERE code = ?", (code,))
            v += 1
    con.commit()
    out = _engine_redact(con, private_ids)
    out["contrasts of the private cohort's donor groups dropped"] = v
    out["cohort sentences counted from private data dropped"] = n
    out["finding contexts recounted on public tests"] = m
    return out


_release.redact = redact


# The scope ratings (per other region, per mouse model) are re-rated on the public store by the engine itself since
# oktopy 0.10.1 (its rerate replaces claim_rating_scope, claim_untested and untested_counts); the override that
# did this for 0.7.0 is gone, since it left the engine's 0.10 tables unfilled.

if __name__ == "__main__":
    main()
