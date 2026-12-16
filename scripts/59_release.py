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


def rerate(public_db, python):
    """The engine's re-rating of the public store, keeping its scope ratings too: oktopy 0.7.0 writes
    claim_rating_scope.tsv (per other region and per mouse model) next to claim_rating.tsv but its release keeps the
    full store's table, computed with the private dataset's tests (its pivot dataset named it). Replace that table with
    the one rated on the public store."""
    import csv
    import sqlite3
    import subprocess
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        r = subprocess.run(_release._engine_cmd(python, "rating", "--db", public_db, "--out", tmp),
                           capture_output=True, text=True)
        if r.returncode != 0:
            raise RuntimeError("re-rating failed:\n" + r.stderr[-3000:])
        with open(Path(tmp) / "claim_rating.tsv", newline="") as fh:
            rows = {row["claim_id"]: row for row in csv.DictReader(fh, delimiter="\t")}
        scope = Path(tmp) / "claim_rating_scope.tsv"
        con = sqlite3.connect(public_db)
        have = {x[0] for x in con.execute("SELECT name FROM sqlite_master WHERE type='table'")}
        if "claim_rating_scope" in have:
            cols = [c[1] for c in con.execute("PRAGMA table_info('claim_rating_scope')")]
            con.execute("DELETE FROM claim_rating_scope")
            if scope.exists():
                with open(scope, newline="") as fh:
                    recs = list(csv.DictReader(fh, delimiter="\t"))
                use = [c for c in cols if recs and c in recs[0]]
                con.executemany(f"INSERT INTO claim_rating_scope ({', '.join(f'[{c}]' for c in use)}) "
                                f"VALUES ({', '.join('?' * len(use))})",
                                [[(x[c] if x[c] != "" else None) for c in use] for x in recs])
            con.commit()
        con.close()
    version = next(iter(rows.values())).get("rating_version", "") if rows else ""
    return rows, version


_release.rerate = rerate

if __name__ == "__main__":
    main()
