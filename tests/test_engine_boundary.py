"""The engine is the installed `oktopy` package, pinned in requirements.txt and [project] oktopy; the old `pdrep`
module names are the oktopy modules themselves (same objects), so the PD scripts keep working. The engine's own
field-independence check lives in oktopy (its tests/test_engine_boundary.py).

pytest tests/
"""
import importlib
import re
import sys
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import oktopy  # noqa: E402
from pdrep import config as cfg  # noqa: E402  (sets $OKTOPY_PROJECT to this repository)


def test_engine_is_the_pinned_package():
    assert not (ROOT / "src" / "claimstore").exists(), "the copied engine is gone: oktopy is installed instead"
    pin = tomllib.loads((ROOT / "config" / "project.toml").read_text())["project"]["oktopy"]
    assert oktopy.__version__ == pin, f"installed oktopy {oktopy.__version__}, project pins {pin}"
    assert re.search(rf"@v{re.escape(pin)}\s*$", (ROOT / "requirements.txt").read_text(), re.M), "requirements.txt pin"
    assert cfg.REPO == ROOT


def test_project_names_still_work():
    for name in ("config", "meta", "store", "kg"):
        assert importlib.import_module(f"pdrep.{name}") is importlib.import_module(f"oktopy.{name}"), name
    # modules that need the analysis environment (anndata, scanpy) are checked by name only
    for old, new in (("pdrep/harmonise.py", "harmonise"), ("pdrep/tests/engine.py", "retest"),
                     ("pdrep/build/_io.py", "h5io")):
        assert f"from oktopy import {new} as _engine" in (ROOT / "src" / old).read_text(), old


def test_pdrep_imports_no_copied_engine():
    for p in (ROOT / "src").rglob("*.py"):
        assert not re.search(r"^\s*(from|import)\s+claimstore\b", p.read_text(), re.M), p
