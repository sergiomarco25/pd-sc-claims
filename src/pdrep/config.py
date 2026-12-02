"""Moved to the engine: oktopy.config (claims/COMMUNITY_PLAN.md step 2.1). This name stays for the PD scripts.

`import pdrep.config` and `from pdrep import config` give the oktopy module itself (same object, same state).
"""
import sys
from pathlib import Path

import os  # noqa: E402

os.environ.setdefault("OKTOPY_PROJECT", str(Path(__file__).resolve().parents[2]))  # also when run as a file
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
try:
    from oktopy import config as _engine  # noqa: E402
except ModuleNotFoundError:
    sys.exit(f"pdrep: the oktopy engine is not installed in this Python ({sys.executable}); "
             "pip install -r requirements.txt there, or use the analysis environment ($PDREP_PYTHON)")

if __name__ == "__main__":  # `python3 -I src/pdrep/config.py --env | --show | NAME` (SLURM scripts, Snakefile)
    sys.exit(_engine.main())
sys.modules[__name__] = _engine
