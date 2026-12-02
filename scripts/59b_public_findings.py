"""Swap in the public tests of re-derived findings: the engine's oktopy.public_findings for this project (see its docstring).

Run: python3 -I scripts/59b_public_findings.py --db PUBLIC_STORE
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import pdrep  # noqa: E402,F401  (points the oktopy engine at this repository: $OKTOPY_PROJECT)
from oktopy.public_findings import *  # noqa: E402,F401,F403
from oktopy.public_findings import main  # noqa: E402

if __name__ == "__main__":
    main()
