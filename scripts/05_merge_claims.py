"""Validate the per-paper claim files and merge them into claims/claims.yaml: the engine's oktopy.claims for this project (see its docstring).

Run: python -I scripts/05_merge_claims.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import pdrep  # noqa: E402,F401  (points the oktopy engine at this repository: $OKTOPY_PROJECT)
from oktopy.claims import *  # noqa: E402,F401,F403
from oktopy.claims import main  # noqa: E402

if __name__ == "__main__":
    main()
