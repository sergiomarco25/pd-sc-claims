"""Moved to the engine: oktopy.meta (claims/COMMUNITY_PLAN.md step 2.1). This name stays for the PD scripts.

`import pdrep.meta` and `from pdrep import meta` give the oktopy module itself (same object, same state).
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oktopy import meta as _engine  # noqa: E402
sys.modules[__name__] = _engine
