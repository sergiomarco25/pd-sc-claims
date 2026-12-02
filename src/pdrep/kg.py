"""Moved to the engine: oktopy.kg (claims/COMMUNITY_PLAN.md step 2.1). This name stays for the PD scripts.

`import pdrep.kg` and `from pdrep import kg` give the oktopy module itself (same object, same state).
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oktopy import kg as _engine  # noqa: E402
sys.modules[__name__] = _engine
