"""Claim region vocabulary -> harmonised dataset regions: the engine's (oktopy.contexts, config/contexts.toml)."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oktopy.contexts import REGION_MAP, target_regions  # noqa: E402,F401
