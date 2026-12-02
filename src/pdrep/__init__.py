"""PD claim replication: what is specific to this field (loaders, harmonisation, analyses). The engine is the
`oktopy` package (pinned in requirements.txt); importing pdrep points it at this repository."""
import os
from pathlib import Path

os.environ.setdefault("OKTOPY_PROJECT", str(Path(__file__).resolve().parents[2]))
