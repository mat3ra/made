"""Resolve the shared data/ directory at the repository root."""

import json
from pathlib import Path

DATA_DIR = Path(__file__).parent / "data"
with open(DATA_DIR / "constants.json") as constants_file:
    CONSTANTS = json.load(constants_file)
