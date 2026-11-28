"""Helpers for reading the reference outputs that the Fortran drivers write to reference/data."""

from pathlib import Path

import numpy as np

REF = Path(__file__).resolve().parents[2] / "reference" / "data"
from _paths import SMSIM_FORTRAN_DIR as SMSIM  # noqa: E402  (Boore's SMSIM folder, see _paths.py)


def read_name_values(path):
    """Read 'name v1 v2 ...' lines. Returns {name: list of tokens}."""
    out = {}
    for line in Path(path).read_text().splitlines():
        parts = line.split(None, 1)
        out[parts[0]] = parts[1].split() if len(parts) > 1 else []
    return out
