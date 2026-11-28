"""Helpers for reading the reference outputs that the EXSIM Fortran drivers write to reference/data/exsim."""

from pathlib import Path

import numpy as np

REF = Path(__file__).resolve().parents[3] / "reference" / "data" / "exsim"
from _paths import EXSIM_FORTRAN_DIR as EXSIM_DIR  # noqa: E402  (Boore's EXSIM_DMB folder, see _paths.py)
F = np.float32


def read_values(path):
    """Read 'name v1 v2 ...' lines. Returns {name: [list of token lists, one per line with that name]}."""
    out = {}
    for line in Path(path).read_text().splitlines():
        parts = line.split(None, 1)
        if not parts:
            continue
        out.setdefault(parts[0], []).append(parts[1].split() if len(parts) > 1 else [])
    return out


def f32(tok):
    return F(float(tok))


def arr(tokens):
    return np.array([float(t) for t in tokens], dtype=F)


def text(path):
    """File text with Windows line ends turned into newlines."""
    return Path(path).read_text().replace("\r\n", "\n")
