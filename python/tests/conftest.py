"""Puts this folder on sys.path, so that the test modules and the helper modules _paths, _ref and _extreme import
each other whichever test folder is run. The locations of the Fortran sources are in _paths.py."""

import sys
from pathlib import Path

HERE = str(Path(__file__).resolve().parent)
if HERE not in sys.path:
    sys.path.insert(0, HERE)
