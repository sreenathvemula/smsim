"""Puts this folder on sys.path, so that the test modules and the helper modules _paths, _ref and _extreme import
each other whichever test folder is run. The locations of the Fortran sources are in _paths.py."""

import sys
from pathlib import Path

HERE = str(Path(__file__).resolve().parent)
if HERE not in sys.path:
    sys.path.insert(0, HERE)


import os  # noqa: E402

import pytest  # noqa: E402


@pytest.fixture(autouse=True)
def _working_folder_is_reference_harness():
    """Run every test with reference/harness as the working folder, as the Fortran drivers of the harness run there.
    The params files that the drivers read (reference/data/ena_abs_pars.params, reference/data/variants/rv_*.params)
    name their pars files relative to that folder (../data/smsim_inputs/run_ena/...), and the reference outputs that
    echo those names show them. A test that needs another working folder changes it itself (monkeypatch.chdir)."""
    folder = Path(HERE).parents[1] / "reference" / "harness"
    if not folder.is_dir():
        yield
        return
    old = os.getcwd()
    os.chdir(folder)
    try:
        yield
    finally:
        try:
            os.chdir(old)
        except OSError:  # the folder is not reachable (for example a network drive that is momentarily absent)
            pass
