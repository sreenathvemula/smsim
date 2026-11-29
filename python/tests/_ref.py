"""Helpers for reading the reference outputs that the Fortran drivers write to reference/data."""

import shutil
from pathlib import Path

import numpy as np

REF = Path(__file__).resolve().parents[2] / "reference" / "data"
from _paths import SMSIM_FORTRAN_DIR as SMSIM  # noqa: E402  (Boore's SMSIM folder, see _paths.py)

# Copies of Boore's example inputs (run_ena/ena.params, the two pars files, params_and_pars_files/), made by
# reference/harness/vendor_inputs.sh. The harness and the tests name them by relative paths.
INPUTS = REF / "smsim_inputs"
RUN_ENA = INPUTS / "run_ena"
# Working folder of the Fortran drivers of reference/harness. Params files that the drivers read there (ena_abs_pars.params,
# variants/rv_*.params) name their pars files relative to it, as ../data/smsim_inputs/run_ena/<name>.pars. conftest.py
# makes it the working folder of every test, so that read_params finds those files.
HARNESS = REF.parent / "harness"
HARNESS_PARS_PREFIX = "../data/smsim_inputs/run_ena/"


def stage_pars(dest):
    """Copy the two Trms4osc pars files into dest, the run folder of a program whose params file names them without a folder."""
    for f in RUN_ENA.glob("*.pars"):
        shutil.copy(f, Path(dest) / f.name)


def stage_ena_rv_params(dest, name="ena.v2.test.params"):
    """Write ena_abs_pars.params to dest/name with the pars files named without a folder, and copy the pars files to dest.
    The Fortran run of build_gm_rv_drvr.sh had the same files in its run folder."""
    text = (REF / "ena_abs_pars.params").read_text().replace(HARNESS_PARS_PREFIX, "")
    (Path(dest) / name).write_text(text, newline="\n")
    stage_pars(dest)


def read_name_values(path):
    """Read 'name v1 v2 ...' lines. Returns {name: list of tokens}."""
    out = {}
    for line in Path(path).read_text().splitlines():
        parts = line.split(None, 1)
        out[parts[0]] = parts[1].split() if len(parts) > 1 else []
    return out
