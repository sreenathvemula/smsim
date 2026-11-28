"""COVERAGE.md is complete and current.

Every program and subprogram of every .for and .FOR file in smsim/source_code/ has a row for its file (the routines of
ff_subprograms.for and rv_subs.for included); every row names a Python function that exists and tests that exist; the
file on disk is what coverage_data.py writes.
"""

import importlib
import re
from pathlib import Path

import pytest

from _ref import SMSIM
from coverage_data import GET_PARAMS_BRANCHES, ROWS, render

PY = Path(__file__).resolve().parents[1]
TESTS = Path(__file__).resolve().parent
SRC = SMSIM / "source_code"

_UNIT = re.compile(
    r"^\s*(?:(?:real|integer|double\s+precision|logical|complex|character)(?:\*\d+)?\s+)?(program|subroutine|function)\s+(\w+)",
    re.I)


def fortran_units(path):
    """Names (lower case) of the programs, subroutines and functions of a fixed-form source file."""
    names = []
    for ln in path.read_text(errors="replace").splitlines():
        if not ln.strip() or ln[0] in "*cC!" or ln.lstrip().startswith("!"):
            continue
        m = _UNIT.match(ln.split("!")[0])
        if m:
            names.append(m.group(2).lower())
    return names


SOURCE_FILES = sorted(p for p in SRC.iterdir() if p.suffix.lower() == ".for")


def test_no_unported_list_remains():
    assert not (PY / "UNPORTED.md").exists()


def test_no_other_coverage_file_remains():
    assert sorted(p.name for p in PY.glob("COVERAGE*.md")) == ["COVERAGE.md", "COVERAGE_exsim.md"]


def test_coverage_file_is_current():
    assert (PY / "COVERAGE.md").read_text(encoding="utf-8") == render()


def test_every_fortran_routine_has_a_row_for_its_file():
    covered = {(r[0].lower(), f) for r in ROWS for f in r[1].split(", ")}
    assert len(SOURCE_FILES) >= 40
    total, missing = 0, []
    for path in SOURCE_FILES:
        for name in fortran_units(path):
            total += 1
            if (name, path.name) not in covered:
                missing.append(f"{name} ({path.name})")
    assert total >= 260
    assert missing == [], f"routines without a row: {missing}"


def test_no_row_names_a_routine_that_is_not_in_its_file():
    units = {p.name: set(fortran_units(p)) for p in SOURCE_FILES}
    bad = [f"{r[0]} ({f})" for r in ROWS for f in r[1].split(", ") if r[0].lower() not in units.get(f, set())]
    assert bad == [], f"rows for routines that are not in the file: {bad}"


def python_function(ref):
    if ref.startswith("examples/"):
        path, name = ref.split(": ")
        assert re.search(rf"^def {name}\(", (PY / path).read_text(), re.M), ref
        return
    parts = ref.split(".")
    for k in range(len(parts) - 1, 0, -1):
        try:
            obj = importlib.import_module(".".join(parts[:k]))
        except ModuleNotFoundError:
            continue
        for attr in parts[k:]:
            obj = getattr(obj, attr)
        assert callable(obj)
        return
    raise AssertionError(f"cannot import {ref}")


def test_python_functions_exist():
    for name, _, py, _ in ROWS:
        python_function(py)


def check_tests(tests, what):
    assert tests, what
    for t in tests.split(", "):
        f, _, fn = t.partition("::")
        text = (TESTS / f).read_text()
        assert re.search(rf"^def {fn}\(", text, re.M) or re.search(rf"^    def {fn}\(", text, re.M), f"{what}: {t}"


@pytest.mark.parametrize("row", ROWS, ids=[f"{i}-{r[0]}" for i, r in enumerate(ROWS)])
def test_every_row_names_existing_tests(row):
    check_tests(row[3], row[0])


@pytest.mark.parametrize("branch", GET_PARAMS_BRANCHES, ids=[str(i) for i in range(len(GET_PARAMS_BRANCHES))])
def test_every_get_params_branch_names_existing_tests(branch):
    check_tests(branch[1], branch[0])
