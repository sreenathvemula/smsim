"""COVERAGE_exsim.md is complete and current.

Every program, subroutine and function of exsim_dmb.for, exsim_dmb_included_subprograms.for and the .for files that
the latter includes (icmpmx.for and rdrvaa.for, in the SMSIM source folder) has a row for its file. Every row names a
routine of its file, Python functions that exist and tests that exist. The part files of the coverage list are gone.
"""

import importlib
import re
from pathlib import Path

import pytest

PY = Path(__file__).resolve().parents[2]
TESTS = Path(__file__).resolve().parent
from _paths import EXSIM_FORTRAN_DIR as EXSIM_SRC, SMSIM_FORTRAN_DIR  # noqa: E402

SMSIM_SRC = SMSIM_FORTRAN_DIR / "source_code"
LIST = PY / "COVERAGE_exsim.md"

_UNIT = re.compile(
    r"^\s*(?:(?:real|integer|double\s+precision|logical|complex|character)(?:\*\d+)?\s+)?(program|subroutine|function)\s+(\w+)",
    re.I)
_INCLUDE = re.compile(r"^\s*include\s+'([^']+\.for)'", re.I)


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


def source_files():
    """The two EXSIM files and the .for files they include, found in the EXSIM or the SMSIM source folder."""
    found = [EXSIM_SRC / "exsim_dmb.for", EXSIM_SRC / "exsim_dmb_included_subprograms.for"]
    for path in list(found):
        for ln in path.read_text(errors="replace").splitlines():
            m = _INCLUDE.match(ln)
            if m and m.group(1) not in [f.name for f in found]:
                for folder in (EXSIM_SRC, SMSIM_SRC):
                    if (folder / m.group(1)).exists():
                        found.append(folder / m.group(1))
                        break
                else:
                    raise AssertionError(f"included file {m.group(1)} not found")
    return found


def table_rows():
    """The rows of the first table of the list, under the heading Routines: (routine, file, python, tests)."""
    text = LIST.read_text(encoding="utf-8")
    start = text.index("\n## Routines\n")
    end = text.index("\n## ", start + 1)
    rows = []
    for ln in text[start:end].splitlines():
        if not ln.startswith("|") or ln.startswith("|---") or ln.startswith("| Fortran routine"):
            continue
        cells = [c.strip() for c in ln.strip().strip("|").split(" | ")]
        assert len(cells) == 4, ln
        rows.append((cells[0], cells[1], cells[2].split(", "), cells[3].split("<br>")))
    return rows


ROWS = table_rows()
FILES = source_files()


def python_function(ref):
    if ref.startswith("examples/"):
        path, name = ref.split("::")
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
        assert callable(obj), ref
        return
    raise AssertionError(f"cannot import {ref}")


def test_the_part_files_are_gone():
    assert LIST.exists()
    assert not list(PY.glob("COVERAGE_exsim_part*.md"))


def test_the_source_files_are_the_expected_ones():
    assert [f.name for f in FILES] == ["exsim_dmb.for", "exsim_dmb_included_subprograms.for", "icmpmx.for", "rdrvaa.for"]
    assert sum(len(fortran_units(f)) for f in FILES) >= 60


def test_every_fortran_routine_has_a_row_for_its_file():
    covered = {(r[0].lower(), f.strip()) for r in ROWS for f in r[1].split(",")}
    missing = [f"{name} ({path.name})" for path in FILES for name in fortran_units(path) if (name, path.name) not in covered]
    assert missing == [], f"routines without a row: {missing}"


def test_no_row_names_a_routine_that_is_not_in_its_file():
    units = {p.name: set(fortran_units(p)) for p in FILES}
    bad = [f"{r[0]} ({f})" for r in ROWS for f in r[1].split(", ") if r[0].lower() not in units.get(f, set())]
    assert bad == [], f"rows for routines that are not in the file: {bad}"


def test_no_routine_has_two_rows():
    keys = [(r[0].lower(), r[1]) for r in ROWS]
    assert len(keys) == len(set(keys))


@pytest.mark.parametrize("row", ROWS, ids=[r[0] for r in ROWS])
def test_every_row_names_existing_python_functions(row):
    assert row[2] != [""], row[0]
    for ref in row[2]:
        python_function(ref)


@pytest.mark.parametrize("row", ROWS, ids=[r[0] for r in ROWS])
def test_every_row_names_existing_tests(row):
    assert row[3] != [""], f"{row[0]} has no test"
    for t in row[3]:
        f, sep, fn = t.partition("::")
        assert sep and f.endswith(".py"), f"{row[0]}: {t}"
        text = (TESTS / f).read_text()
        assert re.search(rf"^(?:    )?def {fn}\(", text, re.M), f"{row[0]}: {t}"
