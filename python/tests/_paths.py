"""Locations of the Fortran sources, the Fortran run folders and the compiler, read from environment variables.

SMSIM_FORTRAN_DIR   Boore's SMSIM folder (the one that holds source_code, run_ena, params_and_pars_files, build_gfortran).
EXSIM_FORTRAN_DIR   Boore's EXSIM_DMB folder (the one that holds exsim_dmb.for and run_check).
GFORTRAN            Path of the gfortran executable. Its folder is put on PATH where a test runs a Fortran executable.

Defaults, tried in this order when the variable is not set: <repository>/fortran/smsim (or exsim_dmb), then
<repository>/../05_boore_software/smsim (or exsim_dmb), the layout of the development machine. gfortran
defaults to the first one on PATH.

The original Fortran sources are not part of the repository. A test that needs one of these folders when it is absent
is skipped, with a reason that names the variable. Set SMSIM_REQUIRE_FORTRAN=1 to make such a test fail instead.
Tests that read only reference/data/ do not use this module and run without the sources.
"""

import os
import shutil
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]


class _Absent:
    """Stands for a path below a missing Fortran folder. Building longer paths with / works. Any use that needs the
    file system (str, open, glob, exists ...) skips the running test, or fails it if SMSIM_REQUIRE_FORTRAN is set."""

    def __init__(self, var, path):
        self._var, self._path = var, Path(path)

    def _stop(self):
        msg = (f"the Fortran folder {self._path} does not exist: set the environment variable {self._var} to the folder "
               f"of Boore's distribution (see README.md, 'Running the tests')")
        if os.environ.get("SMSIM_REQUIRE_FORTRAN"):
            pytest.fail(msg, pytrace=False)
        pytest.skip(msg)

    def __truediv__(self, other):
        return _Absent(self._var, self._path / other)

    def __repr__(self):
        return f"<missing {self._var}: {self._path}>"

    def __fspath__(self):
        self._stop()

    def __str__(self):
        self._stop()

    def __getattr__(self, name):
        if name.startswith("__"):
            raise AttributeError(name)
        self._stop()

    def __iter__(self):
        self._stop()


def _folder(var, *defaults):
    env = os.environ.get(var)
    if env:
        p = Path(env)
        return p if p.is_dir() else _Absent(var, p)
    for d in defaults:
        if d.is_dir():
            return d
    return _Absent(var, defaults[0])


SMSIM_FORTRAN_DIR = _folder("SMSIM_FORTRAN_DIR", REPO / "fortran" / "smsim",
                            REPO.parent / "05_boore_software" / "smsim")
EXSIM_FORTRAN_DIR = _folder("EXSIM_FORTRAN_DIR", REPO / "fortran" / "exsim_dmb",
                            REPO.parent / "05_boore_software" / "exsim_dmb")


def gfortran_path():
    """The gfortran executable (GFORTRAN or the first on PATH) as a string, or None."""
    return os.environ.get("GFORTRAN") or shutil.which("gfortran")


def gfortran_bin_dir():
    """Folder of gfortran, to be put on PATH so that Fortran executables find the runtime DLLs. Skips the test if gfortran is unknown."""
    g = gfortran_path()
    if not g:
        msg = "gfortran not found: set the environment variable GFORTRAN to the path of gfortran"
        if os.environ.get("SMSIM_REQUIRE_FORTRAN"):
            pytest.fail(msg, pytrace=False)
        pytest.skip(msg)
    return str(Path(g).parent)


# ---------------------------------------------------------------------------------------------------------------
# Reference files over 20 MB are stored compressed so that no file of the repository is large: <name>.gz, or, when that is
# still over 20 MB, two or more parts <name>.part1.gz, <name>.part2.gz ... (each the gzip of a run of whole lines; the
# decompressed parts joined in order are the file). These helpers read a reference file under its plain name whether it
# is stored plain or compressed.
# ---------------------------------------------------------------------------------------------------------------
import gzip  # noqa: E402
import re as _re  # noqa: E402

_PART = _re.compile(r"\.part\d+\.gz$")


def ref_bytes(path):
    p = Path(path)
    if p.exists():
        return p.read_bytes()
    gz = Path(str(p) + ".gz")
    if gz.exists():
        return gzip.decompress(gz.read_bytes())
    parts = sorted(p.parent.glob(p.name + ".part*.gz"), key=lambda q: int(_re.search(r"part(\d+)", q.name).group(1)))
    if not parts:
        raise FileNotFoundError(path)
    return b"".join(gzip.decompress(q.read_bytes()) for q in parts)


def ref_text(path, encoding="utf-8", errors="strict"):
    return ref_bytes(path).decode(encoding, errors)


def ref_names(folder):
    """Names of the files of a reference folder, without the .gz or .partN.gz suffix (each name once)."""
    out = []
    for f in Path(folder).iterdir():
        if not f.is_file():
            continue
        n = _PART.sub("", f.name)
        n = n[:-3] if n.endswith(".gz") else n
        if n not in out:
            out.append(n)
    return out
