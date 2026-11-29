"""EXSIM_DMB on physically absurd or degenerate input: Python against the gfortran build of the original.

reference/harness/exsim/extreme/make_exsim_extreme_cases.py writes about 280 params files, each a small run with
one absurd or degenerate input (one subfault, a fault of a thousand subfaults, a magnitude of -12 or 20, a site at
distance 0 or 1e4 km, the hypocentre at each corner and edge, slip weights of zero or of ratio 1e60, stress of 1e-3
and 1e5 bars, kappa 0, Q of 1 and 1e9, spreading exponents of 0 and -3, pulsing percentages of 0 and 100,
a rupture velocity of 0.001 and above the shear velocity, dt of 1e-3 and 1e5, seeds of 0, 1, 2147483646 and
negative, frequencies at 0 and above Nyquist, a low-cut corner above the high-cut, amplification tables of zeros,
an analytical pulse of 1e30 and so on). run_exsim_extreme.py runs the original on them
(reference/data/exsim/extreme_fortran/<label>/). The answer of such a run is meaningless. The test asks only that
Python gives the same text: the same screen output, the same files, the same numbers, NaN where Fortran has NaN,
Infinity where it has Infinity, ** where a field overflows, and the same end of the run (the same STOP message, or
the same last screen line before a Fortran run-time error, which is then a Python exception).

Tolerance: none. Every token of the screen text and of every file must equal the Fortran text: numbers digit for digit, NaN,
Infinity and *** as the same text. The measured largest difference over the 258 cases that run is 0. It was before: one unit of
the last printed digit, 1e-6 of the series peak for a sample of the acceleration or husid file, a noise budget of 1e-6 of the
peak times a scale for the derived quantities (FAS, PSA, PGV), and an allowance for the mean of the analytical pulse.

Undefined behaviour: run_exsim_extreme.py also runs a second build of the original (extreme_fortran/<label>/chk.txt)
with array bounds checking and with every uninitialised local variable set to a signalling NaN or a marker
integer. If that build fails where the plain build runs, or writes other files, the plain build depends on an
out-of-bounds access or an uninitialised variable, and its answer is whatever the memory held. SKIPS names these
cases with the reason. A skip is allowed only for a case whose chk.txt is not "same".
"""

import contextlib
import io
import os
import re
import shutil
import tempfile
from functools import lru_cache
from pathlib import Path

import pytest

from _exrun import tokens
from _paths import ref_names, ref_text
from exsim.params import read_params
from exsim.simulate import run_exsim

ROOT = Path(__file__).resolve().parents[3]
DATA = ROOT / "reference" / "data" / "exsim"
VARIANTS = DATA / "extreme_variants"
FORTRAN = DATA / "extreme_fortran"
CASES = [ln.strip() for ln in (ROOT / "reference" / "harness" / "exsim" / "extreme" / "extreme.cases").read_text()
         .split("\n") if ln.strip()]

# cases whose Fortran result depends on undefined behaviour: label -> reason
SKIPS = {
    "fault_lat_lon_extreme": "latitude 89.9 is beyond the 71-entry latitude table of site_coords_in_degrees: locate_d returns the last "
                             "index and alat_tbl(j+1) is read past the end of the table",
    "fault_lat_lon_flag1_pole": "latitude 90 is beyond the 71-entry latitude table: the table entry j+1 is read past the end",
    "hypo_at_far_edge": "hypocentre at x = L gives i0 = nl+1: t_arrive(i0,j0) is read outside the array",
    "hypo_beyond_fault": "hypocentre outside the fault gives i0 > nl: t_arrive(i0,j0) is read outside the array",
    "hypo_negative_large": "negative hypocentre position gives i0 < 1: t_arrive(i0,j0) is read outside the array",
    "hypo_n_zero": "no hypocentre: min_pga and max_pga are written to the psa file without ever being set (the plain build prints "
                   "0, the build that sets uninitialised locals to NaN prints NaN)",
    "stress_negative": "every end time is NaN, so imax and jmax are never set and t_arrive(imax,jmax) is read at index 0",
    "dur_slope_negative": "every end time is NaN, so imax and jmax are never set and t_arrive(imax,jmax) is read at index 0",
    "beta_negative": "every end time is NaN, so imax and jmax are never set and t_arrive(imax,jmax) is read at index 0",
    "gsprd_nsegs_zero": "zero spreading segments: rlow(1) is read from an array of size 0",
    "vrup_zero": "infinite arrival times: the number of samples is INT(Infinity), the husid array is indexed at 0 and the plain "
                 "build ends with an access violation",
    "dt_5": "dt larger than the record: the number of samples is 0, s(1) is written to an array of size 0 and the plain "
            "build ends with heap corruption",
    "dt_100": "dt larger than the record: the number of samples is 0, s(1) is written to an array of size 0",
    "dt_1e5": "dt larger than the record: the number of samples is 0, s(1) is written to an array of size 0",
    "dt_negative": "negative dt: negative sample counts, s(1) is written to an array of size 0",
    "pad_zero": "the record is shorter than the 5 s that computeResponse adds, so n = INT(dur/dt) is negative and a(n+1) is written "
                "below index 1",
    "nfreq_zero": "no response frequencies: yintrf reads xin(0)",
    "nfreq_negative": "no response frequencies: yintrf reads xin(0)",
    "crustal_no_points": "crustal table with 0 points: amplf reads afreq(0)",
    "site_no_points": "site table with 0 points: amplf reads afreq(0)",
    "dur_no_hinges": "no path-duration hinges: dur_path_cmp reads rpathdur(0)",
    "stem_long": "output stem of 150 characters: the file-name variable of 120 characters is indexed to 130",
    "dt_0.1": "response frequency 10 Hz is above Nyquist (5 Hz): its Fourier amplitude is not set by the program (the plain build "
              "prints 1.5E+18, the build with uninitialised locals set to NaN prints Infinity)",
    "dt_0.5": "response frequencies above Nyquist (1 Hz): their Fourier amplitudes are not set by the program (the two builds print "
              "different numbers)",
    "freq_above_nyquist": "response frequencies above Nyquist (25 Hz): their Fourier amplitudes are not set by the program (the "
                          "plain build stops after site 1, the other build runs both sites)",
    "freq_all_above_nyquist": "response frequencies above Nyquist (25 Hz): their Fourier amplitudes are not set by the program (the "
                              "two builds print different numbers)",
}

TIME_LINE = ("For site",)  # the elapsed-time lines of the parameters file
RUNTIME_ERROR = re.compile(r"^(At line \d+ of file|Fortran runtime error|Program received signal)")


def screen_lines(text):
    """Non-blank lines without the gfortran note on signalling floating-point flags (standard error), cut at the first
    line of a Fortran run-time error report."""
    out = []
    for ln in text.replace("\r\n", "\n").split("\n"):
        if RUNTIME_ERROR.match(ln):
            break
        if ln.strip() and not ln.startswith("Note: The following floating-point exceptions"):
            out.append(ln.rstrip())
    return out


def fortran_ended_in_runtime_error(label):
    return any(RUNTIME_ERROR.match(ln) for ln in (FORTRAN / label / "screen.txt").read_text().split("\n"))


@lru_cache(maxsize=None)
def python_run(label):
    """Run the Python program on the case in a fresh folder.

    Returns (folder, screen text, exception or None, names of the input files).
    """
    work = Path(tempfile.mkdtemp(prefix=f"exsim_x_{label}_"))
    for f in VARIANTS.glob("*"):
        if f.is_file() and (f.suffix != ".params" or f.name == label + ".params"):
            shutil.copy(f, work / f.name)
    inputs = {f.name for f in work.iterdir()}
    buf = io.StringIO()
    err = None
    cwd = os.getcwd()
    os.chdir(work)
    try:
        with contextlib.redirect_stdout(buf):
            try:
                p = read_params(f"{label}.params", read_amps=False)
                run_exsim(p, outdir=".")
            except Exception as e:  # noqa: BLE001  (a STOP, or the Python form of a run-time error)
                err = e
    finally:
        os.chdir(cwd)
    return work, buf.getvalue(), err, inputs


def compare(got, want, what, max_report=8):
    """Token by token, exact: every token of Python must equal the Fortran text, including NaN, Infinity and ***."""
    bad = []
    if len(got) != len(want):
        bad.append(f"{len(got)} lines in Python, {len(want)} in Fortran")
    for n, (a, b) in enumerate(zip(got, want), 1):
        if len(a) != len(b):
            bad.append(f"line {n}: {len(a)} tokens in Python, {len(b)} in Fortran: {a[:5]} / {b[:5]}")
            continue
        for k, (x, y) in enumerate(zip(a, b)):
            if x != y:
                bad.append(f"line {n} token {k}: Python {x!r}, Fortran {y!r}")
    assert not bad, f"{what}: {len(bad)} differences, first: " + " | ".join(bad[:max_report])


def written_files(work, inputs):
    return sorted(f.name for f in work.iterdir() if f.is_file() and f.name not in inputs)


@pytest.mark.parametrize("label", CASES)
def test_extreme_case(label):
    ref = FORTRAN / label
    if label in SKIPS:
        assert (ref / "chk.txt").read_text().strip() != "same", f"{label} is skipped but its chk run is clean"
        pytest.skip(SKIPS[label])
    assert (ref / "status.txt").read_text().strip() != "timeout", f"{label}: the Fortran run timed out"
    work, screen, err, inputs = python_run(label)
    want_screen = screen_lines((ref / "screen.txt").read_text())[1:]  # the first line is the prompt
    got_screen = screen_lines(screen)
    assert got_screen == want_screen, f"{label}: screen text differs"

    if fortran_ended_in_runtime_error(label):
        assert err is not None, f"{label}: Fortran stopped with a run-time error, Python ran to the end"
    elif err is not None:
        from smsim.fortran_io import FortranStop, FortranValueError
        assert isinstance(err, (FortranStop, FortranValueError)), f"{label}: unexpected {err!r}"

    ref_files = sorted(n for n in ref_names(ref) if n not in ("screen.txt", "status.txt", "chk.txt"))
    got_files = written_files(work, inputs)
    assert got_files == ref_files, f"{label}: files written: Python {got_files}, Fortran {ref_files}"
    for name in ref_files:
        want = tokens(ref_text(ref / name, encoding="latin-1"), TIME_LINE)
        got = tokens((work / name).read_text(encoding="latin-1"), TIME_LINE)
        compare(got, want, f"{label}/{name}")
