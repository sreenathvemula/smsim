"""The whole EXSIM_DMB program (examples/exsim_dmb.py, exsim.simulate) against the original Fortran.

reference/harness/exsim/build_exsim_dmb.sh compiles exsim_dmb.for with gfortran and runs it on the small
variants of make_exsim_dmb_cases.py (about 70 params files that switch on every option of the program:
site coordinates, hypocentre, slip weight, rise time, dynamic corner frequency, scale factor, window,
analytical pulse, kappa and fmax, averaging, output, Q, spreading, duration, Wells and Coppersmith,
amplification files, low-cut filter, run lengths and the STOP cases). Each test runs the Python program on
the same params file and compares the screen output and every output file with the Fortran ones, token by token,
apart from the elapsed-time lines of the parameters file.

Tolerance: none. Every token of every file, and every line of screen output, must equal the Fortran text (the largest measured
difference is 0). The program computes in float32 in the Fortran order of operations and calls the same C-runtime functions
(smsim.f32math), so each stage equals the stage dumps of the instrumented Fortran bit for bit (test_exsim_dmb_stages.py).
"""

import pytest

from _exrun import CASES, FORTRAN, TIME_LINE, compare_tokens, python_run, tokens

STOP_CASES = [c for c in CASES if c.startswith("stop_")]
RUN_CASES = [c for c in CASES if not c.startswith("stop_")]


def _screen_lines(text):
    """Non-blank lines without the gfortran run-time note about signalling floating-point flags (stderr)."""
    return [ln.rstrip() for ln in text.replace("\r\n", "\n").split("\n")
            if ln.strip() and not ln.startswith("Note: The following floating-point exceptions")]


def _compare_dir(label, work):
    ref_dir = FORTRAN / label
    ref_files = sorted(f.name for f in ref_dir.glob("run_*"))
    got_files = sorted(f.name for f in work.glob("run_*"))
    assert got_files == ref_files, f"files written: Python {got_files}, Fortran {ref_files}"
    for name in ref_files:
        want = tokens((ref_dir / name).read_text(), TIME_LINE)
        got = tokens((work / name).read_text(), TIME_LINE)
        compare_tokens(got, want, f"{label}/{name}")


@pytest.mark.parametrize("label", CASES)
def test_screen_output(label):
    work, screen, err = python_run(label)
    want = _screen_lines((FORTRAN / label / "screen.txt").read_text())[1:]  # the first line is the prompt
    assert _screen_lines(screen) == want


@pytest.mark.parametrize("label", RUN_CASES)
def test_output_files(label):
    work, screen, err = python_run(label)
    assert err is None, repr(err)
    _compare_dir(label, work)


@pytest.mark.parametrize("label", STOP_CASES)
def test_stop_cases(label):
    """A STOP of the Fortran program: the Python run ends with FortranStop, after the same screen text and files."""
    from smsim.fortran_io import FortranStop
    work, screen, err = python_run(label)
    assert isinstance(err, FortranStop), repr(err)
    _compare_dir(label, work)
