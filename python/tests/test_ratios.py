"""ratios_of_loop_program_output: smsim/ratios.py and examples/ratios_of_loop_program_output.py against the gfortran
build of the original program (reference/harness/build_ratios.sh).

The column files that the program reads were written by the Fortran loop programs tmrsk_loop_rv_drvr (less and full
output, pga and pgv rows, NaN rows), tmrsk_loop_td_drvr and fmrsk_loop_fas_drvr, plus hand-made files for the
list-directed read (commas, null values, r*c, "/", short records, D exponents, NaN, Infinity, a bad token) and for
the output edge cases (numsrc over 99, ratios that overflow the f9.4 field, y_f1 < 0).

Every output file is compared token by token and must be identical: the ratios are single-precision divisions on
the same inputs, so no tolerance is needed. Screen messages of the program are compared after collapsing blanks.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from smsim.fortran_io import FortranRuntimeError, Records, StopRun  # noqa: E402
from smsim.ratios import ratio_row, run  # noqa: E402

HARNESS = Path(__file__).resolve().parents[2] / "reference" / "harness"
DATA = HARNESS.parent / "data" / "ratios"
CTLS = sorted(p.stem for p in (HARNESS / "ratios_ctl").glob("*.ctl"))
RUNTIME_ERRORS = {"r_nofile1", "r_nofile2"}
STOPS = {"r_badprog", "r_prog0", "r_baddate"}
VALUE_ERRORS = set()  # none: cases with undefined Fortran behaviour are not in the test set


def squash(text):
    return " ".join(text.split())


def read_tokens(path):
    return [ln.split() for ln in Path(path).read_text().splitlines()]


@pytest.mark.parametrize("name", CTLS)
def test_case(name, tmp_path, capsys):
    fo = DATA / name
    assert fo.is_dir(), "run reference/harness/build_ratios.sh first"
    for f in (DATA / "inputs").iterdir():
        (tmp_path / f.name).write_bytes(f.read_bytes())
    (tmp_path / f"{name}.ctl").write_bytes((HARNESS / "ratios_ctl" / f"{name}.ctl").read_bytes())
    lines = []
    err = None
    try:
        run(f"{name}.ctl", tmp_path, out=lines.append)
    except (StopRun, FortranRuntimeError) as e:
        err = e
    screen = squash((fo / "screen.txt").read_text())
    if name in STOPS:
        assert isinstance(err, StopRun)
        assert squash(str(err)) in screen
    elif name in RUNTIME_ERRORS:
        assert isinstance(err, FortranRuntimeError)
        assert "End of file" in screen
    else:
        assert err is None, repr(err)
    for ln in lines:
        assert squash(ln) in screen
    inputs = {f.name for f in (DATA / "inputs").iterdir()}
    expected = sorted(f.name for f in fo.iterdir() if f.name not in inputs | {f"{name}.ctl", "screen.txt"})
    mine = sorted(f.name for f in tmp_path.iterdir() if f.name not in inputs | {f"{name}.ctl"})
    assert mine == expected
    for fname in expected:
        py, ft = read_tokens(tmp_path / fname), read_tokens(fo / fname)
        assert py == ft, f"{name}/{fname}"


def test_cases_cover_every_branch():
    """The Fortran outputs of the cases contain what each branch writes."""
    def out(name):
        return (DATA / name / f"{name}.out").read_text()

    assert "Infinity" in out("r_hm_edge") and "NaN" in out("r_hm_edge") and "**" in out("r_hm_edge")
    assert "-999.0000" in out("r_hm_edge")
    assert "9.999" in out("r_fas_d")  # which_program = 3 sets damp = 9.999
    assert "NaN" in out("r_rv_pga")  # pga and pgv rows (per <= 0) with NaN intensity measures
    assert "per_f2, per_f1" in (DATA / "r_per_mismatch" / "screen.txt").read_text()
    assert "m_f2, m_f1" in (DATA / "r_m_mismatch" / "screen.txt").read_text()
    assert "rjb_f2, rjb_f1" in (DATA / "r_rjb_mismatch" / "screen.txt").read_text()
    assert "rps_f2, rps_f1" in (DATA / "r_rps_mismatch" / "screen.txt").read_text()


def test_listread_matches_fortran():
    """READ(unit,*,iostat=status) (dum(i), i=1,6) on odd records, one read per block of the Fortran output."""
    blocks = (DATA / "listread.txt").read_text().splitlines()
    r = Records.from_file(HARNESS / "ratios_ctl" / "listread_in.txt")
    r.skip(0)
    r.skip(-3)
    n = 0
    for i in range(0, len(blocks), 2):
        head = blocks[i].split()
        k, status = int(head[1]), int(head[3])
        want = [float(x) for x in blocks[i + 1].split()]
        got, ok = r.read_reals(6)
        assert (status == 0) == ok, f"read {k}"
        for g, w in zip(got[:6], want):
            assert (g != g and w != w) or np.float32(g) == np.float32(w), f"read {k}: {got} vs {want}"
        n += 1
    assert n == 15


def test_skip_past_end_raises():
    r = Records.from_file(HARNESS / "ratios_ctl" / "listread_in.txt")
    with pytest.raises(EOFError):
        r.skip(1000)


def test_ratio_row():
    a = {"y": 3.0}
    assert ratio_row(a, {"y": 2.0}) == (1.5, pytest.approx(0.6666667, rel=1e-6), 2.25, pytest.approx(0.4444444, rel=1e-6))
    assert ratio_row({"y": -1.0}, {"y": 2.0}) == (-999.0,) * 4
