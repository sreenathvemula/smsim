"""smsim.crustal_amps against crustal_amps_interpolate.for and crustal_amps_interpolate_function.for.

References (run reference/harness/build_standalone.sh):
  reference/data/crustal_amps_fn.txt     function on a frequency grid, all four interpolation types
  reference/data/crustal_amps_runs/      the original program run on the control files c_<case>.ctl
"""

import shutil
from pathlib import Path

import numpy as np
import pytest

from smsim.crustal_amps import crustal_amps_interpolate_function, run_crustal_amps_interpolate
from smsim.fortran_io import Records
from _ref import REF

F = np.float32
RUNS = REF / "crustal_amps_runs"
CASES = [ln.split() for ln in (REF / "crustal_amps_cases.list").read_text().split("\n") if ln.strip()]


def _table(name):
    rec = Records.from_file(RUNS / name)
    rec.skipcmnt()
    (n,) = rec.read_list("i")
    rows = [rec.read_list("ff") for _ in range(n)]
    return np.array([r[0] for r in rows], dtype=F), np.array([r[1] for r in rows], dtype=F)


def test_function_all_types_and_tables():
    tabs = {1: _table("amps_a.txt"), 2: _table("amps_b.txt"), 3: _table("amps_c.txt")}
    rows = [ln.split() for ln in (REF / "crustal_amps_fn.txt").read_text().split("\n") if ln.startswith("CAF")]
    assert len(rows) == 2128
    for r in rows:
        it, ityp, f, ref = int(r[1]), int(r[2]), F(float(r[3])), F(float(r[4]))
        famp, amp = tabs[it]
        got = crustal_amps_interpolate_function(f, famp, amp, ityp)
        assert got == ref, (it, ityp, f, got, ref)


def test_function_ends_and_bad_type():
    famp = np.array([1.0, 2.0, 4.0], dtype=F)
    amp = np.array([3.0, 5.0, 4.0], dtype=F)
    assert crustal_amps_interpolate_function(0.5, famp, amp, 1) == 3.0
    assert crustal_amps_interpolate_function(1.0, famp, amp, 4) == 3.0
    assert crustal_amps_interpolate_function(4.0, famp, amp, 2) == 4.0
    assert crustal_amps_interpolate_function(9.0, famp, amp, 3) == 4.0
    with pytest.raises(ValueError):
        crustal_amps_interpolate_function(1.5, famp, amp, 5)


@pytest.mark.parametrize("name,expect", CASES, ids=[c[0] for c in CASES])
def test_program_output_matches_fortran(name, expect, tmp_path):
    for t in RUNS.glob("amps_*.txt"):
        shutil.copy(t, tmp_path / t.name)
    ctl = tmp_path / f"c_{name}.ctl"
    shutil.copy(RUNS / f"c_{name}.ctl", ctl)
    out_name = f"out_{name}.txt"
    ref_file = RUNS / out_name
    if expect == "stop":
        assert not ref_file.exists()
        with pytest.raises(ValueError):
            run_crustal_amps_interpolate(ctl, tmp_path)
        assert not (tmp_path / out_name).exists()
        return
    if expect == "interp5":
        with pytest.raises(ValueError):
            run_crustal_amps_interpolate(ctl, tmp_path)
    else:
        res = run_crustal_amps_interpolate(ctl, tmp_path)
        assert len(res["freq"]) == int(ref_file.read_text().splitlines()[4].split()[-1])
    ref = ref_file.read_text().splitlines()
    got = (tmp_path / out_name).read_text().splitlines()
    assert len(got) == len(ref)
    # Whole file token by token, and the line layout (blanks inside the lines).
    assert " ".join(got).split() == " ".join(ref).split()
    assert got == ref


def test_program_requires_valid_frequency_line(tmp_path):
    """The shipped control file puts 0.005 100 50 where nfreqs, freq_start, freq_stop belong. The
    Fortran program ends with a run time error (nfreqs = 0.005 is not an integer; checked by running
    it on this change of c_ca_01.ctl), and Python raises ValueError."""
    for t in RUNS.glob("amps_*.txt"):
        shutil.copy(t, tmp_path / t.name)
    text = (RUNS / "c_ca_01.ctl").read_text().replace("50 0.005 100", "0.005 100 50")
    ctl = tmp_path / "bad.ctl"
    ctl.write_text(text)
    with pytest.raises(ValueError):
        run_crustal_amps_interpolate(ctl, tmp_path)


def test_example_script_writes_the_same_file(tmp_path):
    import subprocess
    import sys

    for t in RUNS.glob("amps_*.txt"):
        shutil.copy(t, tmp_path / t.name)
    shutil.copy(RUNS / "c_ca_07.ctl", tmp_path / "crustal_amps_interpolate.ctl")
    script = Path(__file__).resolve().parents[1] / "examples" / "crustal_amps_interpolate.py"
    out = subprocess.run([sys.executable, str(script)], capture_output=True, text=True, cwd=tmp_path)
    assert out.returncode == 0, out.stderr
    assert (tmp_path / "out_ca_07.txt").read_text().splitlines() == (RUNS / "out_ca_07.txt").read_text().splitlines()
    missing = subprocess.run([sys.executable, str(script), "nope.ctl"], capture_output=True, text=True, cwd=tmp_path)
    assert missing.returncode == 1 and "DOES NOT EXIST" in missing.stdout


def test_tables_larger_than_the_fortran_arrays_are_read_and_used(tmp_path):
    """Fortran holds 2000 table points and 10000 output frequencies. The port sizes both from the input:
    a table of 2501 points with amp = 2 f, interpolated linearly at 10001 output frequencies, gives amp = 2 f."""
    n = 2501
    (tmp_path / "big.txt").write_text("!h\n %d\n" % n + "".join(f" {i + 1.0} {2.0 * (i + 1)}\n" for i in range(n)))
    base = (RUNS / "c_ca_01.ctl").read_text()
    ctl = base.replace("amps_a.txt", "big.txt").replace("50 0.005 100", "10001 1.5 2000")
    (tmp_path / "a.ctl").write_text(ctl)
    run_crustal_amps_interpolate(tmp_path / "a.ctl", tmp_path)
    rows = [ln.split() for ln in (tmp_path / "out_ca_01.txt").read_text().splitlines() if not ln.startswith("!")][1:]
    assert len(rows) == 10001
    f = np.array([float(r[0]) for r in rows])
    amp = np.array([float(r[2]) for r in rows])
    assert f[0] == pytest.approx(1.5, rel=1e-6) and f[-1] == pytest.approx(2000.0, rel=1e-6)
    np.testing.assert_allclose(amp, 2.0 * f, rtol=1e-4)  # the file has five significant digits
    assert crustal_amps_interpolate_function(1234.5, np.arange(1, n + 1, dtype=F), 2.0 * np.arange(1, n + 1, dtype=F), 1)         == F(2469.0)
