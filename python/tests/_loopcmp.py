"""Shared helpers for the loop-driver tests (test_tmrsk_rv.py and the others).

run_case(module, group, name, tmp_path)   copies the shared inputs and the control file loops_ctl/<group>/<name>.ctl
                                          into tmp_path, runs module.run(name + ".ctl", tmp_path) and returns the
                                          exception it raised (a StopRun for a Fortran STOP) or None
fortran_dir(group, name)                  reference/data/loops/<group>/<name>/ with what the Fortran program wrote
output_files(group, name)                 names of the files the Fortran program wrote (not inputs, not screen.txt)
compare_text(py, fo, rtol, col_rtol)      token-by-token comparison of two text files
compare_case(...)                         every output file of a case

Comparison rule. Lines are compared after dropping the ones that hold the date, the start time and elapsed
times. Two tokens are equal if the text is the same, or if both are numbers that differ by at most
max(rtol * |fortran value|, PRINT_ULPS units of the last printed digit of the Fortran token). rtol is one number or a
function of the token position (col_rtol(line_tokens, k)). With the float32 integration the loop programs agree with
Fortran in every file to one unit of the last printed digit (measured 2026-11-28 over all cases of test_tmrsk_rv.py,
test_tsk_rv.py, test_sea22_rv.py and test_extreme_rv_drivers.py: the number of such tokens is a few tens per program, of
several thousand), so rtol is 0 and the allowance is PRINT_ULPS = 1 unit (1.001 for the float noise of the decimal difference).
"""

import shutil
import sys
from pathlib import Path

HARNESS = Path(__file__).resolve().parents[2] / "reference" / "harness"
CTL = HARNESS / "loops_ctl"
DATA = HARNESS.parent / "data" / "loops"
EXAMPLES = Path(__file__).resolve().parents[1] / "examples"
SKIP = (" Time Start", " Date:", " Total elapsed", " Elapsed time")
PRINT_ULPS = 1.001  # units of the last printed digit that two printed numbers may differ by (measured maximum 1.0)
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))


def load_example(name):
    import importlib.util

    spec = importlib.util.spec_from_file_location(f"example_{name}", EXAMPLES / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def fortran_dir(group, name):
    return DATA / group / name


def output_files(group, name):
    d = fortran_dir(group, name)
    inputs = {f.name for f in (CTL / "inputs").iterdir()}
    skip = inputs | {name + ".ctl", "screen.txt"}
    return sorted(f.name for f in d.iterdir() if f.name not in skip)


def run_case(module, group, name, tmp_path, extra_inputs=()):
    for f in (CTL / "inputs").iterdir():
        shutil.copy(f, tmp_path)
    shutil.copy(CTL / group / f"{name}.ctl", tmp_path)
    try:
        module.run(f"{name}.ctl", tmp_path)
    except Exception as e:  # noqa: BLE001  (a StopRun, or a failure the test reports)
        return e
    return None


def ulp(tok):
    """Value of one unit in the last printed digit of a Fortran number token."""
    if "E" in tok.upper():
        mant, exp = tok.upper().split("E")
        nd = len(mant.split(".")[1]) if "." in mant else 0
        return 10.0 ** (int(exp) - nd)
    if "." in tok:
        return 10.0 ** -len(tok.split(".")[1])
    return 1.0


def _num(tok):
    try:
        return float(tok.replace("D", "E").replace("d", "e"))
    except ValueError:
        return None


def keep(lines):
    return [ln for ln in lines if not ln.startswith(SKIP)]


def compare_text(py_text, fo_text, rtol=0.0, col_rtol=None, what=""):
    py, fo = keep(py_text.splitlines()), keep(fo_text.splitlines())
    assert len(py) == len(fo), f"{what}: {len(py)} lines in Python, {len(fo)} in Fortran"
    for n, (a, b) in enumerate(zip(py, fo), 1):
        ta, tb = a.split(), b.split()
        assert len(ta) == len(tb), f"{what} line {n}: {len(ta)} tokens in Python, {len(tb)} in Fortran\n{a}\n{b}"
        for k, (x, y) in enumerate(zip(ta, tb)):
            if x == y:
                continue
            xv, yv = _num(x), _num(y)
            assert xv is not None and yv is not None, f"{what} line {n} token {k}: Python {x!r}, Fortran {y!r}\n{a}\n{b}"
            if "." not in x and "." not in y and "E" not in x.upper() and "E" not in y.upper():
                raise AssertionError(f"{what} line {n} token {k}: integers differ, Python {x}, Fortran {y}")
            r = col_rtol(tb, k) if col_rtol else rtol
            tol = max(r * abs(yv), PRINT_ULPS * ulp(y))
            assert abs(xv - yv) <= tol, f"{what} line {n} token {k}: Python {x}, Fortran {y} (tolerance {tol:.3g})"


def compare_case(group, name, tmp_path, rtol_for_file, require_same_files=True):
    """Compare every file the Fortran program wrote. rtol_for_file(fname) -> rtol or (rtol, col_rtol)."""
    fo_dir = fortran_dir(group, name)
    names = output_files(group, name)
    if require_same_files:
        inputs = {f.name for f in (CTL / "inputs").iterdir()}
        mine = sorted(f.name for f in Path(tmp_path).iterdir() if f.name not in inputs and f.name != f"{name}.ctl")
        assert mine == names, f"files written: Python {mine}, Fortran {names}"
    for fname in names:
        spec = rtol_for_file(fname)
        rtol, col = spec if isinstance(spec, tuple) else (spec, None)
        compare_text((Path(tmp_path) / fname).read_text(), (fo_dir / fname).read_text(), rtol, col,
                     what=f"{name}/{fname}")


# Column-file tolerance by token position: none beyond PRINT_ULPS units of the last printed digit. Before the float32
# integration the four spectral moments (columns 36-39), which are adaptive integrals (odeint, eps_int = 1e-5), differed between
# Python (float64) and Fortran (float32) by up to 4e-4 because the two take different step sequences, psa, psv, sd and gmim
# (columns 12-17) by up to 9e-4, deltay (column 40) by up to 6e-3 (it is sqrt(1 - m1^2/(m0 m2)), which amplifies a moment
# error by 1/(2 (1 - m1^2/(m0 m2)))), and the DK80 peak factor (column 41) and avib_lp99 (column 30) inherit that. The Wood-Anderson
# and WWSSN-SP cases (periods -2 and -3) still differed by 6e-5 until the complex-arithmetic spectrum was in float32. Now the
# moments are equal (tests/test_rv_trace.py), so these columns have no tolerance of their own.
def rv_col_rtol(tokens, k):
    """Relative tolerance of token k of a data line of the column file of the random-vibration loop drivers: 0."""
    return 0.0


def sea_col_rtol(tokens, k):
    """As rv_col_rtol for the Sea22 driver: 0."""
    return 0.0
