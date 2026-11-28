"""The NSTACK branch of the Fortran-exact sort2: `if(jstack.gt.NSTACK)pause 'NSTACK too small in sort2'`.

With NSTACK = 50 the branch needs about 3e8 keys (the stack keeps the larger partition and the loop continues
with the smaller one, so it holds about log2(n/8) pairs), too many for Fortran drivers here and for Python.
The branch is therefore tested with a smaller NSTACK on both sides, with nothing else changed:
  - Fortran: harness/test_sort2_nstack.for built against a copy of sort2 whose PARAMETER (M=7,NSTACK=50) has
    another NSTACK (build_ff_rv.sh, outputs in reference/data/ff_rv/sort2_ns<NSTACK>_<n>_<kind>.*).
  - Python: the source of the port (found by searching smsim for the sort2 that has NSTACK) with the constant
    `M, NSTACK = 7, 50` replaced, compiled in the namespace of its module.
For every NSTACK from 2 to 14 and ten input arrays (distinct keys, many ties, ascending, descending) the two
sides must agree on whether the branch is reached. Where it is not reached, sorted keys and carried values must
be identical (ties included). Where it is reached, gfortran writes `PAUSE NSTACK too small in sort2` to the error
unit and ends the program at the end of standard input, before any output: the port must raise RuntimeError with
the message `NSTACK too small in sort2` and return nothing.
"""

import importlib
import inspect
import pkgutil

import numpy as np
import pytest

import smsim
from _ref import REF

D = REF / "ff_rv"
F32 = np.float32
NSTACKS = [2, 3, 4, 5, 6, 8, 10, 12, 14]
CASES = [(20, 1), (100, 1), (300, 1), (300, 2), (1000, 1), (1000, 2), (1000, 3), (1000, 4), (5000, 1), (5000, 2)]


def _nstack_function(mod, fn):
    """fn itself if it holds the NSTACK constant, else the helper of the same module that fn calls."""
    if "NSTACK" in inspect.getsource(fn):
        return fn
    for name in fn.__code__.co_names:
        helper = getattr(mod, name, None)
        if inspect.isfunction(helper) and "NSTACK" in inspect.getsource(helper):
            return helper
    return None


def _find_sort2():
    """(module, sort2, function that holds NSTACK) for the Fortran-exact port of sort2."""
    names = ["util"] + [i.name for i in pkgutil.iter_modules(smsim.__path__)]
    for name in names:
        try:
            mod = importlib.import_module(f"smsim.{name}")
        except Exception:  # a module that does not import cannot be the one under test
            continue
        fn = getattr(mod, "sort2", None)
        if fn is not None and inspect.isfunction(fn):
            holder = _nstack_function(mod, fn)
            if holder is not None:
                return mod, fn, holder
    raise AssertionError("no sort2 with NSTACK in smsim")


def _sort2_with_nstack(nstack):
    mod, fn, holder = _find_sort2()
    src = inspect.getsource(holder)
    old = "M, NSTACK = 7, 50"
    assert src.count(old) == 1, f"the constant line {old!r} is not in {mod.__name__}.{holder.__name__}"
    namespace = dict(vars(mod))
    exec(compile(src.replace(old, f"M, NSTACK = 7, {nstack}"), f"<NSTACK={nstack}>", "exec"), namespace)
    if holder is not fn:  # sort2 is a wrapper: compile it too, so that it calls the changed helper
        exec(compile(inspect.getsource(fn), "<sort2>", "exec"), namespace)
    return namespace["sort2"]


def _inputs(n, kind):
    i = np.arange(1, n + 1, dtype=np.int64)
    if kind == 1:
        arr = ((i * 7919 + 13 * i * i) % 100003).astype(F32) / F32(7.0)
    elif kind == 2:
        arr = ((i * 7919 + 13 * i * i) % 17).astype(F32)
    elif kind == 3:
        arr = i.astype(F32)
    else:
        arr = (n - i).astype(F32)
    return arr, i.astype(F32)


def _fortran(ns, n, kind):
    """(reached the pause, sorted keys, carried values, error-unit text)."""
    stem = D / f"sort2_ns{ns}_{n}_{kind}"
    lines = stem.with_suffix(".txt").read_text().splitlines()
    err = stem.with_suffix(".out").read_text()
    if lines and lines[-1] == "DONE":
        rows = [ln.split() for ln in lines[:-1]]
        return False, np.array([F32(float(r[0])) for r in rows]), np.array([F32(float(r[1])) for r in rows]), err
    assert lines == [], "the output file of a paused run must be empty"
    return True, None, None, err


@pytest.mark.parametrize("ns", NSTACKS)
def test_nstack_branch_and_results_match_fortran(ns):
    sort2 = _sort2_with_nstack(ns)
    for n, kind in CASES:
        paused, fa, fb, err = _fortran(ns, n, kind)
        arr, brr = _inputs(n, kind)
        if paused:
            assert err.splitlines()[0] == "PAUSE NSTACK too small in sort2", err
            assert "sorted" not in err
            with pytest.raises(RuntimeError) as exc:
                sort2(arr, brr)
            assert str(exc.value) == err.splitlines()[0][len("PAUSE "):]
        else:
            assert err == ""
            ga, gb = sort2(arr, brr)
            np.testing.assert_array_equal(ga, fa, err_msg=f"keys NSTACK={ns} n={n} kind={kind}")
            np.testing.assert_array_equal(gb, fb, err_msg=f"values NSTACK={ns} n={n} kind={kind}")


def test_both_outcomes_occur_and_the_boundary_moves_with_nstack():
    outcome = {(ns, n, k): _fortran(ns, n, k)[0] for ns in NSTACKS for n, k in CASES}
    assert any(outcome.values()) and not all(outcome.values())
    # a larger stack never pauses where a smaller one does not
    for n, k in CASES:
        flags = [outcome[(ns, n, k)] for ns in NSTACKS]
        assert flags == sorted(flags, reverse=True), (n, k, flags)
    # the case sizes cover the boundary for several NSTACK: some case changes from pause to no pause
    changes = sum(1 for n, k in CASES if outcome[(2, n, k)] != outcome[(14, n, k)])
    assert changes >= 5


def test_shipped_nstack_is_50():
    """The unmodified port keeps NSTACK = 50 (the constant that the replaced copies change)."""
    _, fn, holder = _find_sort2()
    assert "M, NSTACK = 7, 50" in inspect.getsource(holder)
    arr, brr = _inputs(5000, 1)
    ga, gb = fn(arr, brr)
    assert np.all(np.diff(ga) >= 0)
