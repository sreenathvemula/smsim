"""check_case: run one extreme case in Python and compare outcome, messages and files with the Fortran run."""

import pytest

from _extreme import (compare_text, fortran, message_lines, run_python, same_messages)

# Fortran runtime error text (gfortran) -> Python outcome kinds that stand for it.
RUNTIME_KIND = [
    ("End of file", ("eof",)),
    ("Read past ENDFILE", ("eof",)),
    ("Bad real number", ("input_error",)),
    ("Bad integer", ("input_error",)),
    ("Bad", ("input_error",)),
]


def check_case(prog, name, tmp_path, runner, file_rtol, skips=None, check_messages=True, message_rtol=1e-5):
    """file_rtol(fname) -> (rtol_of, atol_of, skip, prep) for the compare_text of that file (atol_of may be None; skip is the
    tuple of line prefixes to leave out; prep is None or a function applied to both texts first).
    skips: name -> (reason, True if gfortran must have crashed or timed out)."""
    fo = fortran(prog, name)
    if skips and name in skips:
        reason, must_crash = skips[name]
        assert fo.crashed == must_crash, f"{name}: the skip reason assumes crashed={must_crash}; Fortran exit {fo.exit}"
        pytest.skip(reason)
    assert not fo.crashed, f"{name}: gfortran exit {fo.exit} (crash or time limit); add it to the skips with the reason\n{fo.screen[-600:]}"
    res = run_python(prog, name, tmp_path, runner)
    err = fo.runtime_error
    if err:
        want = next(k for t, k in RUNTIME_KIND if err.startswith(t)) if any(err.startswith(t) for t, _ in RUNTIME_KIND) else None
        assert want is not None, f"{name}: Fortran runtime error not classified: {err}"
        assert res.kind in want, f"{name}: Fortran runtime error {err!r}; Python ended as {res.kind}: {res.exc!r}"
    else:
        assert fo.exit == 0
        assert res.kind in ("returned", "stop"), f"{name}: Fortran ended normally or with STOP; Python ended as {res.kind}: {res.exc!r}"
    if check_messages:
        mp, mf = message_lines(res.stdout), message_lines(fo.screen)
        if res.kind == "stop":  # the loop drivers raise StopRun with the message and do not print it
            mp += [x for x in message_lines(str(res.exc)) if x not in mp]
        if err:
            mf = [ln for ln in mf if not (ln.startswith(("At line", "Fortran runtime error", "Error termination", "Backtrace", "#", "at ")))]
        assert same_messages(mp, mf, message_rtol), f"{name}: messages differ\nPython : {mp}\nFortran: {mf}"
    assert sorted(res.files) == sorted(fo.files), f"{name}: files written differ: Python {sorted(res.files)}, Fortran {sorted(fo.files)}"
    for fname in sorted(fo.files):
        rt, at, sk, prep = file_rtol(fname)
        g, w = res.files[fname].decode(errors="replace"), fo.files[fname].decode(errors="replace")
        if prep:
            g, w = prep(g), prep(w)
        compare_text(g, w, f"{name}/{fname}", rt, at, sk)
