"""locut, hicut, band, notch, filter, smcpadf, get_npw2, get_avg and acc2seismo_response against Fortran.

reference/harness/test_gm_add_noise_td_units.for calls the original routines (td_subs_from_make_file.for,
smsim_util_subs.for) on a ran1 series x (n = 500, dt = 0.01 s) and writes the results to
gm_add_noise_td_units.txt. Tolerances: every comparison is rtol 1e-5 plus an atol of a fraction of the
output's peak, because a float32 series stored after each recursive section can differ by one float32 ulp
(6e-8 of the sample), and in a causal Butterworth filter the late samples are tiny against the peak.
Measured errors: filters 2e-10 of the peak, acc2seismo_response 5e-7, so the default atol of 2e-6 of the peak holds.
"""

from functools import lru_cache

import numpy as np
import pytest

from _ref import REF
from smsim import tdfilter as tf
from smsim.util import get_avg

DT = 0.01


@lru_cache(maxsize=None)
def ref():
    vals, comments = {}, {}
    for line in (REF / "gm_add_noise_td_units.txt").read_text().splitlines():
        if line.startswith("comment "):
            _, k, i, text = line.split(None, 3)
            comments.setdefault(int(k), []).append(text)
            continue
        name, *rest = line.split()
        vals[name] = np.array([float(v) for v in rest])
    return vals, comments


def x():
    return ref()[0]["x"].astype(np.float32)


def padded(n=500, extra=2500):
    s = np.zeros(n + extra, dtype=np.float32)
    s[:n] = x()
    return s


def close(got, want, what, atol_peak=2e-6, rtol=1e-5):
    np.testing.assert_allclose(got, want, rtol=rtol, atol=atol_peak * np.abs(want).max(), err_msg=what)


@pytest.mark.parametrize("icaus", [0, 1])
@pytest.mark.parametrize("name,call", [
    ("locut", lambda s, ic: tf.locut(s, 500, 1.0, DT, 2, ic)),
    ("locut3_", lambda s, ic: tf.locut(s, 500, 0.5, DT, 3, ic)),
    ("hicut", lambda s, ic: tf.hicut(s, 500, 20.0, DT, 2, ic)),
    ("hicut3_", lambda s, ic: tf.hicut(s, 500, 8.0, DT, 3, ic)),
    ("band", lambda s, ic: tf.band(s, 500, 1.0, 10.0, DT, 2, ic)),
    ("notch", lambda s, ic: tf.notch(s, 500, 10.0, DT, 0.3, ic)),
])
def test_butterworth_and_notch(name, call, icaus):
    want = ref()[0][f"{name}{icaus}"]
    s = padded()
    call(s, icaus)
    got = s[:want.size]
    # measured: 2e-10 of the peak (the notch runs in float32 and agrees to that level too)
    close(got, want, name)


@pytest.mark.parametrize("name,call", [
    ("locut_noop", lambda s: tf.locut(s, 500, 0.0, DT, 2, 0)),
    ("hicut_noop", lambda s: tf.hicut(s, 500, 0.0, DT, 2, 0)),
    ("band_noop0", lambda s: tf.band(s, 500, 0.0, 10.0, DT, 2, 0)),
    ("band_noop1", lambda s: tf.band(s, 500, 10.0, 5.0, DT, 2, 0)),
    ("notch_noop", lambda s: tf.notch(s, 500, -1.0, DT, 0.3, 0)),
])
def test_no_op_branches(name, call):
    s = padded()
    call(s)
    np.testing.assert_array_equal(s[:500], ref()[0][name].astype(np.float32))


@pytest.mark.parametrize("k,ftype", list(enumerate(["NF", "LC", "HC", "LCHC", "BAND", "NOTCH"], 1)))
@pytest.mark.parametrize("icaus", [0, 1])
def test_filter_dispatch(k, ftype, icaus):
    want = ref()[0][f"filter{k}_{icaus}"]
    s = padded()
    fhc = 1.0 if k == 6 else 12.0
    tf.filter(s, 500, DT, 1.0, 2, icaus, fhc, 3, icaus, icaus, 0.25, ftype)
    close(s[:want.size], want, ftype)


def test_filter_unknown_type():
    with pytest.raises(ValueError):
        tf.filter(padded(), 500, DT, 1.0, 2, 0, 1.0, 2, 0, 0, 0.0, "XX")


def test_get_avg():
    assert get_avg(x(), 11, 400, 500, 100.0, 0)[0] == pytest.approx(ref()[0]["get_avg"][0], rel=1e-6)


def test_get_npw2():
    for row in [k for k in ref()[0] if k == "npw2"]:
        pass
    text = (REF / "gm_add_noise_td_units.txt").read_text().splitlines()
    rows = [list(map(int, l.split()[1:])) for l in text if l.startswith("npw2 ")]
    assert len(rows) == 12
    for npts, up, down in rows:
        assert tf.get_npw2(npts, +1.0) == up, npts
        assert tf.get_npw2(npts, -1.0) == down, npts


CASES = {
    1: dict(repl=True, rmb=True, rma=False, zl=True, uf=True, zt=True, ul=True, tb=0.1, te=0.2, nlz=30, ntz=20),
    2: dict(repl=False, rmb=False, rma=True, zl=False, uf=True, zt=False, ul=True, tb=0.1, te=0.2, nlz=30, ntz=20),
    3: dict(repl=True, rmb=False, rma=False, zl=False, uf=False, zt=False, ul=False, tb=0.0, te=0.0, nlz=30, ntz=20),
    4: dict(repl=False, rmb=True, rma=True, zl=True, uf=False, zt=True, ul=False, tb=0.1, te=0.2, nlz=30, ntz=20),
    5: dict(repl=True, rmb=False, rma=False, zl=True, uf=True, zt=True, ul=True, tb=0.1, te=0.2, nlz=0, ntz=0),
}


@pytest.mark.parametrize("k", list(CASES))
def test_smcpadf(k):
    c = CASES[k]
    vals, comments = ref()
    y = np.zeros(1000, dtype=np.float32)
    y[:500] = x() + np.float32(0.1)
    npts_out, izcl, izct, com = tf.smcpadf(y, 500, 100.0, c["nlz"], c["ntz"], c["repl"], c["tb"], c["te"],
                                           c["rmb"], c["rma"], c["zl"], c["uf"], c["zt"], c["ul"])
    text = (REF / "gm_add_noise_td_units.txt").read_text().splitlines()
    n_f = next(l for l in text if l.startswith(f"smcpadf_n_smcpadf{k} ")).split()[1:]
    assert (npts_out, izcl, izct) == tuple(int(v) for v in n_f)
    want = vals[f"smcpadf{k}"]
    close(y[:npts_out], want, "series", atol_peak=1e-6)
    # comment lines: the Fortran trims trailing blanks; compare after collapsing runs of blanks
    norm = lambda t: " ".join(t.split())
    assert [norm(t) for t in com] == [norm(t) for t in comments[k]]


@pytest.mark.parametrize("k,ins,nacc,strip", [
    (1, "WA", 300, "Y"), (2, "WWSSN-SP", 300, "Y"), (3, "wwssn-sp", 300, "Y"), (4, "USGS-SP", 300, "Y"),
    (5, "PIDC-SP", 300, "Y"), (6, "WA", 256, "Y"), (7, "WA", 256, "Y"), (8, "WA", 300, "N")])
def test_acc2seismo_response(k, ins, nacc, strip):
    tb = te = 0.0 if k == 7 else 0.1
    z = np.zeros(1000, dtype=np.float32)
    nout = tf.acc2seismo_response(x(), nacc, DT, ins, tb, te, strip, z)
    text = (REF / "gm_add_noise_td_units.txt").read_text().splitlines()
    nout_f = int(next(l for l in text if l.startswith(f"a2s_nout_a2s{k} ")).split()[1])
    assert nout == nout_f
    want = ref()[0][f"a2s{k}"]
    # Fortran evaluates the response in single precision, the port in double: measured 5e-7 of the peak
    close(z[:nout], want, ins, atol_peak=2e-6)
