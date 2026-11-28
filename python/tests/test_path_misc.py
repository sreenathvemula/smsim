"""Small routines against the Fortran originals (reference/harness/test_path_misc.for)."""

import numpy as np
import pytest

from _ref import REF, read_name_values
from smsim.util import locate
from smsim.path import gsprd_func, gsprd_generalized_stafford, gsprd_sub, h4rjb2rrup_f
from smsim.response import harmoscf, poles_zeros_response

D = {k: np.array(v, float) for k, v in read_name_values(REF / "path_misc.txt").items()}
RTOL = 1e-5


def test_h4rjb2rrup_f():
    for icase in range(3):
        for imech, mech in ((1, 1.0), (2, 3.0)):
            got = [h4rjb2rrup_f(10.0, m, icase, mech, 3.75, 8.0, 7.5, 0.0, 0.0, -1.706666667,
                                0.303407407) for m in D["mags"]]
            np.testing.assert_allclose(got, D[f"h4_{icase}{imech}"], rtol=RTOL, atol=1e-6)


def test_h4rjb2rrup_f_bad_case():
    with pytest.raises(ValueError):
        h4rjb2rrup_f(10.0, 6.0, 3, 1.0, 3.75, 8.0, 7.5, 0.0, 0.0, 0.0, 0.0)


def test_locate():
    got = [locate(D["xx"], x) for x in D["xs"]]
    np.testing.assert_array_equal(np.array(got) + 1, D["locate"])  # Fortran j is 1-based
    np.testing.assert_array_equal(locate(D["xx"], D["xs"]) + 1, D["locate"])


def test_harmoscf():
    f = D["freqs"]
    for idva in range(3):
        np.testing.assert_allclose(harmoscf(f, 1.3, 0.05, idva), D[f"harmoscf_{idva}"], rtol=RTOL, atol=0)


def test_poles_zeros_response():
    sp = [complex(-5.41925, -5.68479), complex(-5.41925, +5.68479)]
    f = D["freqs"]
    for idva in range(3):
        amp, phase = poles_zeros_response(f, 2.5, 2, sp, idva)
        np.testing.assert_allclose(amp, D[f"pz_amp_{idva}"], rtol=RTOL, atol=0)
        np.testing.assert_allclose(phase, D[f"pz_phase_{idva}"], rtol=RTOL, atol=1e-6)


def test_gsprd_variants():
    rlow, a_s, b_s, m_s = [1.0, 10.0, 70.0], [-1.0, 0.0, -0.5], [0.1, 0.05, 0.0], [6.0, 6.0, 6.0]
    rr = D["rr"]
    for im, m in enumerate(D["mags"], 1):
        ref = D[f"gsprd_{im}"]
        n = len(rr)
        fn = [gsprd_func(r, 1.0, rlow, a_s, b_s, m_s, m) for r in rr]
        sub = [gsprd_sub(r, 1.0, rlow, a_s, b_s, m_s, m) for r in rr]
        gen = [gsprd_generalized_stafford(r, 1.0, -1.16, 50.0, -0.5, 2.0) for r in rr]
        np.testing.assert_allclose(fn, ref[:n], rtol=RTOL)
        np.testing.assert_allclose([s[1] for s in sub], ref[n:2 * n], rtol=RTOL)
        np.testing.assert_allclose([s[0] for s in sub], ref[2 * n:3 * n], rtol=RTOL, atol=1e-7)
        np.testing.assert_allclose(gen, ref[3 * n:4 * n], rtol=RTOL)
