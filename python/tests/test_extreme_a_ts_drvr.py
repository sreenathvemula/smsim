"""Extreme-input parity: examples/a_ts_drvr.py against the gfortran build of the original a_ts_drvr.for.

The cases (reference/harness/extreme/make_extreme_cases.py, run by build_extreme.sh) are magnitudes from -1 to
10.5, distances from 0 to 1e5 km, one params file per extreme value of stress, kappa, fmax, Q, geometrical
spreading, density, velocity, site amplification, filters, finite-fault factor, source shape, and every
timing, window and seed parameter at its limits. Python must reproduce what Fortran printed (the same numbers,
NaN, Infinity, zeros, asterisk fields), the same STOP message, or the same kind of runtime error, and the same
output files (summary and smc).

Tolerance: none. Every token of the screen messages, the .sum file and the .smc files must equal the Fortran text (the
largest measured difference is 0), because the time-domain series equal the Fortran series bit for bit (test_td_stages.py).
Before: .sum 2e-3 for the peak accelerations and 1e-5 elsewhere, .smc 3e-5 of the file peak plus a relative 2e-4 (header 1e-5).
"""

import pytest

from _extreme import TIMING, compare_text, fortran, names, prep_smc, run_python
from _extreme_case import check_case
from _loopcmp import load_example

ex = load_example("a_ts_drvr")

# Cases whose Fortran result depends on undefined behaviour or that gfortran does not finish. The flag says
# whether gfortran crashed or timed out (asserted, so that the reason stays true if the Fortran data are rebuilt).
SKIPS = {
    "p_td_dt_0": ("dt = 0: nstart = tshift/dt overflows the integer, nstop < nstart, npw2 = 0 and gfortran writes "
                  "outside the allocated work(1:npw2) (segmentation fault)", True),
    "p_td_durf0": ("dur_fctr = 0 gives npw2 < nstop: acc_ts writes work(nstart:nstop) beyond the allocated "
                   "work(1:npw2) (out-of-bounds heap write, segmentation fault)", True),
    "p_td_durf_small": ("dur_fctr = 0.1 gives npw2 < nstop: acc_ts writes work(nstart:nstop) beyond the allocated "
                        "work(1:npw2) (out-of-bounds heap write, segmentation fault)", True),
    "p_wsrc_big": ("source duration weights of 1e6 give about 5e7 samples at dt = 0.02: the gfortran run does not "
                   "end within the 90 s limit", True),
}


# Cases in which Fortran allocates an empty series (npw2 = 0: the logarithm in npw2 is of a negative, infinite or
# NaN duration, and ifix of that is -2147483648). The summary up to the "npw2, te" line is deterministic and is
# compared. After it a(1) of the empty array is read (pga is the uninitialised 9.389E-44 or 0 in this build), which
# is undefined behaviour, so the rest of the case is skipped.
PARTIAL = {
    "p_stress_0": "stress 0 gives fa = 0 and an infinite source duration",
    "p_stress_neg": "negative stress gives fa = NaN and a NaN duration",
    "p_beta_0": "beta 0 gives fa = 0 and an infinite source duration",
    "p_src2_stress0": "source 2 with stress 0 gives fa = 0 and an infinite source duration",
    "p_fff_huge": "log10(f_ff) = 100 + M overflows REAL: rmod = Infinity and an infinite path duration",
    "p_td_dt_neg": "dt < 0 makes log(tsimdur/dt + 1) a logarithm of a negative number",
    "p_td_durf_neg": "dur_fctr < 0 makes log(tsimdur/dt + 1) a logarithm of a negative number",
    "m_nan": "M = NaN makes every duration NaN",
    "m_inf": "M = Infinity makes every duration NaN",
    "r_nan": "R = NaN makes the path duration NaN",
    "m_huge_1e30": "M = 1e30 overflows log10(f_ff) and the moment, so the durations are infinite or NaN",
}


def runner(tmp):
    ex.run("x.ctl", tmp)


@pytest.mark.parametrize("name", names("a_ts_drvr"))
def test_a_ts_drvr_extreme(name, tmp_path):
    fo = fortran("a_ts_drvr", name)

    def tol(fname):
        if fname.endswith(".smc"):
            return (lambda n, k, tb: None), None, (), prep_smc
        return (lambda n, k, tb: None), None, TIMING, None

    if name in PARTIAL:
        assert not fo.crashed, f"{name}: Fortran exit {fo.exit}"
        res = run_python("a_ts_drvr", name, tmp_path, runner)
        marker = " npw2, te ="
        want = fo.files["x.sum"].decode().splitlines()
        got = res.files["x.sum"].decode().splitlines()
        k = next(i for i, ln in enumerate(want) if ln.startswith(marker))
        # the line after the marker is the first of the output that follows; compare through the marker line
        nl = chr(10)
        compare_text(nl.join(got[:k + 1]), nl.join(want[:k + 1]), f"{name}/x.sum (up to npw2, te)", lambda n, kk, tb: None, None, TIMING)
        pytest.skip(f"{PARTIAL[name]}; npw2 = 0 and pga comes from an uninitialised value; the summary up to the npw2 line matches")
    check_case("a_ts_drvr", name, tmp_path, runner, tol, SKIPS, message_rtol=None)
