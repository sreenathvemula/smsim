"""Extreme-input parity: gm_rv_drvr, fas_drvr and tmrsk_loop_rv_drvr against the gfortran builds of the originals.

The cases are made by reference/harness/extreme/make_extreme_cases.py and run by build_extreme.sh (see _extreme.py).
They cover magnitudes from -1 to 10, distances from 0 to 1e5 km, oscillator periods from 1e-4 s to 1e6 s, damping from
0 to 5, frequencies from 0 and negative to 1e30 Hz, nper 0 and 1, degenerate period and frequency ranges, one params
file per extreme value of the physical and random-vibration parameters (osc_crrctn -1 to 6, eps_int 0 to 1, zup,
amp_cutoff, stress, kappa, Q, geometrical spreading, density, velocity, site amplification, filters), the Rjb to Rrup
cases of the loop program with a depth of 0, and malformed input. Python must give the same numbers (NaN, Infinity,
zeros and asterisk fields as the same text), the same messages and the same files, and the same kind of runtime error.

Tolerance: none beyond the 1.5 units of the last printed digit that _extreme.tokens_equal always allows (rtol 0 everywhere). With the float32
integrand and integration (spect32.py, integrate.py) the gm_rv_drvr and fas_drvr cases give the same text as Fortran for every
number (measured 2026-11-28: no token of any case differs), and the loop-program cases differ in 41 tokens by one unit of the last printed
digit. Before, the quantities built on the adaptive moment integrals needed the loose values of test_gm_rv_drvr.py (5e-4 and up), 1.2e-3 and 3e-3
for the columns of two cases with a kink or a step in the spectrum (p_fcut_hc_cross, p_gopt2_f12), 1e-2 and 3e-2 for the summary columns built on
deltay of those cases (3e-2 after the float32 source scaling moved the Python value of p_gopt2_f12 by one float32 step of fa), and six cases
were skipped: damping 0 (the Fortran stops in odeint when a REAL step lands on the oscillator frequency, 'stepsize underflow in rkqs', which
the float64 steps did not reproduce) and eps_int of 0.1 or more, 0 or 'loose' (the moments then follow the step sequence). The float32 steps land
on the same frequencies as Fortran, so the Python run stops with the same message, and these cases are compared like the others.
"""

import pytest

from _extreme import TIMING, fortran, names
from _extreme_case import check_case
from _loopcmp import load_example, rv_col_rtol

gm_rv = load_example("gm_rv_drvr")
fas = load_example("fas_drvr")
loop = load_example("tmrsk_loop_rv_drvr")

# Cases that gfortran does not finish within the 90 s limit or that depend on undefined behaviour.
SKIPS_GMRV = {
    "p_wsrc_big": ("gfortran segmentation fault after the fup line, inside gm_rv. Inference: the source duration weights of 1e6 "
                   "give an infinite or NaN duration and so a NaN number of zero crossings, PF_DK80eq2PDF never meets its "
                   "convergence test and doubles na past the 10000 elements of its work arrays (the same crash as in "
                   "test_extreme_units.py, pf with a NaN input): undefined behaviour", True),
}
SKIPS_FAS = {}
SKIPS_LOOP = {}


def run_stdin(module):
    def runner(tmp):
        module.run_driver((tmp / "x.ctl").read_text().splitlines(), workdir=tmp, echo=False)
    return runner


def run_ctl(tmp):
    loop.run("x.ctl", tmp)


# ------------------------------------------------------------------------------------------------ gm_rv_drvr
def tol_gmrv(fo, name=None):
    return lambda fname: ((lambda n, k, tb: 0.0), None, TIMING, None)


@pytest.mark.parametrize("name", names("gm_rv_drvr"))
def test_gm_rv_drvr_extreme(name, tmp_path):
    check_case("gm_rv_drvr", name, tmp_path, run_stdin(gm_rv), tol_gmrv(fortran("gm_rv_drvr", name), name), SKIPS_GMRV)


# ------------------------------------------------------------------------------------------------ fas_drvr
@pytest.mark.parametrize("name", names("fas_drvr"))
def test_fas_drvr_extreme(name, tmp_path):
    check_case("fas_drvr", name, tmp_path, run_stdin(fas), lambda fname: ((lambda n, k, tb: 0.0), None, TIMING, None), SKIPS_FAS)


# ------------------------------------------------------------------------------------------------ loop program
def tol_loop(fname):
    if fname.endswith(".col"):
        return (lambda n, k, tb: rv_col_rtol(tb, k)), None, TIMING, None
    return (lambda n, k, tb: 0.0), None, TIMING, None


@pytest.mark.parametrize("name", names("tmrsk_loop_rv_drvr"))
def test_tmrsk_loop_rv_extreme(name, tmp_path):
    check_case("tmrsk_loop_rv_drvr", name, tmp_path, run_ctl, tol_loop, SKIPS_LOOP)
