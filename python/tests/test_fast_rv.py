"""smsim.fast random-vibration code against the gfortran results in reference/data (rv_<label>.txt of test_rv.for).

The reference file holds, for M 4 to 7.5 at 5, 20, 100 km, PGD, PGV, PGA and oscillator responses of ten params files
(osc_crrctn 0 to 5, Stafford, WNA, OFR, and a variant with eps_int = 1e-3), the moments and every peak factor of Fortran's
gm_rv. These tests do not use the bit-exact Python port.

Three tests.
test_post_chain: the fast code after the moments, fed with the Fortran moments. It measures the float64 peak-factor,
    duration and rms code alone. Measured maxima (2026-11-29) are in TOL_POST.
test_gm_rv: the whole fast chain. The moments differ from the Fortran ones by the Fortran integration error: odeint
    stops when its estimated step error is below eps_int = 1e-5 of the moment, so Fortran moments are not converged to better
    than about 1e-5, and the quantities that amplify moment errors (deltay = sqrt(1 - m1^2/(m0 m2)), pk_cl_eq68) inherit
    them. The variant ena_eps3 has eps_int = 1e-3 and shows the effect (differences up to 2e-2).
test_moments_converged: scipy quad (relative tolerance 1e-12, kinks given as break points) on the float64 integrand gives
    the converged moments. The fast moments agree with them to TOL_CONV. The Fortran moments differ from them by more
    (the measured distance is reported in the assertion message of test_fortran_error_above_fast).
"""

import numpy as np
import pytest
from scipy.integrate import quad

from _fast_common import CASES, IDS, NAMES, YNULL, load, make_run
from smsim.constants import TWOPI
from smsim.fast import gm_rv_fast
from smsim.fast.rv import motion_from_moments_fast
from smsim.fast.spectrum import break_frequencies, spect_amp_fast

# Tolerances: 1.5 to 2 times the maximum measured over all cases (ena_eps3 excluded, see EPS3).
TOL_POST = {"gmsim": 5e-6, "pk_rms_dk80_eq2": 5e-6, "pk_dk_2": 1e-6, "pk_cl_eq68": 4e-4, "pk_rms_cl_eq68": 4e-4,
            "deltay": 3e-6, "anz_prime": 4e-6, "avib": 3e-6, "eps_rv": 1e-6, "xi": 3e-7, "freq20": 3e-7, "trms": 5e-7,
            "rms_from_get_motion": 3e-7, "ane": 3e-7, "anz": 3e-7, "pk_rms_cl_1": 2e-7, "arias_rv": 2e-7,
            "zup_used": 1e-9}
# whole chain, eps_int = 1e-5 files. Measured maxima in the comments (the large PGD value is the far-field edge case M 5, R 3000 km)
TOL_RV = {"gmsim": 1e-3,  # 6.1e-4 (ena_osc0 edge_2_0, PGD at 3000 km); oscillators 1.6e-4
          "amom0": 2e-3, "amom1": 4e-4, "amom2": 2e-4, "amom4": 2e-4,
          "deltay": 2e-3,  # 1.2e-3 (osc_1_3_1_1)
          "pk_rms_dk80_eq2": 3e-4, "pk_dk_2": 1e-3, "pk_cl_eq68": 1e-3, "arias_rv": 2e-4, "durex": 1e-9, "trms": 1e-5}
EPS3 = 5e-2  # ena_eps3: eps_int = 1e-3, measured 2.1e-2 in gmsim


def fortran(label, spec):
    p, d, fup = load(label)
    return p, fup, dict(zip(NAMES, d[spec[0]]))


@pytest.mark.parametrize("label,spec", CASES, ids=IDS)
def test_post_chain(label, spec):
    p, fup, f = fortran(label, spec)
    run, per = make_run(p, spec)
    res = motion_from_moments_fast(run, per, f["amom0"], f["amom1"], f["amom2"], f["amom4"])
    if abs(f["gmsim"] - YNULL) < 1e-4:
        assert abs(res.gmsim - YNULL) < 1e-4
        return
    for n, tol in TOL_POST.items():
        if spec[3] == "gm" and n == "avib":
            continue
        if n == "arias_rv" and not (spec[3] == "gm" and spec[4] == 2):
            assert res.arias_rv == 0.0
            continue
        np.testing.assert_allclose(getattr(res, n), f[n], rtol=tol, atol=0, err_msg=f"{label} {spec[0]} {n}")


@pytest.mark.parametrize("label,spec", CASES, ids=IDS)
def test_gm_rv(label, spec):
    p, fup, f = fortran(label, spec)
    run, per = make_run(p, spec)
    res = gm_rv_fast(run, fup, per)
    if abs(f["gmsim"] - YNULL) < 1e-4:
        assert res.gmsim == YNULL
        return
    assert res.gmsim != YNULL
    for n, tol in TOL_RV.items():
        if n == "arias_rv" and not (spec[3] == "gm" and spec[4] == 2):
            continue
        if label == "ena_eps3":  # Fortran moments carry errors up to 1e-2: only gmsim and the moments are compared
            if n not in ("gmsim", "amom0", "amom1", "amom2", "amom4"):
                continue
            tol = EPS3
        np.testing.assert_allclose(getattr(res, n), f[n], rtol=tol, atol=0, err_msg=f"{label} {spec[0]} {n}")


def converged(run, fup, per):
    """Moments by scipy quad on the float64 integrand, as (m0, m1, m2, m4)."""
    from dataclasses import replace

    fosc = float(np.float32(1.0) / np.float32(per)) if run.iaorins == 2 else 1.0
    r = replace(run, fosc=fosc, idva=0 if run.iaorins > 1 else run.idva)
    pts = [b for b in break_frequencies(r, fup)] + ([fosc] if run.iaorins == 2 else [])
    out = []
    for i in (0, 1, 2, 4):
        g = lambda x, i=i: spect_amp_fast(x, r) ** 2 * (TWOPI * x) ** i  # noqa: E731
        v, _ = quad(g, 0.0, fup, points=sorted(p for p in pts if 0 < p < fup), epsabs=0, epsrel=1e-12, limit=4000)
        out.append(2.0 * v)
    return np.array(out)


SUBSET = [(lab, s) for lab, s in CASES if lab in ("ena_osc4", "ena_osc0", "wna_acr", "ofr", "stafford_opt")
          and (s[0].startswith(("osc_2_2_1", "gm_2_2", "gm_3_3", "edge_2", "osc_1_1_1_1")))]


@pytest.mark.parametrize("label,spec", SUBSET, ids=[f"{a}:{b[0]}" for a, b in SUBSET])
def test_moments_converged(label, spec):
    p, fup, f = fortran(label, spec)
    run, per = make_run(p, spec)
    res = gm_rv_fast(run, fup, per)
    if res.gmsim == YNULL:
        pytest.skip("ynull")
    truth = converged(run, fup, per)
    fast = np.array([res.amom0, res.amom1, res.amom2, res.amom4])
    fort = np.array([f["amom0"], f["amom1"], f["amom2"], f["amom4"]])
    err_fast = np.abs(fast / truth - 1)
    err_fort = np.abs(fort / truth - 1)
    assert err_fast.max() < 2e-7, f"fast {err_fast}, Fortran {err_fort}"
    # where Fortran's own error is above its tolerance scale, the fast moments are closer to the converged integral
    assert np.all(err_fast <= np.maximum(err_fort, 2e-7))
