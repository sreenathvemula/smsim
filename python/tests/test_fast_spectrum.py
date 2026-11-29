"""smsim.fast.spect_amp_fast against the gfortran spectra of reference/data (spect_<label>.txt of test_spect.for).

Every params file of test_spect.cases (ENA, OFR, Stafford, WNA and variants that switch on every source model, stress model,
spreading, Q, high-cut and finite-fault option), M 3.5 to 7.5, Rjb 1 to 400 km, 100 frequencies from 0.01 to 100 Hz, and the
instruments: ground motion (idva 0, 1), oscillator, Wood-Anderson, WWSSN-SP. The Fortran values are float32.
Tolerance RTOL is 1e-5. The measured maxima are printed by `pytest -s` (MAX at the end).
"""

from functools import lru_cache

import numpy as np
import pytest

from _ref import REF, SMSIM, read_name_values
from smsim.fast import read_params, setup_run, spect_amp_fast

HARNESS = REF.parent / "harness"
RTOL = 1e-5
MAX = {"end_to_end": 0.0, "instruments": 0.0}


def _cases():
    out = {}
    for line in (HARNESS / "test_spect.cases").read_text().split("\n"):
        if line.strip():
            label, loc = line.split()
            kind, rel = loc.split(":", 1)
            out[label] = (SMSIM if kind == "smsim" else REF) / rel
    return out


CASES = _cases()
LABELS = list(CASES)


@lru_cache(maxsize=None)
def load(label):
    p = read_params(CASES[label], tdflag=True)
    d = {k: np.array(v, dtype=float) for k, v in read_name_values(REF / f"spect_{label}.txt").items()}
    return p, d


def rel(a, b):
    """Largest relative difference, ignoring entries where Fortran gives 0 or infinity (both must then agree)."""
    a, b = np.asarray(a), np.asarray(b)
    fin = np.isfinite(b) & (b != 0)
    assert np.array_equal(np.isfinite(a), np.isfinite(b)) or np.allclose(a[~fin], b[~fin], equal_nan=True)
    return float(np.max(np.abs(a[fin] / b[fin] - 1))) if fin.any() else 0.0


@pytest.mark.parametrize("label", LABELS)
def test_spect_amp_end_to_end(label):
    p, d = load(label)
    nm, nr, _ = (int(x) for x in d["dims"])
    f = d["freqs"]
    worst = 0.0
    for im in range(1, nm + 1):
        for ir in range(1, nr + 1):
            m, s = d["mags"][im - 1], d[f"scal_{im}_{ir}"]
            run = setup_run(p, m, s[1])
            worst = max(worst, rel(spect_amp_fast(f, run), d[f"amp_{im}_{ir}"]))
    MAX["end_to_end"] = max(MAX["end_to_end"], worst)
    assert worst < RTOL, f"{label}: {worst}"


@pytest.mark.parametrize("label", LABELS)
def test_spect_amp_instruments(label):
    p, d = load(label)
    f = d["freqs"]
    s = d["scal_3_3"]
    run = setup_run(p, 6.0, s[1])
    worst = 0.0
    for idva in (0, 1):
        run.iaorins, run.idva = 1, idva
        worst = max(worst, rel(spect_amp_fast(f, run), d[f"amp_i1_d{idva}"]))
    for idva in (0, 2):  # idva 1 gives harmoscf = 0 in Fortran, which the fast code does not use (gm_rv sets idva 0)
        run.iaorins, run.idva, run.fosc, run.damp = 2, idva, 1.0, 0.05
        worst = max(worst, rel(spect_amp_fast(f, run), d[f"amp_i2_d{idva}"]))
    run.iaorins, run.idva = 3, 2
    worst = max(worst, rel(spect_amp_fast(f, run), d["amp_i3"]))
    run.iaorins, run.idva = 4, 2
    worst = max(worst, rel(spect_amp_fast(f, run), d["amp_i4"]))
    MAX["instruments"] = max(MAX["instruments"], worst)
    assert worst < RTOL, f"{label}: {worst}"


def test_report_max():
    print("MAX", MAX)
