"""Independent audit of smsim.fast against fresh gfortran runs of Boore's driver programs on random parameter files.

Cases: reference/data/audit/smsim/<program>/<case>/ (made by reference/harness/audit/audit_gen.py with a fixed seed, run with
run_audit_fortran.py; the Fortran output is in <case>/fortran/). A case is a random but valid params file (magnitude 3 to 8,
distance 1 to 300 km, source models 1 to 13, stress models 1 to 4, geometrical spreading 0 to 7, Q models, finite-fault factors,
kappa or fmax, low and high cut filters, windows, durations, nsims, seeds, osc_crrctn 0 to 5) and the control input of one program.

Four comparisons per case, file by file (token by token; see reference/harness/audit/audit_cmp.py):
    exact against Fortran   checks the harness (the exact port is claimed to equal Fortran to the last printed digit)
    fast against Fortran    the claim of python/smsim/fast/README_fast.md
    fast against exact      the same cases, Python against Python
    fast with the reference moments against Fortran   (programs that integrate the spectral moments only) the fast code in which the
                            four moments are those of the reference odeint (= Fortran). It shows per case and per file that the
                            differences of the random-vibration programs are the moment error of Fortran's odeint (eps_int = 1e-5, or
                            1e-3 and 1e-4 in the cases l00 ...) and not an error of the fast code after the moments.
A number may differ from the Fortran token by 1.001 units of its last printed digit. Beyond that the relative difference must be
below the tolerance of CLAIM (README_fast.md). The zero-frequency row of the Fourier-spectra files of fas_td_drvr is left out (it is a
float32 rounding residue in Fortran, see audit_cmp.diff_series).

`pytest -s` prints the measured maxima. The maxima of the last run are also written to reference/data/audit/smsim_measured.json.
"""

import json
import sys
from pathlib import Path

import pytest

HARNESS = Path(__file__).resolve().parents[2] / "reference" / "harness" / "audit"
sys.path.insert(0, str(HARNESS))
import audit_cmp as C  # noqa: E402

from _fast_xmoments import reference_moments  # noqa: E402

PROGRAMS = ["a_ts_drvr", "gm_rv_drvr", "gm_td_drvr", "tbl_rv_drvr", "tmrsk_loop_rv_drvr", "tmrsk_loop_td_drvr", "tsk_loop_rv",
            "fas_drvr", "fas_td_drvr", "fmrsk_loop_fas_drvr"]
RV_PROGRAMS = ["gm_rv_drvr", "tbl_rv_drvr", "tmrsk_loop_rv_drvr", "tsk_loop_rv"]
UNIT = 1e-9  # "equal to the last printed digit": tokens may differ by 1.001 units but no more (rel is counted beyond that)

# Claimed tolerances: relative difference of the tokens that differ from the Fortran token by more than 1.001 units of its last printed
# digit, by program and kind of file. Each value is the largest measured over the cases c00 ... of the audit (eps_int = 1e-5 in the
# params), rounded up to two digits, with the case and the cause.
CLAIM = {
    "a_ts_drvr": {"sum": UNIT, "smc": 3.9e-5},          # smc: 3.82e-5 at c27, 4 digits per sample (fraction of peak), float32 FFT
    # RV programs: the moment error of odeint (below). Fortran stops at eps_int = 1e-5, the fast moments are converged to 3e-6 against
    # an independent quad integral (test_fast_audit_api.py), and deltay, the number of extrema and the peak factor amplify the error.
    # gm_rv_drvr: col 6.9e-3 at c12 (psv at T = 0.2 s, M 6.6 at 98 km), sum 3.5e-2 at c12 (the same case, the avib columns).
    "gm_rv_drvr": {"sum": 3.5e-2, "col": 7.0e-3},
    "tbl_rv_drvr": {"sum": UNIT, "tbl": 3.6e-3},        # tbl: 3.53e-3 at c29 (M 4.6, 262 km, damping 0.01: the odeint error is 3.8e-3 there)
    "tmrsk_loop_rv_drvr": {"sum": UNIT, "col": 1.3e-2},  # col: 1.23e-2 at c15 (the dk-delta and avib_lp99 columns)
    "tsk_loop_rv": {"sum": UNIT, "col": 8.8e-3},        # col: 8.78e-3 at c23
    # time domain: the series differ by 1e-7 of the peak (float32 FFT of Fortran); what is larger is amplified by the quantity
    "gm_td_drvr": {"sum": 3.7e-3, "col": 4.2e-4, "out": 2.0e-5},   # sum: PGD sem 3.7e-3 at c23 (M 3.1 at 212 km, PGD 1e-5 cm); col: the
    # displacement series 4.16e-4 at c14: double integral of the float32 rounding noise of the low-frequency bins
    # (test_fast_audit_float32.py); out (SD_sims.out, psv): 2.0e-5 at c06
    # fas_td_drvr: col 7.0e-3 at c16 (E(^2)/E in the high-frequency tail, where the amplitude is near the float32 noise of Fortran's
    # transform and a bin with a small Rayleigh amplitude changes by 1e-2); sum 2.8e-2 at c16: sem/Arias of 2 simulations, the float32
    # cancellation in Fortran's standard deviation (test_fast_audit_float32.py)
    "fas_td_drvr": {"sum": 2.8e-2, "col": 7.1e-3, "out": 7.1e-3},
    "tmrsk_loop_td_drvr": {"sum": UNIT, "col": 7.0e-6, "out": 7.7e-6},   # col 6.99e-6 at c21, SD_sims.out 7.61e-6 at c21
    "fas_drvr": {"sum": UNIT, "col": UNIT},
    "fmrsk_loop_fas_drvr": {"sum": UNIT, "col": 2.7e-6},                # 2.62e-6 at c25 (spectrum amplitude 1e-11)
}
# Cases whose eps_int is 1e-4 or 1e-3 (names l00 ...): Fortran's odeint is then far from the integral. The relative difference of a
# token that the moments change by 1e-2 is not a meaningful number (the integer na of the peak-factor rule changes from 40 to 80:
# relative 1), so these cases are claimed per program with the measured maxima and are explained by the fast code with the reference
# moments (XM below, which is within 2.8e-4 of Fortran in every file of every one of these cases).
LOOSE = {
    "gm_rv_drvr": {"sum": 0.82, "col": 6.1e-2},        # 0.814 at l05 (a duration column), col 6.05e-2 at l05
    "tbl_rv_drvr": {"sum": UNIT, "tbl": 1.4e-2},       # 1.38e-2 at l01
    "tmrsk_loop_rv_drvr": {"sum": UNIT, "col": 1.0},   # na_dk80_eq2 80 against 40 at l03
    "tsk_loop_rv": {"sum": UNIT, "col": 0.51},         # na_dk80_eq2 20 against 40 at l05
}
# The fast code with the moments of the reference (reference_moments in _fast_xmoments.py) against Fortran, all cases. Measured:
# gm_rv_drvr col 0 (equal to one printed unit), sum 8.9e-4 at c29 and 2.8e-4 at l03; tbl 0; loops col 6.6e-4 (c03, c20), the column of the
# Cartwright and Longuet-Higgins factor of eq. 6.8 (R2PF:CL_eq68), whose float32 integrand in Fortran has a cancellation (README_fast.md:
# up to 6.6e-4 measured, 6.0e-4 before), and 8.3e-7 and 5.0e-7 for the other columns of the cases l.
XM = {
    "gm_rv_drvr": {"sum": 9.0e-4, "col": UNIT},
    "tbl_rv_drvr": {"sum": UNIT, "tbl": UNIT},
    "tmrsk_loop_rv_drvr": {"sum": UNIT, "col": 6.7e-4},
    "tsk_loop_rv": {"sum": UNIT, "col": 6.7e-4},
}

MEASURED = {}
RUNS = {}


def kind(fname):
    if fname.endswith(".smc"):
        return "smc"
    if fname.endswith(".sum"):
        return "sum"
    if fname.endswith(".tbl"):
        return "tbl"
    if fname.endswith(".col"):
        return "col"
    return "out"


def claim_for(prog, case, fname):
    if case.startswith("l") and prog in LOOSE:
        return LOOSE[prog].get(kind(fname), LOOSE[prog].get("col", 1e-4))
    return CLAIM[prog].get(kind(fname), CLAIM[prog].get("col", 1e-4))


ALL = [(p, c) for p in PROGRAMS for c in C.cases(p)]
IDS = [f"{p}-{c}" for p, c in ALL]


@pytest.fixture(scope="session")
def scratch(tmp_path_factory):
    return tmp_path_factory.mktemp("audit")


def run(scratch, prog, case, mode):
    key = (prog, case, mode)
    if key not in RUNS:
        w = scratch / f"{prog}_{case}_{mode}"
        w.mkdir()
        if mode == "fastxm":
            with reference_moments():
                inputs, err = C.run_python(prog, case, w, "fast")
        else:
            inputs, err = C.run_python(prog, case, w, mode)
        RUNS[key] = (w, inputs, err)
    return RUNS[key]


def fortran_names(prog, case):
    return C.output_names(prog, case)


def judge(res, prog, case, label, what):
    """Assert that no file of res (dict file -> metrics) breaks the claim; record the maxima."""
    msgs = []
    for fname, m in res.items():
        if m["problem"]:
            msgs.append(f"{fname}: {m['problem']}")
            continue
        tol = claim_for(prog, case, fname)
        hd = m.get("header")
        MEASURED.setdefault(f"{what} {prog}", []).append(dict(case=case, file=fname, rel=m["rel"], ulps=m["ulps"]))
        if m["rel"] > tol:
            msgs.append(f"{fname}: relative {m['rel']:.3g} > claim {tol:g} ({m['worst']}); max {m['ulps']:.1f} printed units, "
                        f"{m['nbeyond']} tokens beyond 1 unit")
        if hd and hd["problem"]:
            msgs.append(f"{fname} header: {hd['problem']}")
        elif hd and hd["rel"] > 1e-5:
            msgs.append(f"{fname} header: rel {hd['rel']:.3g} ({hd['worst']})")
    assert not msgs, f"{prog} {case} {label}:\n  " + "\n  ".join(msgs)


@pytest.mark.parametrize("prog,case", ALL, ids=IDS)
def test_exact_vs_fortran(scratch, prog, case):
    """Harness check: the exact port reproduces the Fortran files (a failure here is not a failure of the fast code)."""
    w, inputs, err = run(scratch, prog, case, "exact")
    res = C.diff_files(w, C.SM / prog / case / "fortran", fortran_names(prog, case))
    msgs = []
    for fname, m in res.items():
        series = C.is_series(fname)  # a series file differs by printed digits only: 1e-4 of the peak at most
        if m["problem"] or (not series and m["ulps"] > 1.001) or m["rel"] > (1.1e-3 if fname.endswith(".smc") else 1e-4 if series else 0.0):
            msgs.append(f"{fname}: {m['problem'] or ''} ulps {m['ulps']:.1f} rel {m['rel']:.3g} {m['worst']}")
    assert not msgs, f"exact Python differs from Fortran ({prog} {case}, python error: {err!r}):\n  " + "\n  ".join(msgs)


@pytest.mark.parametrize("prog,case", ALL, ids=IDS)
def test_fast_vs_fortran(scratch, prog, case):
    w, inputs, err = run(scratch, prog, case, "fast")
    res = C.diff_files(w, C.SM / prog / case / "fortran", fortran_names(prog, case), skip_dc=True)
    judge(res, prog, case, f"fast against Fortran (python error {err!r})", "fast-vs-fortran")


@pytest.mark.parametrize("prog,case", [(p, c) for p, c in ALL if p in RV_PROGRAMS], ids=[f"{p}-{c}" for p, c in ALL if p in RV_PROGRAMS])
def test_fast_with_reference_moments_vs_fortran(scratch, prog, case):
    """The fast code with the odeint moments of the reference (= Fortran) against Fortran. The difference of test_fast_vs_fortran
    that this removes is the moment error of Fortran (eps_int = 1e-5, or 1e-3 and 1e-4 in the cases l00 ...). What it leaves is
    after the moments: the float32 integrand of the factor of eq. 6.8 (6.6e-4)."""
    w, inputs, err = run(scratch, prog, case, "fastxm")
    wf, _, errf = run(scratch, prog, case, "fast")
    assert type(err) is type(errf), f"fast with reference moments raised {err!r}, fast raised {errf!r}"
    res = C.diff_files(w, C.SM / prog / case / "fortran", fortran_names(prog, case))
    resf = C.diff_files(wf, C.SM / prog / case / "fortran", fortran_names(prog, case))
    msgs = []
    for fname, m in res.items():
        if m["problem"]:
            msgs.append(f"{fname}: {m['problem']}")
            continue
        tol = XM[prog].get(kind(fname), XM[prog].get("col", 1e-4))
        MEASURED.setdefault(f"fast-with-reference-moments-vs-fortran {prog}", []).append(
            dict(case=case, file=fname, rel=m["rel"], ulps=m["ulps"], fast=resf[fname]["rel"]))
        if m["rel"] > tol:
            msgs.append(f"{fname}: relative {m['rel']:.3g} > {tol:g} ({m['worst']}); without the reference moments {resf[fname]['rel']:.3g}")
    assert not msgs, f"{prog} {case} (python error {err!r}):\n  " + "\n  ".join(msgs)


@pytest.mark.parametrize("prog,case", ALL, ids=IDS)
def test_fast_vs_exact(scratch, prog, case):
    wf, _, errf = run(scratch, prog, case, "fast")
    we, _, erre = run(scratch, prog, case, "exact")
    names = sorted(f.name for f in Path(we).iterdir() if f.is_file() and f.name not in C.NOT_OUTPUT
                   and f.name not in run(scratch, prog, case, "exact")[1])
    assert type(errf) is type(erre), f"fast raised {errf!r}, exact raised {erre!r}"
    # the exact files are the reference here: ulp() is read from the exact token
    res = C.diff_files(wf, we, names, skip_dc=True)
    judge(res, prog, case, "fast against exact", "fast-vs-exact")


def test_zz_report(scratch):
    """Writes the maxima of the run (not a check). Several pytest processes (-k per program) merge into the same file."""
    out = {}
    for k, v in MEASURED.items():
        worst = max(v, key=lambda r: r["rel"])
        out[k] = dict(n_files=len(v), max_rel=worst["rel"], at=f"{worst['case']}/{worst['file']}",
                      max_ulps=max(r["ulps"] for r in v))
    path = C.DATA / "smsim_measured.json"
    try:
        old = json.loads(path.read_text())
    except (OSError, ValueError):
        old = {}
    old.update(out)
    path.write_text(json.dumps(old, indent=1))
    for k, v in sorted(out.items()):
        print(f"MEASURED {k}: max rel {v['max_rel']:.2e} at {v['at']}, max {v['max_ulps']:.1f} printed units over {v['n_files']} files")
