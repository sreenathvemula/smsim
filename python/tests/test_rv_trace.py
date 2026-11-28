"""Every integrand value and every step of the random-vibration moment integrals, against an instrumented Fortran run.

reference/harness/make_rv_trace.py compiles a copy of the RV Fortran (the original sources are only read) that writes, for
each call of amom_rv in gm_rv_drvr (control file gm_rv_drvr_ctl/logsp.ctl: M 6 at 100 km and M 5 at 5 km, PGD, PGV, PGA and six
oscillator periods, 72 moment integrals), the values that fix the integrand, the number of derivs calls, the sum of A and of
the integrand over those calls, and every accepted odeint step (hdid, hnext, x and y). reference/data/rv_trace_logsp.txt
holds them. Here the Python driver runs the same control file and the same quantities are compared with no tolerance
(float32 equality, and equality of the float64 sums, which fixes every one of the several thousand integrand values to the last
bit in practice).

This is the test that stands for the former case "logsp_m5.col, T = 0.251 s, sd 5.704E-01 in Python and 5.714E-01 in Fortran"
(integral 52, the zeroth moment of M 5 at 5 km, 64 steps in Fortran and 62 in Python, moments 5.4e-4 apart). Fa was equal to the Fortran value.
The difference was an adaptive-integration step sequence that moved because the integrand differed by a few float32 ulp. Traced with this
instrumented Fortran, the first differing variable was f_ff: 2.100873969 in float64 and 2.100874424 in REAL (2 ulp), because Fortran rounds the
exponent c1 + c2*M to REAL before 10.0**. Then rmod (5.4234372 against 5.4234376, 1 ulp), freq_indep_factor (1 ulp), A(f) at every node (2 to
7 ulp), and fup (float64 366.46778924, not rounded to the REAL 366.4677734). The first accepted steps were equal to 5e-7, the third differed
by 1.1e-4 (hdid 1.7913e-4 against 1.7915e-4), and the relative difference of the step size grew to 1e-2 by the 15th step and to order one after
the 45th. Fortran rejected a trial step at steps 30, 35, 39 to 43 and 45, and Python took two steps fewer in all.
"""

import shutil
import sys
import tempfile
from pathlib import Path

import numpy as np
import pytest

from _ref import REF

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "examples"))
import gm_rv_drvr  # noqa: E402
import smsim.integrate as integ  # noqa: E402
import smsim.rv as rv  # noqa: E402

F = np.float32
CTL = REF.parent / "harness" / "gm_rv_drvr_ctl"


def read_reference(name):
    blocks, cur = [], None
    for ln in (REF / f"rv_trace_{name}.txt").read_text().splitlines():
        if ln.startswith("#"):
            continue
        t = ln.split()
        if t[0] == "I":
            cur = {"i": int(t[2]), "nd": int(t[4]), "nq": int(t[6]), "suma": float.fromhex(t[8]),
                   "sumd": float.fromhex(t[10]), "Q": []}
            blocks.append(cur)
        elif t[0] in ("S", "M", "R"):
            cur[t[0]] = [F(float(x)) for x in t[1:]]
        elif t[0] == "Q":
            cur["Q"].append([F(float(x)) for x in t[1:]])
    return blocks


def run_python(name):
    """Run the Python driver on a control file with the integration logged: one dict per amom_rv call."""
    blocks = []
    orig = {"derivs": rv.derivs, "rkqs": integ.rkqs, "amom_rv": rv.amom_rv}

    def derivs(freq, y, run, imom, spect=None):
        r = orig["derivs"](freq, y, run, imom, spect)
        f = F(0.001) if freq == 0.0 else F(freq)
        a = (spect or rv.Spect32(run))(f)
        cur = blocks[-1]
        cur["nd"] += 1
        cur["suma"] += float(a)
        cur["sumd"] += float(r[0])
        return r

    def rkqs(d, y, dydx, x, htry, eps, yscal):
        res = orig["rkqs"](d, y, dydx, x, htry, eps, yscal)
        blocks[-1]["Q"].append([res[2], res[3], res[1], res[0][0]])  # hdid hnext x y
        return res

    def amom_rv(i, run, fup, eps):
        sc = run.scale
        blocks.append({"i": i, "nd": 0, "suma": 0.0, "sumd": 0.0, "Q": [],
                       "S": [F(v) for v in (sc.fa, sc.fb, sc.am0, sc.stress, run.gs.freq_indep_factor, run.rmod,
                                            run.iaorins, run.idva, run.fosc, run.f_ff, run.gs.const, run.gs.gsprd,
                                            run.amag)],
                       "M": [F(fup), F(eps)]})
        r = orig["amom_rv"](i, run, fup, eps)
        blocks[-1]["R"] = [F(0.5) * F(r), F(r)]
        return r

    rv.derivs, integ.rkqs, rv.amom_rv = derivs, rkqs, amom_rv
    try:
        tmp = Path(tempfile.mkdtemp())
        shutil.copy(REF / "ena_abs_pars.params", tmp / "ena.v2.test.params")
        gm_rv_drvr.run_driver((CTL / f"{name}.ctl").read_text().splitlines(), workdir=tmp, echo=False)
        shutil.rmtree(tmp, ignore_errors=True)
    finally:
        rv.derivs, integ.rkqs, rv.amom_rv = orig["derivs"], orig["rkqs"], orig["amom_rv"]
    return blocks


@pytest.fixture(scope="module")
def traces():
    return read_reference("logsp"), run_python("logsp")


def test_number_of_integrals(traces):
    ref, py = traces
    assert len(ref) == len(py) == 72
    assert [b["i"] for b in ref] == [b["i"] for b in py]


def test_integrand_setup_values_equal(traces):
    """fa, fb, am0, stress, freq_indep_factor, rmod, iaorins, idva, fosc, f_ff, const, gsprd, amag and fup, eps_int."""
    ref, py = traces
    for k, (a, b) in enumerate(zip(ref, py)):
        assert [float(x) for x in a["S"]] == [float(x) for x in b["S"]], f"integral {k}: S {a['S']} vs {b['S']}"
        assert [float(x) for x in a["M"]] == [float(x) for x in b["M"]], f"integral {k}: M"


def test_derivs_calls_and_sums_equal(traces):
    ref, py = traces
    for k, (a, b) in enumerate(zip(ref, py)):
        assert a["nd"] == b["nd"], f"integral {k}: {a['nd']} derivs calls in Fortran, {b['nd']} in Python"
        assert a["suma"] == b["suma"], f"integral {k}: sum of A {a['suma']!r} against {b['suma']!r}"
        assert a["sumd"] == b["sumd"], f"integral {k}: sum of dydf {a['sumd']!r} against {b['sumd']!r}"


def test_steps_equal(traces):
    ref, py = traces
    for k, (a, b) in enumerate(zip(ref, py)):
        assert len(a["Q"]) == len(b["Q"]), f"integral {k}: {len(a['Q'])} accepted steps in Fortran, {len(b['Q'])} in Python"
        for j, (qa, qb) in enumerate(zip(a["Q"], b["Q"])):
            assert [float(x) for x in qa] == [float(x) for x in qb], f"integral {k} step {j}: {qa} against {qb}"


def test_moments_equal(traces):
    ref, py = traces
    for k, (a, b) in enumerate(zip(ref, py)):
        assert float(a["R"][1]) == float(b["R"][1]), f"integral {k}: amom {a['R'][1]} against {b['R'][1]}"
