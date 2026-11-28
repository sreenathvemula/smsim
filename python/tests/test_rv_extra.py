"""gm_rv cases outside the grid of test_rv.py (driver: harness/test_rv_extra.for, build_rv_extra.sh).

dur4n    the block of get_motion that iflag = 0 switches off, run in a copy of the Fortran source with
         iflag = 1. The Python code after the spectral moments is fed the Fortran moments.
stale    osc_crrctn = 6 has no branch in Fortran, so trms and avib keep the values of the previous call
         (RvCommon), and are 0 when no call came before (rms is then infinite).
iaorins3 gm_rv with iaorins = 3 (fosc = 0.5 (1/1 + 1/0.75), perosc = -2 as in the Fortran driver).
edge     the messages that drms_dex_f prints to the screen for M or R outside the BT tables.
"""

import math
from dataclasses import replace

import numpy as np
import pytest

from _ref import REF, read_name_values
from test_rv import CHECKED, NAMES, PRINT, RTOL, rtol_of
from smsim.params import read_params
from smsim.rv import RvCommon, get_fup, gm_rv, motion_from_moments
from smsim.spectrum import setup_run

NAMES_X = NAMES[:33] + ["ane_dur4n_trms", "anz_dur4n_trms", "pk_rms_cl_eq68_dur4n_trms", "pk_cl_eq68_dur4n_trms",
                        "pk_rms_dk_2_dur4n_trms", "pk_dk_2_dur4n_trms", "dur4n"]
# test_rv.NAMES has 38 names (it adds rmod ... am0); the extra driver packs the first 33 and the dur4n values.
# The dur4n quantities and the peak factors repeat the peak-factor calculation (cl68_numrcl_int, pf_dk80eq2pdf in float64): measured
# maximum 1.1e-6 (pk_rms_cl_eq68 in the dur4n cases) over the 1481 compared values (rtol 5e-4 before).
DUR4N_RTOL = 2e-6


def load(label, mode):
    d = read_name_values(REF / f"rv_extra_{label}_{mode}.txt")
    return {k: dict(zip(NAMES_X, [float(x) for x in v])) for k, v in d.items()}


def params(label):
    return read_params(REF / "variants" / f"rv_{label}.params", tdflag=False)


def check(res, f, names, rtol):
    for n in names:
        got, want = getattr(res, n), f[n]
        if math.isinf(want) or math.isnan(want):
            assert (math.isinf(got) and math.copysign(1, got) == math.copysign(1, want)) or (
                math.isnan(got) and math.isnan(want)), f"{n}: Python {got}, Fortran {want}"
            continue
        np.testing.assert_allclose(got, want, rtol=rtol(n), atol=0, err_msg=n)


DUR4N = ("ane_dur4n_trms", "anz_dur4n_trms", "pk_rms_cl_eq68_dur4n_trms", "pk_cl_eq68_dur4n_trms",
         "pk_rms_dk_2_dur4n_trms", "pk_dk_2_dur4n_trms")


@pytest.mark.parametrize("label", ["ena_osc4", "ena_osc1"])
def test_dur4n_block(label):
    p = params(label)
    d = load(label, "dur4n")
    for key, f in d.items():
        parts = key.split("_")
        kind, im, ir = parts[0], int(parts[1]), int(parts[2])
        mag, dist = 4.5 + im, 20.0 * ir ** 2
        if kind == "gm":
            run = setup_run(p, mag, dist, rrup=0.0, iaorins=1, idva=int(parts[3]))
            perosc = 0.0
        else:
            perosc = 0.1 * 7.0 ** (int(parts[3]) - 1)
            run = setup_run(p, mag, dist, rrup=0.0, iaorins=2, idva=0, damp=0.05)
            run = replace(run, fosc=1.0 / perosc)
        res = motion_from_moments(run, perosc, f["amom0"], f["amom1"], f["amom2"], f["amom4"], dur4n_block=True)
        if f["gmsim"] == -9.99:
            continue
        names = [n for n in CHECKED + DUR4N if not (kind == "gm" and n.startswith("avib"))]  # not set for iaorins 1
        check(res, f, names, lambda n: max(DUR4N_RTOL, rtol_of(n)) if n in DUR4N or n in RTOL else rtol_of(n))
        assert res.pk_dk_2_dur4n_trms > 0 and res.ane_dur4n_trms >= 1.002


def test_dur4n_off_by_default_is_ynull():
    p = params("ena_osc4")
    f = load("ena_osc4", "dur4n")["gm_1_1_2"]
    run = setup_run(p, 5.5, 20.0, rrup=0.0, iaorins=1, idva=2)
    res = motion_from_moments(run, 0.0, f["amom0"], f["amom1"], f["amom2"], f["amom4"])
    assert all(getattr(res, n) == -9.99 for n in DUR4N)


def test_stale_osc_crrctn_no_branch():
    p = params("ena_osc1")
    d = load("ena_osc1", "stale")
    common = RvCommon()
    f = d["valid"]
    run = replace(setup_run(p, 5.0, 20.0, rrup=0.0, iaorins=2, idva=0, damp=0.05), fosc=1 / 0.5)
    res = motion_from_moments(run, 0.5, f["amom0"], f["amom1"], f["amom2"], f["amom4"], common=common)
    check(res, f, CHECKED, rtol_of)
    valid = res
    p6 = replace(p, osc_crrctn=6)
    f6 = d["osc6_after_valid"]
    run = replace(setup_run(p6, 5.0, 20.0, rrup=0.0, iaorins=2, idva=0, damp=0.05), fosc=1 / 0.2)
    res = motion_from_moments(run, 0.2, f6["amom0"], f6["amom1"], f6["amom2"], f6["amom4"], common=common)
    assert res.trms == valid.trms and res.avib == valid.avib  # stale values of the previous call
    check(res, f6, ["trms", "avib", "durex", "rms_from_get_motion", "gmsim"], rtol_of)
    f6b = d["osc6_again"]  # M 6, 50 km: stale again, but now from the osc6 call (same trms)
    run = replace(setup_run(p6, 6.0, 50.0, rrup=0.0, iaorins=2, idva=0, damp=0.05), fosc=1 / 2.0)
    res = motion_from_moments(run, 2.0, f6b["amom0"], f6b["amom1"], f6b["amom2"], f6b["amom4"], common=common)
    assert res.trms == valid.trms
    check(res, f6b, ["trms", "avib", "rms_from_get_motion", "gmsim"], rtol_of)


def test_osc_crrctn_6_as_first_call_is_zero_duration():
    p = replace(params("ena_osc1"), osc_crrctn=6)
    f = load("ena_osc1", "fresh")["osc6_first"]
    run = replace(setup_run(p, 5.0, 20.0, rrup=0.0, iaorins=2, idva=0, damp=0.05), fosc=1 / 0.5)
    res = motion_from_moments(run, 0.5, f["amom0"], f["amom1"], f["amom2"], f["amom4"], common=RvCommon())
    assert res.trms == 0.0 and res.avib == 0.0 and f["trms"] == 0.0
    assert math.isinf(res.gmsim) and math.isinf(f["gmsim"])


@pytest.mark.parametrize("label", ["ena_osc1", "ena_osc5"])
def test_gm_rv_iaorins3(label):
    p = params(label)
    d = load(label, "iaorins3")
    fup = get_fup(p.fm, p.akappa, p.amp_cutoff)
    for key, (mag, dist) in {"wwssn_5_20": (5.0, 20.0), "wwssn_65_60": (6.5, 60.0)}.items():
        f = d[key]
        run = setup_run(p, mag, dist, rrup=0.0, iaorins=3, idva=2, damp=0.05)
        res = gm_rv(run, fup, -2.0)
        check(res, f, [n for n in CHECKED if n != "arias_rv"], rtol_of)
        assert f["fosc"] == pytest.approx(0.5 * (1.0 + 1.0 / 0.75), rel=1e-6)


def test_screen_messages_out_of_table(capsys):
    p = params("ena_osc4")
    fup = get_fup(p.fm, p.akappa, p.amp_cutoff)
    for mag, dist in ((8.5, 20.0), (5.0, 3000.0)):
        for idva in (1, 2):
            gm_rv(setup_run(p, mag, dist, rrup=0.0, iaorins=1, idva=idva), fup)
        gm_rv(setup_run(p, mag, dist, rrup=0.0, iaorins=2, idva=0, damp=0.05), fup, 0.5)
    got = capsys.readouterr().out.splitlines()
    want = (REF / "rv_extra_ena_osc4_edge.out").read_text().splitlines()
    assert len(got) == len(want) == 4
    for a, b in zip(got, want):
        assert a.split() == b.split(), f"\nPython : {a}\nFortran: {b}"


def test_amom_rv_and_derivs_direct():
    """amom_rv (the four spectral moments, adaptive integration) and derivs (its integrand) called on their own."""
    from smsim.rv import amom_rv, derivs
    p = params("ena_osc4")
    fup = get_fup(p.fm, p.akappa, p.amp_cutoff)
    run = setup_run(p, 5.5, 30.0, rrup=0.0, iaorins=1, idva=2)
    want = np.array(read_name_values(REF / "rv_extra_ena_osc4_amom.txt")["amom_rv"], dtype=float)
    got = [amom_rv(i, run, fup, p.eps_int) for i in (0, 1, 2, 4)]
    np.testing.assert_allclose(got, want, rtol=PRINT)  # measured 2.4e-10; was 3e-4 (float32 and float64 adaptive steps)
    wd = np.array(read_name_values(REF / "rv_extra_ena_osc4_amom.txt")["derivs"], dtype=float)
    gd = [derivs(f, [0.0], run, im)[0] for f, im in ((0.75, 0), (2.25, 1), (8.25, 2), (0.0, 4))]
    np.testing.assert_allclose(gd, wd, rtol=PRINT)  # measured 9.5e-11


@pytest.mark.parametrize("label,replies", [("fup_no", [""]), ("fup_yes", ["y", "12.5"]), ("fup_Y", ["Y", "  7.25"])])
def test_get_fup_override_prompt(label, replies, capsys, tmp_path):
    """get_fup with the override prompt that is commented out in the Fortran, against a copy of the Fortran source
    with those lines uncommented (build_rv_extra.sh): screen lines, file line and returned value."""
    p = params("ena_osc1")
    answers = iter(replies)
    nu = open(tmp_path / "nu.txt", "w")
    fup = get_fup(p.fm, p.akappa, p.amp_cutoff, nu, ask=lambda: next(answers))
    nu.close()
    screen = capsys.readouterr().out.splitlines()
    want = (REF / f"rv_extra_{label}.out").read_text().splitlines()
    assert [s.split() for s in screen] == [w.split() for w in want]
    got_nu = (tmp_path / "nu.txt").read_text().splitlines()
    want_nu = (REF / f"rv_extra_{label}_fup_nu.txt").read_text().splitlines()
    assert [g.split() for g in got_nu] == [w.split() for w in want_nu]
    np.testing.assert_allclose(fup, float(read_name_values(REF / f"rv_extra_{label}_fup.txt")["fup"][0]), rtol=PRINT)  # measured 1.0e-10


def test_screen_warnings_for_negative_arg1_and_arg2(capsys):
    """get_motion prints a warning when 1 - m1^2/(m0 m2) or 1 - xi^2 is negative and sets the value to 0. The Fortran
    cannot be driven with chosen moments, so the lines are compared with the same two write statements run in
    test_closeout.for (mode argwarn) for arg1 = -0.21 (m0 = 1, m1 = 1.1, m2 = 1, m4 = 4) and arg2 = -3 (m2 = 2,
    m0 = m4 = 1). With xi > 1 the peak-factor integral then fails, as it does in Fortran (error message)."""
    from smsim.fortran_io import FortranStop
    p = params("ena_osc4")
    want = (REF / "closeout_argwarn.out").read_text().splitlines()
    run = setup_run(p, 5.0, 20.0, rrup=0.0, iaorins=1, idva=2)
    res = motion_from_moments(run, 0.0, 1.0, 1.1, 1.0, 4.0)
    assert res.deltay == 0.0
    assert capsys.readouterr().out.splitlines() == [want[0]]
    with pytest.raises(FortranStop):
        motion_from_moments(run, 0.0, 1.0, 0.5, 2.0, 1.0)
    out = capsys.readouterr().out.splitlines()
    assert out[0] == want[1]
