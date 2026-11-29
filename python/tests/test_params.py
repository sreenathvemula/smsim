"""read_params against the original get_params (reference/harness/test_get_params.for)."""

import dataclasses

import numpy as np
import pytest

from _ref import HARNESS, REF, RUN_ENA, SMSIM, read_name_values
from smsim.params import Params, read_params

PARAMS = SMSIM / "params_and_pars_files"

# case label -> (params file, tdflag)
CASES = {
    "ena_td": (SMSIM / "run_ena" / "ena.params", True),
    "ena_rv": (REF / "ena_abs_pars.params", False),
    "stafford_opt_td": (PARAMS / "stafford.optimal_model.params", True),  # gsprd 7, source 3, Q p1<0
    "stafford_conv_td": (PARAMS / "stafford.convenience_model.params", True),  # nlines 1000
    "ofr_td": (PARAMS / "ofr.params", True),  # no f_ff, three gsprd segments, kappa 0.03
    "wna_acr_td": (PARAMS / "wna.scf.bt15acr_fff.rea99_atten.bt14_dp.bj97gr760_amps.k0.035.bt15w_drms.params", True),
    "wna_xfff_td": (PARAMS / "wna.scf.xfff.rea99_atten.bt14_dp.bj97gr760_amps.k0.035.bt15w_drms.params", True),
}

# Tolerance: Fortran is float32, Python reads in float64 (guide default rtol 1e-5). The f_ff transition
# coefficients are computed in float32 in the Fortran order, including c3t_f_ff, a difference of nearly equal
# terms (5.587935e-9), which the atol would not catch; test_c3t_matches_float32_value checks it to 1e-6 relative.
RTOL, ATOL = 1e-5, 1e-6

STRINGS = {"title", "wna_trms4osc_pars_file_name", "ena_trms4osc_pars_file_name"}
# Fortran line names that do not map one-to-one to a Params attribute.
SKIP = {"seed"}  # compared separately below (kept as read)


def _bt12_expected(ref, which):
    """Fortran BT12 dump lines -> the comparable arrays of a Bt12Pars."""
    return {
        "nm": int(ref[f"{which}_nm"][0]),
        "nr": int(ref[f"{which}_nr"][0]),
        "m": np.array(ref[f"{which}_m"], float),
        "logr": np.array(ref[f"{which}_logr"], float),
    }


@pytest.mark.parametrize("case", CASES)
def test_read_params_matches_fortran(case):
    path, tdflag = CASES[case]
    ref = read_name_values(REF / f"get_params_{case}.txt")
    p = read_params(path, tdflag=tdflag)
    names = {f.name for f in dataclasses.fields(Params)}
    checked = 0
    for name, tokens in ref.items():
        if name in ("wna_nm", "ena_nm") or name[:4] in ("wna_", "ena_") and name not in STRINGS:
            continue  # BT12 tables, below
        if name in STRINGS:
            got = getattr(p, name)
            want = " ".join(tokens)
            assert got.strip() == want.strip(), name
            checked += 1
            continue
        assert name in names, f"Fortran value {name} has no Params field"
        got = np.atleast_1d(np.asarray(getattr(p, name), dtype=float))
        want = np.array(tokens, dtype=float)
        np.testing.assert_allclose(got, want, rtol=RTOL, atol=ATOL, err_msg=name)
        checked += 1
    assert checked > 80


def test_ena_bt12_tables_match_fortran():
    path, tdflag = CASES["ena_rv"]
    ref = read_name_values(REF / "get_params_ena_rv.txt")
    p = read_params(path, tdflag=tdflag)
    for which in ("wna", "ena"):
        t = getattr(p, f"bt12{which}")
        exp = _bt12_expected(ref, which)
        assert (t.nm, t.nr) == (exp["nm"], exp["nr"])
        np.testing.assert_allclose(t.m, exp["m"], rtol=RTOL)
        np.testing.assert_allclose(t.logr, exp["logr"], rtol=RTOL, atol=1e-6)
        for k in range(7):  # Fortran dump runs magnitude fastest, i.e. column-major of [m, r]
            want = np.array(ref[f"{which}_c{k + 1}"], float)
            np.testing.assert_allclose(t.c[k].ravel(order="F"), want, rtol=RTOL, err_msg=f"c{k + 1}")
        np.testing.assert_allclose(t.td_rv_pga.ravel(order="F"), np.array(ref[f"{which}_pga"], float), rtol=RTOL)
        np.testing.assert_allclose(t.td_rv_pgv.ravel(order="F"), np.array(ref[f"{which}_pgv"], float), rtol=RTOL)


def test_td_mode_does_not_load_bt12_tables():
    p = read_params(CASES["ena_td"][0], tdflag=True)
    assert p.bt12wna is None and p.bt12ena is None


def test_seed_kept_as_read():
    p = read_params(CASES["ena_td"][0], tdflag=True)
    assert p.seed == 123.0 and p.nsims == 800


def test_wrong_date_is_rejected(tmp_path):
    f = tmp_path / "old.params"
    f.write_text("!REVISION\n   01/01/20\n")
    with pytest.raises(ValueError, match="outdated"):
        read_params(f)


# ---- every params variant (build_get_params_variants.sh): all option branches of get_params -------------------
# The variants switch on each source number, stress model, finite-fault option, gsprd option, Q form, filter,
# window, timing and oscillator-correction branch; each is read in time-domain and in random-vibration mode.
VARIANT_LABELS = sorted(p.name[len("get_params_"):-4] for p in REF.glob("get_params_v_*.txt"))


@pytest.mark.parametrize("label", VARIANT_LABELS)
def test_read_params_variants_match_fortran(label, monkeypatch):
    name, mode = label[2:].rsplit("_", 1)  # v_<variant>_<td|rv>
    # the working folder of the Fortran run (build_get_params_variants.sh): the copy of run_ena, or reference/harness for rv_* variants
    monkeypatch.chdir(HARNESS if name.startswith("rv_") else RUN_ENA)
    p = read_params(REF / "variants" / f"{name}.params", tdflag=(mode == "td"))
    ref = read_name_values(REF / f"get_params_{label}.txt")
    names = {f.name for f in dataclasses.fields(Params)}
    for key, tokens in ref.items():
        if key in STRINGS:
            assert getattr(p, key).strip() == " ".join(tokens).strip(), key
        elif key[:4] in ("wna_", "ena_"):
            continue
        else:
            assert key in names, key
            got = np.atleast_1d(np.asarray(getattr(p, key), dtype=float))
            np.testing.assert_allclose(got, np.array(tokens, dtype=float), rtol=RTOL, atol=ATOL, err_msg=key)


def test_variants_cover_every_get_params_branch():
    seen = {"numsource": set(), "istress": set(), "nlines": set(), "gsprd": set(), "fr1_neg": set(),
            "osc": set(), "hcut": set(), "window": set(), "iran": set()}
    for label in VARIANT_LABELS:
        d = read_name_values(REF / f"get_params_{label}.txt")
        seen["numsource"].add(int(d["numsource"][0]))
        seen["istress"].add(int(d["istress_model"][0]))
        seen["nlines"].add(int(d["nlines_f_ff"][0]))
        seen["gsprd"].add(int(d["i_gsprd_option"][0]))
        seen["fr1_neg"].add(float(d["fr1"][0]) < 0)
        seen["osc"].add(int(d["osc_crrctn"][0]))
        seen["hcut"].add(int(d["itype_hcfilt"][0]))
        if "indxwind" in d:
            seen["window"].add(int(d["indxwind"][0]))
            seen["iran"].add(int(d["iran_type"][0]))
    assert seen["numsource"] == set(range(1, 14))
    assert seen["istress"] >= {1, 2, 3, 4, 5}
    assert seen["nlines"] >= {0, 1, 2, 3, 999, 1000}
    assert seen["gsprd"] >= set(range(0, 8))
    assert seen["fr1_neg"] == {True, False}
    assert seen["osc"] >= set(range(0, 6))
    assert seen["hcut"] >= {0, 1, 2}
    assert seen["window"] == {0, 1} and seen["iran"] == {0, 1}


def test_c3t_matches_float32_value():
    """c3t_f_ff is 5.5879354e-9 in the Fortran build for the ENA f_ff lines (nlines_f_ff = 3), not zero."""
    p = read_params(CASES["ena_td"][0], tdflag=True)
    want = float(read_name_values(REF / "get_params_ena_td.txt")["c3t_f_ff"][0])
    assert abs(p.c3t_f_ff - want) <= 1e-6 * abs(want)


def test_bt12_table_larger_than_the_fortran_arrays_is_read_and_used(tmp_path):
    """bt12osc.fi dimensions the tables 13 by 15. A 14 by 16 table is read in full, and at a table node the
    interpolating functions return the value of the node (hand-computed from the coefficients)."""
    from smsim.duration import bt12_td_rv_for_pga_or_pgv_f, bt12osc_eval_eq, drms_dex_f
    from smsim.params import _read_bt12

    nm, nr = 14, 16
    rng = np.random.default_rng(3)
    c = rng.uniform(0.5, 2.0, size=(7, nm, nr))
    pga = rng.uniform(1.0, 1.1, size=(nm, nr))
    pgv = rng.uniform(1.0, 1.1, size=(nm, nr))
    mags = 2.0 + 0.5 * np.arange(nm)
    rps = 2.0 * 1.4 ** np.arange(nr)
    lines = ["title", "nm, nr:", f"{nm} {nr}", "header"]
    for i in range(nr):
        for j in range(nm):
            vals = [mags[j], rps[i], *c[:, j, i], pga[j, i], pgv[j, i]]
            lines.append(" ".join(repr(float(v)) for v in vals))
    path = tmp_path / "big.pars"
    path.write_text("\n".join(lines) + "\n")
    bt = _read_bt12(path)
    assert (bt.nm, bt.nr) == (nm, nr) and bt.c.shape == (7, nm, nr)
    np.testing.assert_allclose(bt.m, mags)
    np.testing.assert_allclose(bt.c, c)
    np.testing.assert_allclose(bt.td_rv_pgv, pgv)
    np.testing.assert_allclose(bt.logr, np.log10(np.float32(rps)), rtol=1e-6)
    j, k = 12, 14  # nodes beyond the Fortran limits of 13 and 15 are not needed, but j + 1 and k + 1 exist
    got = drms_dex_f(0.3, mags[j], rps[k], 0.05, bt)
    want = bt12osc_eval_eq(0.3, 0.05, *c[:, j, k])
    assert got == pytest.approx(want, rel=2e-6)
    assert bt12_td_rv_for_pga_or_pgv_f(mags[j], rps[k], bt.td_rv_pga, bt) == pytest.approx(pga[j, k], rel=2e-6)

