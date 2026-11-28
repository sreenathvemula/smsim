"""Tests of exsim.params against getInputParameters, getAmps and writePar of exsim_dmb.for.

Reference: reference/data/exsim/params/<label>_values.txt, _parameters.out, _stdout.txt and _status.txt, written by
reference/harness/exsim/test_exsim_params.for for the 101 params files of make_exsim_params_cases.py (run
run_exsim_params.sh). The variants change one option at a time, so that every branch of the reader runs.
"""

import io
from pathlib import Path

import numpy as np
import pytest

from exsim.params import Params, read_params, write_params, get_amps
from smsim.fortran_io import FortranStop
from _exref import REF, arr, f32, read_values, text, EXSIM_DIR

F = np.float32
VARIANTS = REF / "variants"
LABELS = (Path(__file__).resolve().parents[3] / "reference" / "harness" / "exsim"
          / "test_exsim_params.cases").read_text().split()

REAL = ("rho beta prtitn rtp fs r_ref fr1 qr1 s1q ft1 ft2 fr2 qr2 s2q c_q qt1 stq durslope fmax akappa_0 dkappadmag "
        "amagkref akappa flocut taper eps_w eta_w f_tb2te f_te_xtnd tpadl tpadt dt amag stress FaultLat FaultLon "
        "FaultStrike FaultDip h FaultLength FaultWidth dl dw stress_ref vrup_beta hyp_loc_fl hyp_loc_fw "
        "pulsingPercent PapaGama PapaNu PapaT0 PapaPeak damp freq1 freq2").split()
INT = ("nsprd_segs ndur_hinges nslope iwind iseed nsims nl nw nsubs n_hypocenters i0_in j0_in i_rise_time iDynamicFlag "
       "iflagscalefactor islipweight iPapaFlag iflagfas_avg iflagpsa_avg_over_sims iflagpsa_avg_over_hypos nfreq nfout "
       "isitecoordflag numberOfSites n_crustal_amps n_site_amps").split()
BOOL = "specify_length specify_width RandomHypocenters write_site_files move_site isitecoordflag_reset".split()
STR = "fault_type f_crustal_amps f_site_amps f_stem".split()
ARR = ("rlow a_s b_s m_s rpathdur pathdur freq_out freq_crustal_amps amp_crustal_amps freq_site_amps "
       "amp_site_amps").split()


LONG_STRINGS = {
    "title_long": ("title", "T" * 90),
    "stem_over_120": ("f_stem", "t" * 130),
    "amps_name_over_30": ("f_crustal_amps", "crustal_amps_name_longer_than_30_chars.txt"),
    "amps_name_leading_blank_30": ("f_crustal_amps", "crustal_amps_name_30_chars.txt"),
}


def has_values(label):
    return (REF / "params" / f"{label}_values.txt").exists()


def status(label):
    return int((REF / "params" / f"{label}_status.txt").read_text())


def run(label, capsys, **kw):
    capsys.readouterr()
    p = read_params(VARIANTS / f"{label}.params", base_dir=VARIANTS, **kw)
    return p, capsys.readouterr().out


def check_values(p, label):
    ref = read_values(REF / "params" / f"{label}_values.txt")
    for k in REAL:
        assert F(getattr(p, k)) == f32(ref[k][0][0]), (label, k, getattr(p, k), ref[k][0][0])
        assert isinstance(getattr(p, k), np.floating), k
    for k in INT:
        assert getattr(p, k) == int(ref[k][0][0]), (label, k)
    for k in BOOL:
        assert getattr(p, k) is (ref[k][0][0] == "T"), (label, k)
    for k in STR:
        ln = ref[k][0]
        assert getattr(p, k) == (ln[0] if ln else ""), (label, k)
    for k in ARR:
        np.testing.assert_array_equal(getattr(p, k), arr(ref[k][0]), err_msg=f"{label} {k}")
        assert getattr(p, k).dtype == F
    sw = np.array([[float(t) for t in ln[1:]] for ln in ref["slipWeights"]], dtype=F)
    assert p.slipWeights.shape == (p.nl, p.nw)
    np.testing.assert_array_equal(p.slipWeights, sw, err_msg=label)
    sites = np.array([[float(t) for t in ln[1:]] for ln in ref.get("siteLocation", [])], dtype=F).reshape(-1, 2)
    assert p.siteLocation.shape == (p.numberOfSites, 2)
    np.testing.assert_array_equal(p.siteLocation, sites, err_msg=label)


@pytest.mark.parametrize("label", LABELS)
def test_read_params_matches_fortran(label, capsys):
    """Every value the Fortran reader returns, the screen output, and the stop or runtime error."""
    fstdout = text(REF / "params" / f"{label}_stdout.txt")
    if status(label) != 0:  # Fortran run time error (bad integer, end of file)
        with pytest.raises((ValueError, EOFError)):
            read_params(VARIANTS / f"{label}.params", base_dir=VARIANTS)
        return
    if label == "nfreq_501":  # Fortran stops (array dimension 500); the port has no such limit
        p, out = run(label, capsys)
        assert out == "" and p.nfreq == 501 and p.freq2 == F(100.0)
        q = read_params(VARIANTS / "nfreq_500.params", base_dir=VARIANTS)
        assert q.nfreq == 500 and q.slipWeights.shape == p.slipWeights.shape
        return
    if label in LONG_STRINGS:
        # Fortran cuts the string to the length of its character variable (title 60, f_stem 120, amplification
        # file names 30): it truncates the name, or stops when the cut name is not a file. The port keeps the full string.
        p, out = run(label, capsys)
        assert out == ""
        what, want = LONG_STRINGS[label]
        assert getattr(p, what) == want
        assert p.n_crustal_amps == 5  # the full-name file was opened and read
        return
    if not has_values(label):  # Fortran STOP
        with pytest.raises(FortranStop):
            read_params(VARIANTS / f"{label}.params", base_dir=VARIANTS)
        assert capsys.readouterr().out == fstdout, label
        return
    p, out = run(label, capsys)
    assert out == fstdout, label
    check_values(p, label)


@pytest.mark.parametrize("label", [lb for lb in LABELS if has_values(lb) and lb not in LONG_STRINGS and lb != "nfreq_501"])
def test_write_params_matches_fortran(label):
    """writePar output, line by line and character by character."""
    p = read_params(VARIANTS / f"{label}.params", base_dir=VARIANTS)
    buf = io.StringIO()
    write_params(buf, p)
    assert buf.getvalue() == text(REF / "params" / f"{label}_parameters.out"), label


def test_every_branch_has_a_variant():
    """The variants reach each branch of getInputParameters (checked on the Fortran values and the Python state)."""
    seen = {k: set() for k in ("ftype", "spec", "nlnw1", "hyp", "slip", "papa", "move", "coord", "reset", "kappa", "stq")}
    for lb in LABELS:
        if not has_values(lb):
            continue
        v = read_values(REF / "params" / f"{lb}_values.txt")
        seen["ftype"].add(v["fault_type"][0][0][:1] if v["fault_type"][0] else " ")
        seen["spec"].add((v["specify_length"][0][0], v["specify_width"][0][0]))
        seen["nlnw1"].add(v["nl"][0][0] == "1" and v["nw"][0][0] == "1")
        seen["hyp"].add((v["RandomHypocenters"][0][0], int(v["n_hypocenters"][0][0]) > 1))
        seen["slip"].add(v["islipweight"][0][0].strip())
        seen["papa"].add(v["iPapaFlag"][0][0])
        seen["move"].add((v["move_site"][0][0], v["isitecoordflag"][0][0]))
        seen["reset"].add(v["isitecoordflag_reset"][0][0])
        seen["kappa"].add(float(v["akappa_0"][0][0]) == 0.0)
        seen["stq"].add(float(v["ft1"][0][0]) == float(v["ft2"][0][0]))
    assert {"S", "R", "N", "U", "X", " "} <= seen["ftype"]
    assert seen["spec"] == {("T", "T"), ("F", "F"), ("F", "T"), ("T", "F")}
    assert seen["nlnw1"] == {True, False}
    assert {("T", True), ("F", False), ("T", False)} <= seen["hyp"]
    assert seen["slip"] == {"-1", "0", "1"}
    assert seen["papa"] >= {"0", "1", "2"}
    assert {("T", "1"), ("T", "3"), ("F", "2"), ("F", "1"), ("F", "3")} <= seen["move"]
    assert seen["reset"] == {"T", "F"}
    assert seen["kappa"] == {True, False}
    assert seen["stq"] == {True, False}
    # stops and runtime errors
    assert sum(1 for lb in LABELS if not has_values(lb)) >= 7


def test_working_folder_is_the_default(monkeypatch):
    """Files named in the params file are opened relative to the working folder when base_dir is None."""
    monkeypatch.chdir(VARIANTS)
    p = read_params("slip_file.params")
    assert p.n_crustal_amps == 5 and p.slipWeights.shape == (12, 6)


def test_read_amps_false_and_get_amps():
    p = read_params(VARIANTS / "amps_site3.params", base_dir=VARIANTS, read_amps=False)
    assert p.n_crustal_amps == 0 and p.freq_crustal_amps is None
    get_amps(p, VARIANTS)
    assert p.n_site_amps == 3
    np.testing.assert_array_equal(p.freq_site_amps, F([0.5, 2.0, 20.0]))
    np.testing.assert_array_equal(p.amp_site_amps, F([1.0, 1.5, 0.8]))


def test_title_is_kept_at_full_length():
    """Fortran keeps 60 characters of the line (58 T after two leading blanks); the port keeps all 90."""
    p = read_params(VARIANTS / "title_long.params", base_dir=VARIANTS)
    assert p.title == "T" * 90
    p = read_params(VARIANTS / "base.params", base_dir=VARIANTS)
    assert p.title == "Runs for comparing EXSIM and SMSIM"


def test_rng_state_follows_the_random_weights():
    """p.rng continues the sequence after the weights, and p.iseed is its integer state (the echo of writePar)."""
    p = read_params(VARIANTS / "slip_random_seed7.params", base_dir=VARIANTS)
    assert p.iseed_read == -7
    assert p.rng.idum == p.iseed != p.iseed_read
    q = read_params(VARIANTS / "slip_unity.params", base_dir=VARIANTS)
    assert q.rng.idum == q.iseed == q.iseed_read == -309


def test_write_params_iseed_argument():
    p = read_params(VARIANTS / "base.params", base_dir=VARIANTS)
    buf = io.StringIO()
    write_params(buf, p, iseed=-12345)
    assert "iseed, nsims =       -12345    5" in buf.getvalue()


def test_sample_run_check_files_agree_in_everything_but_list_directed_spacing():
    """Boore's own parameters file of run_check gives the same echo as our build, up to the list-directed lines.

    Boore's exe was built with a compiler that writes list-directed REAL values with one blank between them
    (and 0.00000000E+00 for zero), gfortran 16 uses wider fields, and its empty WRITE(unit,*) is a line with one
    blank. Tokens are compared after removing that.
    """
    run_check = EXSIM_DIR / "run_check"
    p = read_params(run_check / "exsim_dmb.params", base_dir=run_check)
    buf = io.StringIO()
    write_params(buf, p)
    ours = buf.getvalue().split("\n")
    boore = (run_check / "Sites_on_radial_line_from_midpoint_parameters.out").read_text().split("\n")
    boore = [ln for ln in boore if "elapsed time" not in ln]
    n = 0
    for a, b in zip(ours, boore):
        if a != b:
            ta, tb = a.split(), b.split()
            assert len(ta) == len(tb), (a, b)
            for x, y in zip(ta, tb):
                if x != y:
                    assert float(x) == float(y), (a, b)
            n += 1
    assert n == 6  # the fr1 ... stq line, the three gspread lines, and the two empty records (one blank in Boore's file)
    assert len([ln for ln in ours if ln.strip()]) == len([ln for ln in boore if ln.strip()])
