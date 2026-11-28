"""The program reff: smsim.reff.run_reff against the output files of the original reff.for.

Reference: reference/data/reff_runs/reff_<case>_parameters.out and _distances.out, written by
reff.exe (build_standalone.sh) from the control files c_<case>.ctl made by make_reff_cases.py.
Whole files are compared token by token. The Fortran program prompts on the screen and the
Python function takes the control file name, so the screen text is not compared.
"""

import shutil
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from smsim.reff import run_reff  # noqa: E402
from smsim.fortran_io import Records  # noqa: E402
from _ref import REF  # noqa: E402

RUNS = REF / "reff_runs"
CASES = [ln.split() for ln in (REF / "reff_cases.list").read_text().split("\n") if ln.strip()]


def _tokens(path):
    return Path(path).read_text().split()


def _stem_of(name):
    return "reff_" + name if name != "shipped" else "reff_m7.0_140b_dip_90_fl_29.4_fw_9.0_dl_dw_1.5"


@pytest.mark.parametrize("name,expect", CASES, ids=[c[0] for c in CASES])
def test_reff_outputs_match_fortran(name, expect, tmp_path):
    ctl = tmp_path / f"c_{name}.ctl"
    shutil.copy(RUNS / f"c_{name}.ctl", ctl)
    stem = _stem_of(name)
    if expect == "stop":
        # Fortran stops before it opens an output file, Python raises
        assert not (RUNS / f"{stem}_distances.out").exists()
        assert not (RUNS / f"{stem}_parameters.out").exists()
        with pytest.raises(ValueError):
            run_reff(ctl, tmp_path, echo=False)
        assert list(tmp_path.glob("*.out")) == []
        return
    if expect == "pause":
        # Fortran pauses in zbrent (the root is not bracketed) and ends at the end of its input.
        # The parameters file is complete and the distances file holds the header line only.
        with pytest.raises(RuntimeError, match="bracketed"):
            run_reff(ctl, tmp_path, echo=False)
    else:
        p, results = run_reff(ctl, tmp_path, echo=False)
    for suffix in ("_parameters.out", "_distances.out"):
        ref = _tokens(RUNS / f"{stem}{suffix}")
        got = _tokens(tmp_path / f"{stem}{suffix}")
        assert len(got) == len(ref), (name, suffix, len(got), len(ref))
        bad = [(i, g, r) for i, (g, r) in enumerate(zip(got, ref)) if g != r]
        assert not bad, (name, suffix, bad[:6])
    # also the line layout (blanks inside the line), which the token test does not see
    for suffix in ("_parameters.out", "_distances.out"):
        ref = (RUNS / f"{stem}{suffix}").read_text().splitlines()
        got = (tmp_path / f"{stem}{suffix}").read_text().splitlines()
        assert got == ref, (name, suffix)


def test_all_options_are_covered_by_the_cases():
    """Every branch of getInputParameters and writePar is hit by some case."""
    seen = {"flag": set(), "move": set(), "spec_len": set(), "spec_wid": set(), "ftype": set(),
            "nseg": set()}
    from smsim.reff import get_input_parameters

    for name, expect in CASES:
        if expect != "ok":
            continue
        p = get_input_parameters(Records.from_file(RUNS / f"c_{name}.ctl"), echo=False)
        seen["flag"].add(p.isitecoordflag)
        seen["move"].add((p.move_site, p.isitecoordflag))
        seen["spec_len"].add(p.specify_length)
        seen["spec_wid"].add(p.specify_width)
        seen["ftype"].add(p.fault_type[:1])
        seen["nseg"].add(p.nsprd_segs)
    assert seen["flag"] == {1, 2, 3}
    assert (True, 3) in seen["move"] and (True, 1) in seen["move"] and (False, 3) in seen["move"]
    assert seen["spec_len"] == {True, False} and seen["spec_wid"] == {True, False}
    assert {"S", "R", "N", "U", "X"} <= seen["ftype"]
    assert {1, 2, 3, 4} <= seen["nseg"]


def test_example_script_writes_the_same_files(tmp_path):
    import subprocess

    ctl = tmp_path / "c_wc_s.ctl"
    shutil.copy(RUNS / "c_wc_s.ctl", ctl)
    script = Path(__file__).resolve().parents[1] / "examples" / "reff.py"
    env_python = sys.executable
    out = subprocess.run([env_python, str(script), str(ctl), "--outdir", str(tmp_path)],
                         capture_output=True, text=True)
    assert out.returncode == 0, out.stderr
    for suffix in ("_parameters.out", "_distances.out"):
        assert (tmp_path / f"reff_wc_s{suffix}").read_text().splitlines() ==             (RUNS / f"reff_wc_s{suffix}").read_text().splitlines()
    missing = subprocess.run([env_python, str(script), str(tmp_path / "nope.ctl")], capture_output=True, text=True)
    assert missing.returncode == 1 and "DOES NOT EXIST" in missing.stdout


def test_inputs_larger_than_the_fortran_arrays_are_accepted(tmp_path, capsys):
    """Fortran holds 10 spreading segments, 300 sites and 200 subfaults along strike or dip. The port sizes
    these from the input."""
    from smsim.reff import compute_distances, get_input_parameters

    base = (RUNS / "c_wc_s.ctl").read_text()
    # 11 spreading segments
    segs = "".join(f"      {1.0 + 10 * i} -1.0 0.0 6.5\n" for i in range(11))
    lines = base.split("\n")
    k = lines.index("    3") if "    3" in lines else [i for i, ln in enumerate(lines) if ln.strip() == "3"][0]
    text = "\n".join(lines[:k] + ["    11"] + segs.rstrip("\n").split("\n") + lines[k + 4:])
    p = get_input_parameters(Records(text), echo=False)
    assert p.nsprd_segs == 11 and len(p.rlow) == 11 and p.rlow[10] == 101.0
    # 301 sites
    sites = "".join(" 10.0 45.0\n" for _ in range(301))
    text = base.replace("   4 3", "   301 3").replace(" 14.7 2.5\n 14.7 160.0\n 31.9 0.0\n 189.4 0.0\n", sites)
    assert get_input_parameters(Records(text), echo=False).numberOfSites == 301
    # 201 subfaults along strike: the effective distance of a 20 km fault changes by less than 1 percent against 101 subfaults
    p = get_input_parameters(Records(base), echo=True)
    out = capsys.readouterr().out
    assert "Type of coordinates" in out and "SiteLat,SiteLon for Site # " in out

    def reff_for(nl):
        return compute_distances(p.FaultLat, p.FaultLon, p.FaultLength, p.FaultWidth, p.FaultStrike, p.FaultDip,
                                 p.h, 10.0, 45.0, 2, 20.0 / nl, 0.1, nl, 1, p.fr1, p.qr1, p.s1, p.ft1, p.ft2, p.fr2,
                                 p.qr2, p.s2, p.c_q, p.fq, p.r_ref, p.nsprd_segs, p.rlow, p.a_s, p.b_s, p.m_s,
                                 p.amag).reff

    assert reff_for(201) == pytest.approx(reff_for(101), rel=1e-2)
    run_reff(RUNS / "c_dl_big.ctl", tmp_path, echo=True)
    assert "Working on Site #" in capsys.readouterr().out
