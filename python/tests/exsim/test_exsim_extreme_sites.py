"""More than 999 sites with the per-site files on.

Fortran writes the site number with i3 (h_f0 and duration records, the parameters echo), i2 (the elapsed-time line)
and i3.3 (the file names <stem>_times_sNNN.out, _acc_, _husid_, _psa_fs_). Site 1000 and above print as ***, so
all of those sites would write the one file named s***. The Python program widens a field, or the number in a file
name, only when the site number needs more digits. Every field and name that Fortran can write stays the same.
"""

import contextlib
import io
import os
import re
import shutil

from _exrun import VARIANTS, tokens
from exsim.output import site_w
from exsim.params import read_params
from exsim.simulate import run_exsim

BASE = (VARIANTS / "base.params").read_text()
KINDS = ("times", "acc", "husid", "psa_fs")


def small_text(stem, sites):
    """base.params with one subfault, one simulation, a short record and the given site list."""
    text = BASE
    for old, new in (
            ("  6.0  4.0  1.5 1.5 70.0\n", "  1.4  1.2  1.5 1.5 70.0\n"),
            (" 4.0 4.0 0.01 309.0 2\n", " 0.5 0.5 0.1 309.0 1\n"),
            ("  8 0.2   20.\n", "  3 0.5   5.\n"),
            (" run_base\n", f" {stem}\n"),
            ("  15              45\n  40            90\n stop\n", "".join(f"  {s}\n" for s in sites) + " stop\n")):
        assert old in text, old
        text = text.replace(old, new)
    return text


def run_sites(folder, stem, sites):
    """Run the program on the sites in folder (which gets the amplification files). Returns the Params."""
    folder.mkdir()
    for f in VARIANTS.glob("*"):
        if f.is_file() and f.suffix != ".params":
            shutil.copy(f, folder / f.name)
    (folder / f"{stem}.params").write_text(small_text(stem, sites))
    cwd = os.getcwd()
    os.chdir(folder)
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            p = read_params(f"{stem}.params")
            run_exsim(p, outdir=".")
    finally:
        os.chdir(cwd)
    return p


def test_site_field_width():
    """Fortran width for a number that fits, more only when it does not."""
    assert [site_w(3, n) for n in (1, 999, 1000, 99999)] == [3, 3, 4, 5]
    assert [site_w(2, n) for n in (1, 99, 100, 1005)] == [2, 2, 3, 4]
    assert [site_w(5, n) for n in (1, 3001, 99999, 100000)] == [5, 5, 5, 6]


def test_more_than_999_sites_get_their_own_files(tmp_path):
    n = 1005
    sites = [f"{10 + k % 10} {45 + 0.5 * (k % 7)}" for k in range(n)]
    stem = "sites_1005"
    work = tmp_path / "long"
    assert run_sites(work, stem, sites).numberOfSites == n

    names = {f.name for f in work.iterdir()}
    assert not any("*" in f for f in names), "a file name with ***"
    for kind in KINDS:
        got = sorted((f for f in names if re.fullmatch(rf"{stem}_{kind}_s\d+\.out", f)), key=lambda f: int(f[:-4].rsplit("_s", 1)[1]))
        assert got == [f"{stem}_{kind}_s{i:03d}.out" for i in range(1, n + 1)], kind

    # every file holds the number of its own site
    for i in (1, 999, 1000, 1001, 1005):
        acc = (work / f"{stem}_acc_s{i:03d}.out").read_text().split("\n")
        hus = (work / f"{stem}_husid_s{i:03d}.out").read_text().split("\n")
        psa = (work / f"{stem}_psa_fs_s{i:03d}.out").read_text().split("\n")
        assert acc[2] == f"*** Site #{i:4d}", acc[2]
        assert hus[2] == f"*** Site #{i:4d}", hus[2]
        assert psa[2] == f"*******     Site #{i:4d}", psa[2]
    # a shared file name would leave the data of the last site in all of them
    assert (work / f"{stem}_acc_s1000.out").read_text() != (work / f"{stem}_acc_s1001.out").read_text()

    # the summary files and the parameters echo name every site in full
    for name in ("h_f0", "hypo_info_dur_75_05", "distances_psa"):
        text = (work / f"{stem}_{name}.out").read_text()
        assert "***" not in text, name
        first = [r[0] for r in tokens(text) if r[0].isdigit()]
        assert first[-1] == str(n) and "1000" in first and "999" in first, name
    par = (work / f"{stem}_parameters.out").read_text()
    assert "***" not in par and "**" not in par.replace("*****", "")
    assert "For site 1000 siteLocation" in par and "For site 1005 siteLocation" in par
    assert re.search(r"For site +1000 elapsed time", par) and re.search(r"For site +1005 elapsed time", par)

    # sites 1 to 999 are written as in Fortran: the files of the first sites equal those of a run with only 7 sites
    stem7 = "sites_7"
    short = tmp_path / "short"
    run_sites(short, stem7, sites[:7])
    for kind in KINDS:
        for i in (1, 7):
            a = tokens((work / f"{stem}_{kind}_s{i:03d}.out").read_text().replace(stem, "S"))
            b = tokens((short / f"{stem7}_{kind}_s{i:03d}.out").read_text().replace(stem7, "S"))
            assert a == b, (kind, i)
    for name in ("h_f0", "hypo_info_dur_75_05", "distances_psa"):
        a = tokens((work / f"{stem}_{name}.out").read_text())[:6]
        b = tokens((short / f"{stem7}_{name}.out").read_text())[:6]
        assert a == b, name
