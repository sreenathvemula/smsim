"""The Fortran program has fixed array sizes (3000 sites, 10 spreading segments, 6 path-duration hinges, 10 output
frequencies, 500 response frequencies, 500 amplification-table points, 70000 samples in padding and MavroPapa).
The port has none. Each test runs an input beyond one of these sizes and compares it with an equivalent input
that is inside the Fortran size: the same function written with more table points, or the same sites in a shorter
list. The runs use one subfault, one simulation and a short record so that they stay small.
"""

import numpy as np
import pytest

from _exrun import VARIANTS, run_python, tokens
from exsim.params import read_params
from exsim.path import dur_path_cmp, gsprd_f_params
from exsim.site import amplf
from exsim.timeseries import padding

F = np.float32
BASE = (VARIANTS / "base.params").read_text()

SITES_BASE = "  15              45\n  40            90\n stop\n"
SPREADING_BASE = "    3\n      1.0 -1.3 0.0 6.5\n     70.0 +0.2 0.0 6.5\n    140.0 -0.5 0.0 6.5\n"
HINGES_BASE = "    4\n    0.0 0.0\n   10.0 0.0\n   70.0 9.6\n  130.0 7.8\n"
CRUSTAL_FILE = (VARIANTS / "crustal_amps_sample.txt").read_text()


def make_text(stem, **changes):
    """The text of base.params for one subfault, one simulation and a 1 s pad, with the replaced blocks.

    changes maps one of the names below to the new text of that block.
    """
    blocks = {
        "fault": ("  6.0  4.0  1.5 1.5 70.0\n", "  1.4  1.2  1.5 1.5 70.0\n"),
        "time": (" 4.0 4.0 0.01 309.0 2\n", " 1.0 1.0 0.02 309.0 1\n"),
        "site_files": (" Y\n!Output file names stem:\n", " N\n!Output file names stem:\n"),
        "stem": (" run_base\n", f" {stem}\n"),
        "nfreq": ("  8 0.2   20.\n", "  8 0.2   20.\n"),
        "nfout": (" 4 \n!frequency (-1.0, 99.0 for pgv, pga):\n -1.0 99.0 0.5 5.0\n",) * 2,
        "sites": (SITES_BASE, SITES_BASE),
        "spreading": (SPREADING_BASE, SPREADING_BASE),
        "hinges": (HINGES_BASE, HINGES_BASE),
        "crustal": ("  crustal_amps_sample.txt\n", "  crustal_amps_sample.txt\n"),
        "site_amps": ("  site_amps_sample.txt\n", "  site_amps_sample.txt\n"),
    }
    text = BASE
    for key, (old, new) in blocks.items():
        new = changes.get(key, new)
        assert old in text, key
        text = text.replace(old, new)
    unused = set(changes) - set(blocks)
    assert not unused, unused
    return text


def run_text(tmp_path, stem, text, files=None):
    """Run the Python program on params text in its own folder. Returns the folder; the run must not stop."""
    work = tmp_path / stem
    work.mkdir()
    (work / f"{stem}.params").write_text(text)
    for name, content in (files or {}).items():
        (work / name).write_text(content)
    work, screen, err = run_python(stem, workdir=work)
    assert err is None, repr(err) + screen[-500:]
    return work


def rows_of(work, stem, kind="distances_psa"):
    return tokens((work / f"{stem}_{kind}.out").read_text())


def same_rows(a, b, rtol, what):
    """Rows with equal tokens, numbers within rtol (for runs whose float32 roundings can differ in the last digit)."""
    assert len(a) == len(b), what
    for n, (ra, rb) in enumerate(zip(a, b)):
        assert len(ra) == len(rb), (what, n)
        for x, y in zip(ra, rb):
            if x != y:
                np.testing.assert_allclose(float(x), float(y), rtol=rtol, atol=0.0, err_msg=f"{what} row {n}")


def amps_file(freq, amp):
    return f"{len(freq)} ! nfrequencies\n" + "".join(f" {float(F(f))!r} {float(F(a))!r}\n" for f, a in zip(freq, amp))


def test_padding_above_fortran_limit():
    x = np.ones(140000, dtype=F)
    out, n = padding(x, 140000)  # Fortran stops with "Burp" above 131072 points
    assert n == 262144 and len(out) == 262144 and out[:140000].all() and not out[140000:].any()


def test_more_than_3000_sites(tmp_path):
    """3001 sites: the first sites give the same results as a run with only those sites (the generator state
    runs on from site to site, so the sites before the extra ones are not affected by them)."""
    sites = "".join(f"  {10 + k % 10} {45 + 0.01 * (k % 7):.2f}\n" for k in range(3001))
    long_run = run_text(tmp_path, "sites_3001", make_text("sites_3001", sites=sites + " stop\n"))
    short_sites = "".join(sites.splitlines(keepends=True)[:5]) + " stop\n"
    short_run = run_text(tmp_path, "sites_5", make_text("sites_5", sites=short_sites))
    a = rows_of(long_run, "sites_3001")
    b = rows_of(short_run, "sites_5")
    assert len(a) == 3001 + 1 + 1 and a[-1][0] == "3001"  # header text, column header, one row per site
    assert a[:2 + 5][2:] == b[2:]
    assert read_params(str(long_run / "sites_3001.params"), base_dir=str(long_run)).numberOfSites == 3001


def test_more_than_ten_spreading_segments(tmp_path):
    """Twelve segments, the first segment of the base table split at ten points with the same slope: the same function."""
    rlow = [1.0, 8.0, 15.0, 22.0, 29.0, 36.0, 43.0, 50.0, 57.0, 64.0]
    block = "   12\n" + "".join(f"  {r} -1.3 0.0 6.5\n" for r in rlow) + "     70.0 +0.2 0.0 6.5\n    140.0 -0.5 0.0 6.5\n"
    stem12, stem3 = "segs_12", "segs_3"
    text12 = make_text(stem12, spreading=block)
    text3 = make_text(stem3)
    p12 = read_params(_write(tmp_path, stem12, text12), base_dir=str(VARIANTS))
    p3 = read_params(_write(tmp_path, stem3, text3), base_dir=str(VARIANTS))
    assert p12.nsprd_segs == 12 and p3.nsprd_segs == 3
    r = np.array([0.5, 1.0, 5.0, 8.0, 20.0, 40.0, 63.9, 64.0, 69.0, 70.0, 100.0, 139.0, 140.0, 300.0], dtype=F)
    g12, g3 = gsprd_f_params(p12), gsprd_f_params(p3)
    np.testing.assert_allclose([g12(x) for x in r], [g3(x) for x in r], rtol=2e-6)
    long_run = run_text(tmp_path, stem12, text12)
    short_run = run_text(tmp_path, stem3, text3)
    same_rows(rows_of(long_run, stem12), rows_of(short_run, stem3), 1e-4, "distances_psa")


def _write(folder, stem, text):
    path = folder / f"{stem}.params"
    path.write_text(text)
    return str(path)


def test_more_than_six_path_duration_hinges(tmp_path):
    """Nine hinges, five of them added on the straight line between two hinges of the base table: the same function."""
    extra = [(20.0, 1.6), (30.0, 3.2), (40.0, 4.8), (50.0, 6.4), (60.0, 8.0)]
    pts = [(0.0, 0.0), (10.0, 0.0)] + extra + [(70.0, 9.6), (130.0, 7.8)]
    block = f"    {len(pts)}\n" + "".join(f"  {r} {d}\n" for r, d in pts)
    assert len(pts) == 9
    r4, d4 = [0.0, 10.0, 70.0, 130.0], [0.0, 0.0, 9.6, 7.8]
    r9, d9 = [r for r, _ in pts], [d for _, d in pts]
    x = np.array([0.0, 5.0, 10.0, 15.0, 25.0, 33.3, 40.0, 59.0, 69.9, 70.0, 100.0, 130.0, 200.0], dtype=F)
    np.testing.assert_allclose(dur_path_cmp(x, r9, d9, 0.04), dur_path_cmp(x, r4, d4, 0.04), rtol=1e-5, atol=1e-6)
    long_run = run_text(tmp_path, "hinges_9", make_text("hinges_9", hinges=block))
    short_run = run_text(tmp_path, "hinges_4", make_text("hinges_4"))
    same_rows(rows_of(long_run, "hinges_9"), rows_of(short_run, "hinges_4"), 1e-4, "distances_psa")
    assert read_params(str(long_run / "hinges_9.params"), base_dir=str(long_run)).ndur_hinges == 9


def test_more_than_500_response_frequencies(tmp_path):
    """501 log-spaced response frequencies: the first, middle and last are those of a run with 3 frequencies
    and have the same PSA and Fourier amplitude."""
    freq_block = "  501 0.2   20.\n"
    long_run = run_text(tmp_path, "nfreq_501", make_text("nfreq_501", nfreq=freq_block, site_files=" Y\n!Output file names stem:\n"))
    short_run = run_text(tmp_path, "nfreq_3", make_text("nfreq_3", nfreq="  3 0.2   20.\n", site_files=" Y\n!Output file names stem:\n"))
    a = rows_of(long_run, "nfreq_501", "psa_fs_s001")[-501:]
    b = rows_of(short_run, "nfreq_3", "psa_fs_s001")[-3:]
    assert len(a) == 501
    same_rows([a[0], a[250], a[500]], b, 1e-3, "psa_fs_s001")
    assert float(a[250][0]) == pytest.approx(float(b[1][0]), rel=1e-4)


def test_more_than_500_amplification_points(tmp_path):
    """Crustal and site tables with 501 or more points, on the straight lines of the short tables: the same function."""
    f0 = np.array([0.5, 1.0, 2.0, 5.0, 10.0])
    a0 = np.array([1.0, 1.13, 1.22, 1.36, 1.41])
    fc = np.unique(np.concatenate([f0, np.linspace(0.5, 10.0, 499)]))
    ac = np.interp(fc, f0, a0)
    fs = np.linspace(0.1, 50.0, 501)
    assert len(fc) > 500 and len(fs) > 500
    big = {"crustal_big.txt": amps_file(fc, ac), "site_big.txt": amps_file(fs, np.ones(501))}
    small_files = {"crustal_amps_sample.txt": CRUSTAL_FILE, "site_amps_sample.txt": (VARIANTS / "site_amps_sample.txt").read_text()}
    big_text = make_text("amps_big", crustal="  crustal_big.txt\n", site_amps="  site_big.txt\n")
    long_run = run_text(tmp_path, "amps_big", big_text, files=big)
    short_run = run_text(tmp_path, "amps_small", make_text("amps_small"), files=small_files)
    p = read_params(str(long_run / "amps_big.params"), base_dir=str(long_run))
    assert p.n_crustal_amps == len(fc) and p.n_site_amps == 501
    x = np.array([0.1, 0.5, 0.7, 1.0, 1.5, 3.0, 7.5, 10.0, 12.0], dtype=F)
    np.testing.assert_allclose(amplf(x, p.freq_crustal_amps, p.amp_crustal_amps, p.n_crustal_amps),
                               amplf(x, f0, a0, 5), rtol=2e-6)
    assert np.all(amplf(x, p.freq_site_amps, p.amp_site_amps, p.n_site_amps) == 1.0)
    same_rows(rows_of(long_run, "amps_big"), rows_of(short_run, "amps_small"), 1e-4, "distances_psa")


def test_more_than_ten_output_frequencies(tmp_path):
    """Twelve output frequencies: the first ten groups of every row equal those of a run with ten."""
    head = " {n} \n!frequency (-1.0, 99.0 for pgv, pga):\n -1.0 99.0 0.1 0.5 1.0 2.5 5.0 9.99 10.0 25.0{more}\n"
    runs = {}
    for stem, n, more in (("nfout_10", 10, ""), ("nfout_12", 12, " 3.0 7.0")):
        work = run_text(tmp_path, stem, make_text(stem, nfout=head.format(n=n, more=more)))
        runs[stem] = rows_of(work, stem)
    a, b = runs["nfout_12"], runs["nfout_10"]
    assert [len(r) for r in a[-2:]] == [11 + 36] * 2 and [len(r) for r in b[-2:]] == [11 + 30] * 2
    for ra, rb in zip(a[-2:], b[-2:]):
        assert ra[:11 + 30] == rb[:11 + 30]
        assert ra[11 + 30] == "3.000E+00" and ra[11 + 33] == "7.000E+00"
