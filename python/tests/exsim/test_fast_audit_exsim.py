"""Independent audit of exsim.fast against fresh gfortran runs of Boore's EXSIM_DMB on random params files.

Cases: reference/data/audit/exsim/<case>/ (made by reference/harness/audit/audit_gen_exsim.py with a fixed seed, run with
run_audit_fortran_exsim.py; the Fortran output is in <case>/fortran/). Every case draws M 4.6 to 7.0, stress, fault length and width
from M, subfault counts 2x1 to 7x5, strike and dip, fault type (R, S, N, U), hypocentre options (random 1 to 3, or fixed), rise time
type, dynamic corner frequency flag, slip weights (uniform, random), scale factor 1 to 3, analytical pulse on or off, spreading,
Q, path duration, kappa or fmax, low cut, window, dt, nsims, seeds, crustal and site amplification tables, averaging flags,
site coordinate types 1 to 3 (with and without moving the origin), 1 to 3 sites.

Claims checked (README_fast.md of exsim.fast): every integer token equals Fortran; a real token of a summary file differs by at most
1 unit of its last printed digit, except the Fourier amplitude column of the psa_fs files, which differs by at most 4 units without
and 10 units with the analytical pulse; a sample of an acceleration or Husid file differs by at most 8.3e-5 of the series peak
(8.2e-5 in test_fast_exsim.py, 3.7e-5 in these random cases). Each case is run with the exact port (a check of the harness), with
exsim.fast, and the files of fast are compared with Fortran and with the exact port. `pytest -s` prints the maxima.

The psa_fs claim and its cause. The largest differences are in the average Fourier amplitude at the highest frequency of the file
(25 Hz in x05), where the spectrum is 3e-3 of its largest value: 10 units = 1.8e-4 relative with the pulse (x05, x36, x20) and 4 units =
1.2e-4 without it (x38), measured over the 40 cases (10 of them with a pulse). The two tests at the end show that Fortran's float32
arithmetic causes them, not the fast code:
    pulse        MavroPapa in float32 (exsim) and in float64 (fast) on the same input series differ by 4e-6 to 2e-5 of the peak and
                 by 2.5e-5 to 4e-5 in the amplitude at the highest frequency. The float64 routine moves by 1.3e-6 or less in that
                 amplitude when its input is perturbed by float32 rounding (6e-8 relative), so the difference is the float32
                 rounding inside the pulse step (||A| - |A_pulse|| is a cancellation), not an effect of the input.
    no pulse     exsim with a float64 transform in place of the float32 FORK is nearer to the fast values (x38: the largest relative
                 difference of the amplitudes falls from 2.5e-4 to 1.2e-4). The rest is the float32 storage and addition of the
                 subfault series.
"""

import json
import os
import shutil
import sys
import tempfile
from pathlib import Path

import pytest

HARNESS = Path(__file__).resolve().parents[3] / "reference" / "harness" / "audit"
sys.path.insert(0, str(HARNESS))
import audit_cmp_exsim as E  # noqa: E402

UNITS_MAX = 1.01     # README: 1 unit of the last printed digit
PSA_FS_UNITS = {False: 4.01, True: 10.01}  # psa_fs without and with the pulse: measured 4 (x38) and 10 (x05), see the docstring
SERIES_MAX = 8.3e-5  # README: 8.2e-5 of the series peak (68 variants of test_fast_exsim.py); 3.7e-5 in these cases
CASES = E.cases()
RUNS = {}
MEASURED = {}


@pytest.fixture(scope="session")
def scratch(tmp_path_factory):
    return tmp_path_factory.mktemp("audit_exsim")


def run(scratch, case, mode):
    if (case, mode) not in RUNS:
        w = scratch / f"{case}_{mode}"
        w.mkdir()
        RUNS[(case, mode)] = (w,) + E.run(case, w, mode)
    return RUNS[(case, mode)]


def ref_names(case):
    d = E.DATA / case / "fortran"
    return sorted(f.name for f in d.iterdir() if f.is_file() and f.name.endswith(".out"))


def pulse_on(w, case):
    """True if the params file of the case switches the analytical pulse on (iPapaFlag = 1)."""
    from exsim.params import read_params

    cwd = os.getcwd()
    os.chdir(w)
    try:
        return int(read_params(f"{case}.params").iPapaFlag) == 1
    finally:
        os.chdir(cwd)


def check(stats, problems, label, case, units_max=UNITS_MAX, psa_fs_max=None):
    msgs = list(problems)
    for k, s in stats.items():
        MEASURED.setdefault(label, []).append(dict(case=case, kind=k, units=s["units"], peak=s["peak"], rel=s["rel"]))
        lim = psa_fs_max if (k == "psa_fs" and psa_fs_max is not None) else units_max
        if s["units"] > lim:
            msgs.append(f"{k}: {s['units']:.2f} printed units > {lim} ({s['worst']})")
        if s["peak"] > SERIES_MAX:
            msgs.append(f"{k}: series difference {s['peak']:.2e} of the peak > {SERIES_MAX:g} ({s['worst']})")
    assert not msgs, f"{case} {label}:\n  " + "\n  ".join(msgs)


@pytest.mark.parametrize("case", CASES)
def test_exact_vs_fortran(scratch, case):
    """Harness check: the exact port equals Fortran."""
    w, inputs, screen, err = run(scratch, case, "exact")
    stats, problems = E.compare_dirs(w, E.DATA / case / "fortran", ref_names(case))
    check(stats, problems, "exact-vs-fortran", case, units_max=0.0)


@pytest.mark.parametrize("case", CASES)
def test_fast_vs_fortran(scratch, case):
    w, inputs, screen, err = run(scratch, case, "fast")
    stats, problems = E.compare_dirs(w, E.DATA / case / "fortran", ref_names(case))
    check(stats, problems, "fast-vs-fortran", case, psa_fs_max=PSA_FS_UNITS[pulse_on(w, case)])


@pytest.mark.parametrize("case", CASES)
def test_fast_vs_exact(scratch, case):
    wf, _, screen_f, err_f = run(scratch, case, "fast")
    we, _, screen_e, err_e = run(scratch, case, "exact")
    assert type(err_f) is type(err_e), f"fast raised {err_f!r}, exact raised {err_e!r}"
    stats, problems = E.compare_dirs(wf, we, sorted(f.name for f in Path(we).glob("*.out")))
    check(stats, problems, "fast-vs-exact", case, psa_fs_max=PSA_FS_UNITS[pulse_on(wf, case)])


def _stages(case, mode):
    """Run the case in a temporary folder with the stage dumps. Returns (list of stages, Params)."""
    from exsim.params import read_params

    w = Path(tempfile.mkdtemp())
    for f in (E.DATA / case).iterdir():
        if f.is_file() and f.name != "case.json":
            shutil.copy(f, w / f.name)
    cwd = os.getcwd()
    os.chdir(w)
    st = []
    try:
        p = read_params(f"{case}.params")
        if mode == "fast":
            from exsim.fast import run_exsim_fast

            run_exsim_fast(p, outdir=".", stages=st)
        else:
            from exsim.simulate import run_exsim

            run_exsim(p, outdir=".", stages=st)
        return st, read_params(f"{case}.params")
    finally:
        os.chdir(cwd)
        shutil.rmtree(w, ignore_errors=True)


def _fa_top(a, p, freq_top):
    """Average Fourier amplitude at the highest frequency of the series a as computeFAcCn forms it, float64 transform."""
    import numpy as np

    F32 = np.float32
    dt = F32(p.dt)
    a = np.asarray(a, float).copy()
    n = len(a)
    dur = float(F32(F32(n - 1) * dt - F32(5.0)))
    nz, nt = int(F32(dur) / dt), int(F32(dur + F32(5.0)) / dt)
    a[nz:nt] = 0.0
    spec = float(dt) * np.abs(np.fft.rfft(a))
    dfr = float(F32(1.0) / (dt * F32(n)))
    idx = int(np.trunc(freq_top / dfr)) + np.arange(-2, 3)
    return float(np.sqrt(np.sum(0.2 * spec[idx] ** 2)))


def test_psa_fs_pulse_difference_is_float32_rounding_of_fortran():
    """x05 (pulse on): float32 MavroPapa against float64 MavroPapa on the same input differs 10 times more in the highest-frequency
    amplitude than the float64 routine moves when its input is perturbed by float32 rounding. See the module docstring."""
    import numpy as np

    from exsim.fast.engine import _mavropapa, _pulse
    from exsim.pulse import mavropapa

    st, p = _stages("x05", "exact")
    F32 = np.float32
    nf = p.nfreq
    freq_top = float(p.freq2)
    rng = np.random.default_rng(1)
    totals = [v[1] for v in st if v[0] == "total"]
    ratios, own = [], []
    for tot in totals:
        n = len(tot)
        tot32 = np.asarray(tot, dtype=F32)
        out_a, _ = mavropapa(tot32.copy(), n, p.PapaGama, p.PapaNu, p.PapaT0, F32(p.amag), p.PapaPeak, F32(p.dt))
        pulse = _pulse(n, p, F32(p.amag), float(F32(p.dt)))
        out_b = _mavropapa(tot32.astype(float)[None, :], pulse, 1)[0]
        pert = tot32.astype(float) * (1.0 + 6e-8 * rng.standard_normal(n))
        out_c = _mavropapa(pert[None, :], pulse, 1)[0]
        fb = _fa_top(out_b, p, freq_top)
        d32 = abs(_fa_top(out_a, p, freq_top) - fb) / fb
        dpert = abs(_fa_top(out_c, p, freq_top) - fb) / fb
        ratios.append(d32 / max(dpert, 1e-12))
        own.append(d32)
    MEASURED.setdefault("pulse cause", []).append(dict(case="x05", kind="float32 against float64 MavroPapa", units=0.0, peak=max(own),
                                                     rel=float(np.median(ratios))))
    assert min(own) > 1.5e-5 and float(np.median(ratios)) > 10.0, (own, ratios)


def test_psa_fs_float32_transform_is_part_of_the_difference():
    """x38 (no pulse): the exact port with a float64 transform in place of the float32 FORK is nearer to the fast values."""
    import numpy as np

    import exsim.pulse as pulse_mod
    import exsim.timeseries as ts_mod

    def fork64(cx, signi):
        x = np.asarray(cx, dtype=np.complex128)
        n = x.size
        y = np.fft.fft(x) / np.sqrt(n) if signi < 0 else np.fft.ifft(x) * np.sqrt(n)
        return y.astype(np.complex64)

    sf, _ = _stages("x38", "fast")
    se, _ = _stages("x38", "exact")
    saved = (ts_mod.fork, pulse_mod.fork)
    ts_mod.fork = pulse_mod.fork = fork64
    try:
        s64, _ = _stages("x38", "exact")
    finally:
        ts_mod.fork, pulse_mod.fork = saved

    def fa(st):
        return [np.asarray(v[1], float) for v in st if v[0] == "fa"]

    def worst(a, b):
        return max(float(np.max(np.abs(x - y) / np.abs(y))) for x, y in zip(a, b))

    f32_fork, f64_fork = worst(fa(sf), fa(se)), worst(fa(sf), fa(s64))
    MEASURED.setdefault("float32 FORK cause", []).append(dict(case="x38", kind="fa fast against exact, float32 and float64 FORK",
                                                             units=f32_fork, peak=f64_fork, rel=f64_fork / f32_fork))
    assert f64_fork < 0.7 * f32_fork, (f32_fork, f64_fork)


def test_zz_report(scratch):
    out = {}
    for label, rows in MEASURED.items():
        by = {}
        for r in rows:
            s = by.setdefault(r["kind"], dict(units=0.0, peak=0.0, rel=0.0))
            for k in ("units", "peak", "rel"):
                s[k] = max(s[k], r[k])
        out[label] = by
    (E.DATA.parent / "exsim_measured.json").write_text(json.dumps(out, indent=1))
    for label, by in sorted(out.items()):
        for k, s in sorted(by.items()):
            print(f"MEASURED {label} {k}: max {s['units']:.2f} printed units, series {s['peak']:.2e} of peak, rel {s['rel']:.1e}")
