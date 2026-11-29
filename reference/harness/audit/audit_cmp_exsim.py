"""Helpers of python/tests/exsim/test_fast_audit_exsim.py: run exsim (exact) or exsim.fast on an audit case and compare the output
files with the gfortran files of reference/data/audit/exsim/<case>/fortran/.

File comparison: token by token. Integer tokens must be equal. A real token is measured in units of the last printed digit of the
reference token. Samples of the acceleration and Husid files (two tokens per line) are measured as a fraction of the series peak.
"""

import contextlib
import io
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
DATA = REPO / "reference" / "data" / "audit" / "exsim"
if str(REPO / "python") not in sys.path:
    sys.path.insert(0, str(REPO / "python"))

NOT_OUTPUT = {"screen.txt", "returncode.txt", "case.json"}
SKIP = ("For site",)


def cases():
    return sorted(p.name for p in DATA.iterdir() if p.is_dir()) if DATA.exists() else []


def ulp(tok):
    t = tok.upper()
    if "E" in t:
        mant, exp = t.split("E")
        nd = len(mant.split(".")[1]) if "." in mant else 0
        try:
            return 10.0 ** (int(exp) - nd)
        except ValueError:
            return 1.0
    return 10.0 ** -len(t.split(".")[1]) if "." in t else 1.0


def tokens(text):
    out = []
    for ln in text.replace("\r\n", "\n").split("\n"):
        t = ln.replace(":", ": ").split()
        if t and not ln.lstrip().startswith(SKIP):
            out.append(t)
    return out


def run(case, workdir, mode, threads=1):
    """Run on a copy of the case inputs in workdir. Returns (input names, screen text, exception or None)."""
    import shutil

    from exsim.params import read_params

    workdir = Path(workdir)
    d = DATA / case
    for f in d.iterdir():
        if f.is_file() and f.name != "case.json":
            shutil.copy(f, workdir / f.name)
    inputs = {f.name for f in workdir.iterdir()}
    buf = io.StringIO()
    err = None
    cwd = os.getcwd()
    os.chdir(workdir)
    try:
        with contextlib.redirect_stdout(buf):
            try:
                if mode == "fast":
                    from exsim.fast import run_exsim_fast
                    p = read_params(f"{case}.params")
                    run_exsim_fast(p, outdir=".", threads=threads)
                else:
                    from exsim.simulate import run_exsim
                    p = read_params(f"{case}.params")
                    run_exsim(p, outdir=".")
            except BaseException as e:  # noqa: BLE001  (FortranStop and others end the run)
                if isinstance(e, KeyboardInterrupt):
                    raise
                err = e
    finally:
        os.chdir(cwd)
    return inputs, buf.getvalue(), err


def kind_of(fname):
    for k in ("_acc_s", "_husid_s", "_psa_fs_s", "_distances_psa", "_hypo_info", "_h_f0", "_times_s", "_parameters"):
        if k in fname:
            return k.strip("_").split("_s")[0] if k.endswith("_s") else k.strip("_")
    return "other"


def compare_text(got_text, want_text, series=False):
    got, want = tokens(got_text), tokens(want_text)
    res = dict(units=0.0, rel=0.0, peak=0.0, problems=[], worst="")
    if len(got) != len(want):
        res["problems"].append(f"{len(got)} lines, reference {len(want)}")
        return res
    peak = 0.0
    if series:
        for r in want:
            if len(r) == 2:
                try:
                    peak = max(peak, abs(float(r[1])))
                except ValueError:
                    pass
    for n, (a, b) in enumerate(zip(got, want), 1):
        if len(a) != len(b):
            res["problems"].append(f"line {n}: {a[:5]} / {b[:5]}")
            continue
        for x, y in zip(a, b):
            if x == y:
                continue
            try:
                fx, fy = float(x), float(y)
            except ValueError:
                res["problems"].append(f"line {n}: {x!r} vs {y!r}")
                continue
            if x.lstrip("+-").isdigit() and y.lstrip("+-").isdigit():
                res["problems"].append(f"line {n}: integer {x} vs {y}")
                continue
            d = abs(fx - fy)
            if series and peak and len(a) == 2:
                if d / peak > res["peak"]:
                    res["worst"] = f"line {n}: {x} vs {y} (peak {peak:g})"
                res["peak"] = max(res["peak"], d / peak)
                continue
            u = d / ulp(y)
            if u > res["units"]:
                res["worst"] = f"line {n}: {x} vs {y}"
            res["units"] = max(res["units"], u)
            if abs(fy) > 0:
                res["rel"] = max(res["rel"], d / abs(fy))
    return res


def compare_dirs(work, ref_dir, ref_names=None):
    """Per kind of file: maxima over the files; plus the problems (missing or extra files, structure, integers)."""
    ref_dir = Path(ref_dir)
    names = ref_names or sorted(f.name for f in ref_dir.iterdir() if f.is_file() and f.name not in NOT_OUTPUT and f.name.endswith(".out"))
    got_names = sorted(f.name for f in Path(work).glob("*.out"))
    stats, problems = {}, []
    if got_names != names:
        problems.append(f"files: got {got_names}, reference {names}")
    for n in names:
        g = Path(work) / n
        if not g.exists():
            continue
        k = kind_of(n)
        r = compare_text(g.read_text(errors="replace"), (ref_dir / n).read_text(errors="replace"), series=k in ("acc", "husid"))
        problems += [f"{n}: {p}" for p in r["problems"][:3]]
        s = stats.setdefault(k, dict(units=0.0, rel=0.0, peak=0.0, worst=""))
        for key in ("units", "rel", "peak"):
            if r[key] > s[key]:
                s["worst"] = f"{n} {r['worst']}"
            s[key] = max(s[key], r[key])
    return stats, problems
