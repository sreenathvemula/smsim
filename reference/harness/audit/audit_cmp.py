"""Helpers of python/tests/test_fast_audit*.py: run a driver program of python/examples on an audit case with the exact or the
fast numerics and compare the files with the stored gfortran output.

Case folders: reference/data/audit/smsim/<program>/<case>/ (inputs; fortran/ holds what Boore's program wrote).
"""

import contextlib
import importlib.util
import io
import json
import os
import shutil
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
DATA = REPO / "reference" / "data" / "audit"
SM = DATA / "smsim"
PARS = DATA / "pars"
EXAMPLES = REPO / "python" / "examples"
if str(REPO / "python") not in sys.path:
    sys.path.insert(0, str(REPO / "python"))
if str(EXAMPLES) not in sys.path:
    sys.path.insert(0, str(EXAMPLES))

MODULE = {"a_ts_drvr": "a_ts_drvr", "gm_rv_drvr": "gm_rv_drvr", "gm_td_drvr": "gm_td_drvr", "tbl_rv_drvr": "tbl_rv_drvr",
          "tmrsk_loop_rv_drvr": "tmrsk_loop_rv_drvr", "tmrsk_loop_td_drvr": "tmrsk_loop_td_drvr",
          "tsk_loop_rv": "TSKfromLoop_MRfromFile_rv_drvr", "fas_drvr": "fas_drvr", "fas_td_drvr": "fas_td_drvr",
          "fmrsk_loop_fas_drvr": "fmrsk_loop_fas_drvr"}
NOT_OUTPUT = {"screen.txt", "stdin.txt", "returncode.txt", "case.json"}
SKIP = (" Time Start", " Date:", " Time Stop", " Total elapsed", " Elapsed time", "Time Start:", "Date:", "Elapsed time",
        "Time Stop:", " Elapsed", "Elapsed")


def fortran_crashed(prog, case):
    """True if the gfortran run ended with a nonzero return code (a segmentation fault: fas_td_drvr c40, 91 standard periods)."""
    f = SM / prog / case / "fortran" / "returncode.txt"
    return f.exists() and f.read_text().strip() not in ("0", "")


def cases(prog):
    """Case names of a program. A case whose Fortran run crashed is left out: there is no output to compare."""
    if not (SM / prog).exists():
        return []
    return sorted(p.name for p in (SM / prog).iterdir() if p.is_dir() and not fortran_crashed(prog, p.name))


def load_module(prog):
    name = MODULE[prog]
    if name in sys.modules:
        return sys.modules[name]
    return importlib.import_module(name)


def prepare(prog, case, workdir):
    d = SM / prog / case
    workdir = Path(workdir)
    for f in list(d.iterdir()) + list(PARS.iterdir()):
        if f.is_file() and f.name != "case.json":
            shutil.copy(f, workdir / f.name)
    return {f.name for f in workdir.iterdir()}


def run_python(prog, case, workdir, mode):
    """Run the example program in workdir. mode 'exact' or 'fast'. Returns (set of input names, exception or None)."""
    from smsim.fast.drivers import use_fast

    inputs = prepare(prog, case, workdir)
    mod = load_module(prog)
    cwd = os.getcwd()
    os.chdir(workdir)
    err = None
    ctx = use_fast(mod) if mode == "fast" else contextlib.nullcontext()
    try:
        with ctx:
            buf = io.StringIO()
            try:
                with contextlib.redirect_stdout(buf):
                    if prog == "a_ts_drvr":
                        mod.run("a_ts_drvr.ctl", str(workdir))
                    elif prog in ("gm_rv_drvr", "gm_td_drvr", "fas_td_drvr", "fas_drvr"):
                        lines = (workdir / "stdin.txt").read_text().splitlines()
                        mod.run_driver(lines, workdir=str(workdir), echo=False)
                    elif prog == "tbl_rv_drvr":
                        mod.run_driver(["tbl_rv_drvr.ctl"], workdir=str(workdir), echo=False)
                    else:
                        mod.run("case.ctl", str(workdir))
            except BaseException as e:  # noqa: BLE001  (StopRun, EOFError: the Fortran program stopped or crashed)
                if isinstance(e, KeyboardInterrupt):
                    raise
                err = e
    finally:
        os.chdir(cwd)
    return inputs, err


def output_names(prog, case):
    d = SM / prog / case / "fortran"
    return sorted(f.name for f in d.iterdir() if f.is_file() and f.name not in NOT_OUTPUT)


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


def num(tok):
    try:
        return float(tok.replace("D", "E").replace("d", "e"))
    except ValueError:
        return None


def keep(text):
    out = []
    for ln in text.replace("\r\n", "\n").splitlines():
        if ln.strip().startswith(tuple(s.strip() for s in SKIP)):
            continue
        out.append(ln)
    return out


def diff_text(a_text, b_text):
    """Compare token by token. Returns dict(rel, ulps, nbad, problem, worst): b is the reference.
    rel: largest relative difference among tokens that differ by more than 1.001 units of the last printed digit of b.
    ulps: largest difference in units of the last printed digit of b. worst: description of the token with the largest rel."""
    A, B = keep(a_text), keep(b_text)
    res = dict(rel=0.0, ulps=0.0, ntok=0, nbeyond=0, problem=None, worst="")
    if len(A) != len(B):
        res["problem"] = f"{len(A)} lines against {len(B)}"
        return res
    for n, (x, y) in enumerate(zip(A, B), 1):
        ta, tb = x.split(), y.split()
        if len(ta) != len(tb):
            res["problem"] = f"line {n}: {len(ta)} tokens against {len(tb)}: {x.strip()[:80]} | {y.strip()[:80]}"
            return res
        for k, (s, t) in enumerate(zip(ta, tb)):
            if s == t:
                continue
            sv, tv = num(s), num(t)
            if sv is None or tv is None:
                res["problem"] = f"line {n} token {k}: {s!r} against {t!r}"
                return res
            res["ntok"] += 1
            d = abs(sv - tv)
            u = ulp(t)
            res["ulps"] = max(res["ulps"], d / u)
            if d > 1.001 * u:
                res["nbeyond"] += 1
                r = d / abs(tv) if tv else float("inf")
                if r > res["rel"]:
                    res["rel"] = r
                    res["worst"] = f"line {n} token {k}: {s} against {t}"
    return res


def read_smc_data(text):
    lines = text.splitlines()
    ints = [int(lines[11 + i][k:k + 10]) for i in range(6) for k in range(0, 80, 10)]
    ncomm = ints[15]
    data = []
    for ln in lines[27 + ncomm:]:
        data += [float(ln[k:k + 10]) for k in range(0, len(ln), 10) if ln[k:k + 10].strip()]
    return np.array(data)


def is_series(fname):
    """Files that hold a time series or a spectrum sampled at many points (columns of T A V D, frequency and amplitude)."""
    return "_avd." in fname or "time_series" in fname or "_fs.td." in fname


def diff_series(ta, tb, skip_first_row=False):
    """Series files: the numeric rows are compared column by column as a fraction of the peak of the column of the reference b;
    the other lines (headings) token by token. rel is the largest fraction over the columns after the first.

    skip_first_row: leave the first data row out of the comparison (but not out of the row count). The first row of the
    Fourier-spectra file of fas_td_drvr is the zero-frequency bin of the simulated acceleration, whose value in Fortran is
    the float32 rounding residue of the sum of the series (about 1e-7 of the largest spectral value; its ratio columns are
    ratios of such residues). A float64 transform gives 1e-16 there."""
    def split(text):
        rows, other = [], []
        for ln in keep(text):
            toks = ln.split()
            try:
                rows.append([float(t.replace("D", "E")) for t in toks]) if toks else None
            except ValueError:
                other.append(ln)
        return rows, other
    ra, oa = split(ta)
    rb, ob = split(tb)
    res = dict(rel=0.0, ulps=0.0, ntok=0, nbeyond=0, problem=None, worst="")
    if len(ra) != len(rb) or len(oa) != len(ob):
        res["problem"] = f"{len(ra)} data rows and {len(oa)} other lines against {len(rb)} and {len(ob)}"
        return res
    h = diff_text(chr(10).join(oa), chr(10).join(ob))
    if h["problem"]:
        res["problem"] = "headings: " + h["problem"]
        return res
    if not rb:
        return res
    if any(len(x) != len(y) for x, y in zip(ra, rb)):
        res["problem"] = "row lengths differ"
        return res
    A, B = np.array(ra), np.array(rb)
    if skip_first_row and len(ra) > 1:
        A, B = A[1:], B[1:]
    for j in range(1, B.shape[1]):
        peak = np.abs(B[:, j]).max() or 1.0
        d = np.abs(A[:, j] - B[:, j])
        k = int(d.argmax())
        if d[k] / peak > res["rel"]:
            res["rel"] = float(d[k] / peak)
            res["worst"] = f"column {j + 1} row {k + 1}: {A[k, j]:.5g} against {B[k, j]:.5g} (column peak {peak:.4g}) as a fraction of the peak"
    res["ulps"] = float(np.abs(A[:, 0] - B[:, 0]).max() / (np.abs(B[:, 0]).max() * 1e-6 or 1.0))
    return res


def diff_files(work, ref_dir, names, skip_dc=False):
    """Per file comparison of the files in work with those of ref_dir. smc files: data array, fraction of the peak.

    skip_dc: leave the zero-frequency row of the Fourier-spectra files `*_fs.td.col` out (see diff_series)."""
    out = {}
    for n in names:
        fa, fb = Path(work) / n, Path(ref_dir) / n
        if not fa.exists():
            out[n] = dict(problem="missing in Python output", rel=0.0, ulps=0.0, ntok=0, nbeyond=0, worst="")
            continue
        ta, tb = fa.read_text(errors="replace"), fb.read_text(errors="replace")
        if n.endswith(".smc"):
            try:
                a, b = read_smc_data(ta), read_smc_data(tb)
            except Exception as e:  # noqa: BLE001
                out[n] = dict(problem=f"smc read: {e}", rel=0, ulps=0, ntok=0, nbeyond=0, worst="")
                continue
            if a.size != b.size:
                out[n] = dict(problem=f"smc size {a.size} against {b.size}", rel=0, ulps=0, ntok=0, nbeyond=0, worst="")
                continue
            peak = np.abs(b).max() or 1.0
            out[n] = dict(rel=float(np.abs(a - b).max() / peak), ulps=0.0, ntok=0, nbeyond=0, problem=None, worst="smc peak fraction")
            # header lines: compared as text, apart from the data
            ha = "\n".join(ta.splitlines()[:27])
            hb = "\n".join(tb.splitlines()[:27])
            out[n]["header"] = diff_text(ha, hb)
        elif is_series(n):
            out[n] = diff_series(ta, tb, skip_first_row=skip_dc and "_fs.td." in n)
        else:
            out[n] = diff_text(ta, tb)
    return out


def case_info(prog, case):
    return json.loads((SM / prog / case / "case.json").read_text())


def extras(work, inputs, ref_names):
    return sorted(f.name for f in Path(work).iterdir() if f.is_file() and f.name not in inputs and f.name not in ref_names
                  and f.name not in NOT_OUTPUT)
