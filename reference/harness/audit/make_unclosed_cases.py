"""Cases for the time-series file that gm_td_drvr and fas_td_drvr never close (python/smsim/unitfiles.py).

    python make_unclosed_cases.py

Each case runs the gfortran program (build/<program>.exe, made by build_audit.sh) in a fresh folder on the params file of the
audit case fas_td_drvr/c02 with two or more magnitude and distance pairs, and stores the control input and the size and md5
of the time-series file in reference/data/audit/smsim_unclosed/cases.json. The pairs make series of 4096 samples (S) or 8192
samples (B). A case is described by the sizes ("SSB"), whether response spectra are computed (psv), whether the periods are
given one by one (indiv), whether the pga, pgv and pgd file is written (pavd, asked only for log-spaced periods) and which
runs save the series (save).
"""

import hashlib
import json
import os
import shutil
import subprocess
import tempfile
from pathlib import Path

import audit_gen

HERE = Path(__file__).resolve().parent
BUILD = HERE / "build"
SM = audit_gen.SM
PARS = audit_gen.DATA / "pars"
OUT = audit_gen.DATA / "smsim_unclosed"

SMALL = [(4.8, 7.9), (5.7, 36.5), (5.0, 20.0), (5.2, 15.0)]  # 4096 samples with the params file of fas_td_drvr c02
BIG = [(7.9, 273.5), (7.5, 200.0), (7.0, 150.0), (7.3, 180.0)]  # 8192 samples

# (program, sizes, psv, indiv, pavd, save)
SPECS = [
    ("fas_td_drvr", "SS", False, False, False, [True, True]),
    ("fas_td_drvr", "SSS", True, True, False, [True, True, True]),
    ("fas_td_drvr", "SBS", True, False, True, [True, True, True]),
    ("fas_td_drvr", "BBBB", True, True, True, [True, True, False, True]),
    ("fas_td_drvr", "SSBSS", True, False, True, [True, True, True, True, True]),
    ("gm_td_drvr", "SBS", True, True, False, [True, True, True]),
    ("gm_td_drvr", "BSBBS", True, True, True, [True, True, True, False, True]),
    ("gm_td_drvr", "SBBBB", True, True, True, [True, True, True, True, True]),
    ("gm_td_drvr", "SSBBS", True, False, False, [False, False, True, False, False]),
]


# Cases for which smsim.unitfiles puts another series where two buffers overlap (the order of the final writes is fitted, not
# derived; see the module docstring). The test marks them as expected failures.
KNOWN_MISMATCH = {"u04_fas_td_drvr_SSBSS"}


def stdin_lines(program, sizes, psv, indiv, pavd, save):
    cnt = {"S": 0, "B": 0}
    pairs = []
    for c in sizes:
        pairs.append((SMALL if c == "S" else BIG)[cnt[c]])
        cnt[c] += 1
    lines = ["audit case", "case.params", ""]
    if not psv:
        lines += ["n"]
    elif indiv:
        lines += ["y", "y", "0.13 1", "0.17"]
    else:
        lines += ["y", "n", "n", "0.1 0.031 8.69 8"]
    for i, (m, r) in enumerate(pairs):
        lines += [str(m), str(r)]
        if psv:
            lines += [""]
        if psv and not indiv:
            lines += ["y", ""] if pavd else ["n"]
        if program == "fas_td_drvr":  # fs_td asks for the name of the Fourier-spectra file, after the series
            lines += ["y", "1", "", ""] if save[i] else ["n", ""]
        else:  # gm_td_drvr: one name for every run, so that the files are the same file
            lines += ["y", "1", "gm_avd.col"] if save[i] else ["n"]
        lines += ["y" if i < len(pairs) - 1 else "n"]
    return lines


def run_case(program, lines):
    d = Path(tempfile.mkdtemp(prefix="unclosed_"))
    shutil.copy(SM / "fas_td_drvr" / "c02" / "case.params", d / "case.params")
    for f in PARS.iterdir():
        shutil.copy(f, d / f.name)
    env = dict(os.environ)
    g = os.environ.get("GFORTRAN") or shutil.which("gfortran")
    if g:
        env["PATH"] = str(Path(g).parent) + os.pathsep + env["PATH"]
    subprocess.run([str(BUILD / f"{program}.exe")], input="\n".join(lines) + "\n", text=True, capture_output=True, cwd=d, env=env)
    cands = [f for f in d.iterdir() if f.name.endswith("time_series.col") or "avd" in f.name]
    return cands[0].name, cands[0].read_bytes()


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    cases = []
    for k, (program, sizes, psv, indiv, pavd, save) in enumerate(SPECS):
        lines = stdin_lines(program, sizes, psv, indiv, pavd, save)
        name, data = run_case(program, lines)
        cases.append(dict(name=f"u{k:02d}_{program}_{sizes}", program=program, sizes=sizes, psv=psv, indiv=indiv, pavd=pavd,
                          save=save, stdin=lines, file=name, size=len(data), md5=hashlib.md5(data).hexdigest(),
                          known_mismatch=f"u{k:02d}_{program}_{sizes}" in KNOWN_MISMATCH))
        print(cases[-1]["name"], len(data), flush=True)
    (OUT / "cases.json").write_text(json.dumps(cases, indent=1))


if __name__ == "__main__":
    main()
