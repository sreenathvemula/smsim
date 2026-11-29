"""Run the original SMSIM drivers (built by build_audit.sh) on every case of reference/data/audit/smsim.

    python run_audit_fortran.py [program ...]

Each case is run in <case>/fortran/ with copies of its inputs; the output files stay there and the input copies are removed.
gfortran's folder is taken from the environment variable GFORTRAN (or PATH) and put on PATH for the runtime DLLs.
"""

import os
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import audit_gen  # noqa: E402

BUILD = HERE / "build"
PARS = audit_gen.DATA / "pars"


def run_case(prog, name):
    d = audit_gen.SM / prog / name
    out = d / "fortran"
    shutil.rmtree(out, ignore_errors=True)
    out.mkdir()
    inputs = []
    for f in list(d.iterdir()) + list(PARS.iterdir()):
        if f.is_file() and f.name != "case.json":
            shutil.copy(f, out / f.name)
            inputs.append(f.name)
    env = dict(os.environ)
    g = os.environ.get("GFORTRAN") or shutil.which("gfortran")
    if g:
        env["PATH"] = str(Path(g).parent) + os.pathsep + env["PATH"]
    with open(out / "stdin.txt") as fin, open(out / "screen.txt", "w") as fo:
        try:
            r = subprocess.run([str(BUILD / f"{prog}.exe")], stdin=fin, stdout=fo, stderr=subprocess.STDOUT, cwd=out, env=env,
                               timeout=900)
            rc = r.returncode
        except subprocess.TimeoutExpired:
            rc = -999
    for n in inputs:
        (out / n).unlink(missing_ok=True)
    (out / "returncode.txt").write_text(f"{rc}\n")
    return prog, name, rc


def main(progs):
    cases = audit_gen.gen_all()
    jobs = [(p, n) for p in cases if not progs or p in progs for n in cases[p]]
    with ThreadPoolExecutor(8) as ex:
        for prog, name, rc in ex.map(lambda a: run_case(*a), jobs):
            print(prog, name, rc, flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
