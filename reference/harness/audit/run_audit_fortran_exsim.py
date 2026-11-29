"""Run the original EXSIM_DMB (built by build_audit_exsim.sh) on every case of reference/data/audit/exsim.

    python run_audit_fortran_exsim.py

Each case is run in <case>/fortran/ with copies of its input files; the output files stay, the input copies are removed.
"""

import os
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import audit_gen_exsim as G  # noqa: E402

EXE = HERE / "build" / "exsim_dmb_audit.exe"


def run_case(label):
    d = G.DATA / label
    out = d / "fortran"
    shutil.rmtree(out, ignore_errors=True)
    out.mkdir()
    inputs = []
    for f in d.iterdir():
        if f.is_file() and f.name != "case.json":
            shutil.copy(f, out / f.name)
            inputs.append(f.name)
    env = dict(os.environ)
    gf = os.environ.get("GFORTRAN") or shutil.which("gfortran")
    if gf:
        env["PATH"] = str(Path(gf).parent) + os.pathsep + env["PATH"]
    with open(out / "screen.txt", "w") as fo:
        try:
            r = subprocess.run([str(EXE)], input=f"{label}.params\n", text=True, stdout=fo, stderr=subprocess.STDOUT, cwd=out,
                               env=env, timeout=1800)
            rc = r.returncode
        except subprocess.TimeoutExpired:
            rc = -999
    for n in inputs:
        (out / n).unlink(missing_ok=True)
    (out / "returncode.txt").write_text(f"{rc}\n")
    return label, rc


if __name__ == "__main__":
    labels = G.gen_all()
    with ThreadPoolExecutor(6) as ex:
        for label, rc in ex.map(run_case, labels):
            print(label, rc, flush=True)
