"""Run the gfortran builds of the original EXSIM_DMB on the extreme cases of make_exsim_extreme_cases.py.

Usage: python run_exsim_extreme.py [label ...]   (default: every label of extreme.cases)

Needs reference/harness/exsim/build/exsim_dmb_orig.exe (build_exsim_dmb.sh). Builds exsim_dmb_chk.exe from the same source:
the same compile, plus run-time checks (-fcheck=bounds,do,pointer) and every uninitialised local variable set to
a signalling NaN or a marker integer (-finit-*). The chk build is the test for undefined behaviour: if it stops with a
run-time error that the plain build does not give, or writes other files, the plain build depends on an out-of-bounds
access or an uninitialised variable, and the test skips that case.

For each label the results go to reference/data/exsim/extreme_fortran/<label>/:
  screen.txt   standard output and error of the plain build
  status.txt   "exit <code>" or "timeout" for the plain build
  run files    every file that the run wrote (not the input files)
  chk.txt      "same" if the chk build wrote the same files and the same screen text,
               otherwise one line saying what differs (a run-time error message, or the names of the files that differ)
"""
import os
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
HARNESS = HERE.parent
DATA = HARNESS.parent.parent / "data" / "exsim"
VARIANTS = DATA / "extreme_variants"
RESULT = DATA / "extreme_fortran"
BUILD = HARNESS / "build"
REPO = HARNESS.parents[2]
MIRROR_EX = HARNESS.parent / "build" / "exsim_src"
MIRROR_SM = HARNESS.parent / "build" / "smsim_src"
GFORTRAN_BIN = os.path.dirname(os.environ.get("GFORTRAN") or shutil.which("gfortran") or "")
EX = str(Path(os.environ.get("EXSIM_FORTRAN_DIR") or Path(__file__).resolve().parents[5] / "05_boore_software" / "exsim_dmb"))
SM = str(Path(os.environ.get("SMSIM_FORTRAN_DIR") or Path(__file__).resolve().parents[5] / "05_boore_software" / "smsim") / "source_code")
TIMEOUT = 150

env = dict(os.environ)
env["PATH"] = GFORTRAN_BIN + os.pathsep + env["PATH"]


def build_chk():
    """Compile the chk build. yintrf declares dimension xin(1), yin(1) and indexes beyond 1, which is legal old Fortran
    style that -fcheck=bounds would flag in every run. The chk copy of the included file declares them (*)."""
    exe = BUILD / "exsim_dmb_chk.exe"
    src = BUILD / "exsim_dmb_reordered.for"
    chk_dir = BUILD / "chk"
    chk_dir.mkdir(exist_ok=True)
    inc = Path(EX) / "exsim_dmb_included_subprograms.for"
    text = inc.read_text(encoding="latin-1")
    assert text.count("dimension xin(1), yin(1)") == 1
    (chk_dir / inc.name).write_text(text.replace("dimension xin(1), yin(1)", "dimension xin(*), yin(*)"),
                                    encoding="latin-1")
    if exe.exists() and exe.stat().st_mtime > src.stat().st_mtime:
        return
    # gfortran stores the file names it is given and prints them in run-time error messages. It runs from the
    # repository folder with paths relative to it, and reads the original sources from the copies that env.sh makes.
    rel = lambda p: Path(p).relative_to(REPO).as_posix()
    for d in (MIRROR_EX, MIRROR_SM):
        if not d.is_dir():
            sys.exit(f"{d} is missing: run bash build_exsim_dmb.sh first (env.sh copies the original sources there)")
    cmd = [GFORTRAN_BIN + "/gfortran.exe", "-O0", "-g", "-ffixed-line-length-none", "-std=legacy", "-w",
           "-fcheck=bounds,do,pointer", "-finit-real=snan", "-finit-integer=-123456", "-finit-logical=true",
           "-finit-character=63", "-I" + rel(chk_dir), "-I" + rel(MIRROR_EX), "-I" + rel(MIRROR_SM), "-o", rel(exe), rel(src)]
    subprocess.run(cmd, check=True, env=env, cwd=REPO)


def run(exe, label, work):
    """Run exe on label.params inside work. Returns (screen text, status string)."""
    work.mkdir(parents=True)
    for f in VARIANTS.glob("*"):
        if f.is_file() and (f.suffix != ".params" or f.name == label + ".params"):
            shutil.copy(f, work / f.name)
    try:
        r = subprocess.run([str(exe)], input=f"{label}.params\n", capture_output=True, text=True, cwd=work, env=env,
                           timeout=TIMEOUT)
        return (r.stdout + r.stderr).replace("\r\n", "\n"), f"exit {r.returncode}"
    except subprocess.TimeoutExpired as e:
        out = (e.stdout or b"")
        out = out.decode(errors="replace") if isinstance(out, bytes) else out
        return out.replace("\r\n", "\n"), "timeout"


def outputs(work):
    inputs = {f.name for f in VARIANTS.glob("*")}
    return sorted(f for f in work.iterdir() if f.is_file() and f.name not in inputs)


def norm_file(path):
    text = path.read_bytes().decode("latin-1")
    if path.name.endswith("_parameters.out"):
        text = "\n".join(ln for ln in text.split("\n") if not ln.lstrip().startswith("For site"))
    return text


def first_error(screen):
    for ln in screen.split("\n"):
        if ln.startswith(("Fortran runtime error", "At line")):
            return ln
    return None


def one(label):
    out = RESULT / label
    scratch = RESULT / ("_scratch_" + label)
    shutil.rmtree(out, ignore_errors=True)
    shutil.rmtree(scratch, ignore_errors=True)
    out.mkdir()
    screen, status = run(BUILD / "exsim_dmb_orig.exe", label, scratch / "plain")
    (out / "screen.txt").write_text(screen, newline="\n")
    (out / "status.txt").write_text(status + "\n")
    plain_files = outputs(scratch / "plain")
    for f in plain_files:
        shutil.copy(f, out / f.name)
    screen2, status2 = run(BUILD / "exsim_dmb_chk.exe", label, scratch / "chk")
    chk_files = outputs(scratch / "chk")
    note = "same"
    err = first_error(screen2)
    if err and not first_error(screen):
        note = "chk build run-time error: " + err
    elif status2 != status:
        note = f"chk build status {status2}, plain build {status}"
    elif [f.name for f in chk_files] != [f.name for f in plain_files]:
        note = "chk build wrote other files"
    else:
        bad = [a.name for a, b in zip(plain_files, chk_files) if norm_file(a) != norm_file(b)]
        if bad:
            note = "chk build wrote different files: " + " ".join(bad[:5])
        elif [ln for ln in screen.split("\n") if not ln.startswith("Note:")] != \
                [ln for ln in screen2.split("\n") if not ln.startswith("Note:")] and err is None:
            note = "chk build wrote different screen text"
    (out / "chk.txt").write_text(note + "\n")
    shutil.rmtree(scratch, ignore_errors=True)
    return f"{label}: {status}; {len(plain_files)} files; chk: {note}"


def main(labels):
    from concurrent.futures import ThreadPoolExecutor, as_completed
    build_chk()
    RESULT.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(6) as ex:
        for line in map(lambda f: f.result(), as_completed([ex.submit(one, l) for l in labels])):
            print(line, flush=True)


if __name__ == "__main__":
    labels = sys.argv[1:] or [ln.strip() for ln in (HERE / "extreme.cases").read_text().split("\n") if ln.strip()]
    main(labels)
