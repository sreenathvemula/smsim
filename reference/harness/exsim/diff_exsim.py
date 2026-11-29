"""Compare each EXSIM subprogram with the same-named subprograms of the SMSIM source files.

Usage: python diff_exsim.py [NAME ...]   (no names: the 30 shared names)
Prints one line per (name, SMSIM file) pair with SAME or DIFF, and with -v the unified diff of the
normalised statements.
"""
import os
import re, sys, difflib, importlib.util
from pathlib import Path
H = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("dsp", H / "diff_subprograms.py")
dsp = importlib.util.module_from_spec(spec); spec.loader.exec_module(dsp)
SM = dsp.SRC
EX = Path(os.environ.get("EXSIM_FORTRAN_DIR") or Path(__file__).resolve().parents[4] / "05_boore_software" / "exsim_dmb")
NAMES = """accsqint avg_std buttrlcf dcdt deg2km_f dist_3df find_h finddistanceandazimuth findsubfaultdistance fork gasdev get_lun get_npw2 getinputparameters gsprd_f km2deg_f locate locate_d ran1 rmvtrend rs_calc site_coords_in_degrees skip skipcmnt time_diff trim_c upstr window writepar yintrf zbrent""".split()

REL = [(".eq.", "=="), (".ne.", "/="), (".lt.", "<"), (".le.", "<="), (".gt.", ">"), (".ge.", ">=")]

def norm(stmts):
    """Treat .eq. and == alike, end X and end, and a REAL declaration of the function name as the same."""
    out = []
    for t in stmts:
        for a, b in REL: t = t.replace(a, b)
        if re.match(r"^end(subroutine|function)\w*$", t): t = "end"
        out.append(t)
    return out

def load(path):
    dsp.SRC = Path("/")
    return {k: norm(v) for k, v in dsp.subprograms(str(path)).items()}

if __name__ == "__main__":
    verbose = "-v" in sys.argv
    names = [a for a in sys.argv[1:] if a != "-v"] or NAMES
    ex = {}
    for f in ["exsim_dmb.for", "exsim_dmb_included_subprograms.for"]:
        for k, v in load(EX / f).items(): ex[k] = (f, v)
    sm = {}
    for f in sorted(SM.glob("*")):
        if f.suffix.lower() == ".for":
            for k, v in load(f).items(): sm.setdefault(k, []).append((f.name, v))
    for n in names:
        if n not in ex: print(n, "NOT IN EXSIM"); continue
        for fn, v in sm.get(n, []):
            same = v == ex[n][1]
            print(f"{n:28s} {ex[n][0]:40s} vs {fn:40s} {'SAME' if same else 'DIFF'}")
            if verbose and not same:
                for l in difflib.unified_diff(v, ex[n][1], "smsim", "exsim", lineterm="", n=0): print("    ", l)
        if n not in sm: print(f"{n:28s} no SMSIM source subprogram")
