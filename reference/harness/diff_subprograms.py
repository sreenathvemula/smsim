"""Compare the subprograms of SMSIM source files after removing comments, blanks, case and spaces.

Usage: python diff_subprograms.py FILE.for [FILE.for ...]
For every subprogram in each named file (in source_code), print whether another source file holds a
subprogram of the same name and whether its code is IDENT (identical) or DIFF.
"""
import os
import re, sys
from pathlib import Path
SRC = Path(os.environ.get("SMSIM_FORTRAN_DIR") or Path(__file__).resolve().parents[3] / "05_boore_software" / "smsim") / "source_code"

def strip(lines):
    out = []
    for ln in lines:
        if not ln.strip(): continue
        if ln[0] in "cC*!" : continue
        if ln.lstrip().startswith("!"): continue
        # remove trailing comment (naive: ! not inside quotes)
        s = ln.rstrip("\r\n")
        res = []; q = None
        for ch in s:
            if q:
                res.append(ch)
                if ch == q: q = None
            elif ch in "'\"":
                q = ch; res.append(ch)
            elif ch == "!":
                break
            else:
                res.append(ch)
        s = "".join(res)
        if len(s) > 5 and s[5] not in " 0" and s[:5].strip() == "":
            out.append(("CONT", s[6:]))
        else:
            out.append(("L", s))
    # join continuations, normalise
    stmts = []
    for kind, s in out:
        if kind == "CONT" and stmts:
            stmts[-1] += s
        else:
            stmts.append(s)
    norm = []
    for s in stmts:
        t = s
        # lowercase outside quotes
        res=[];q=None
        for ch in t:
            if q:
                res.append(ch)
                if ch==q:q=None
            elif ch in "'\"":
                q=ch;res.append(ch)
            else:
                res.append(ch.lower())
        t="".join(res)
        t = re.sub(r"\s+", "", t) if not re.search(r"['\"]", t) else re.sub(r"\s+", " ", t).strip()
        norm.append(t)
    return norm

HEAD = re.compile(r"^\s*(?:[a-z0-9*()]+\s+)*?(subroutine|function)\s+([a-z0-9_]+)", re.I)
def subprograms(fname):
    lines = (SRC/fname).read_text(errors="replace").splitlines()
    subs = {}
    cur = None; buf = []
    for ln in lines:
        if ln and ln[0] in "cC*!": 
            if cur: buf.append(ln)
            continue
        m = HEAD.match(ln.split("!")[0]) if ln.strip() and not ln.lstrip().startswith("!") else None
        if m and not re.match(r"^\s*end\b", ln, re.I) and not re.match(r"^\s*(real|integer|double|logical|character|complex)\b[^(]*\bfunction\b", ln, re.I) is None or (m and not re.match(r"^\s*end\b", ln, re.I)):
            cur = m.group(2).lower(); buf = [ln]; subs[cur] = buf
            continue
        if cur: buf.append(ln)
    return {k: strip(v) for k, v in subs.items()}

if __name__ == "__main__":
    a, b = sys.argv[1], sys.argv[2]
    A, B = subprograms(a), subprograms(b)
    for k in sorted(A):
        if k in B:
            print(f"{k:35s} {'SAME' if A[k]==B[k] else 'DIFF'}")
        else:
            print(f"{k:35s} only in {a}")
    for k in sorted(B):
        if k not in A: print(f"{k:35s} only in {b}")
