"""Shared helpers of the test_fast_*.py files: Fortran reference data and the case lists. Imports only smsim.fast."""

from functools import lru_cache

import numpy as np

from _ref import REF, read_name_values
from smsim.fast import get_fup, read_params, setup_run

NAMES = ("gmsim amom0 amom1 amom2 amom4 ane anz eps_rv xi deltay deltay_prime anz_prime freq20 durex "
         "dursource_calc durpath_calc trms rms_from_get_motion zup_used pk_rms_cl_1 pk_rms_cl_2 "
         "pk_rms_cl_eq68 pk_cl_eq68 pk_rms_dk_2 pk_dk_2 pk_rms_dk80_eq2 pk_dk80_eq2 na_dk80_eq2 arias_rv "
         "avib avib_bj84 avib_lp99 fosc rmod f_ff fa fb am0").split()
MAGS = [4.0, 5.0, 6.0, 7.5]
DISTS = [5.0, 20.0, 100.0]
PERS = [0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0, 10.0]
DAMPS = [0.05, 0.02]
YNULL = -9.99
EDGE = [(8.5, 20.0), (5.0, 3000.0)]


def label_list():
    text = (REF.parent / "harness" / "test_rv.cases").read_text()
    return [ln.split()[0] for ln in text.split("\n") if ln.strip()]


@lru_cache(maxsize=None)
def load(label):
    p = read_params(REF / "variants" / f"rv_{label}.params", tdflag=False)
    d = {k: np.array(v, dtype=float) for k, v in read_name_values(REF / f"rv_{label}.txt").items()}
    return p, d, get_fup(p.fm, p.akappa, p.amp_cutoff)


def runs(label):
    out = []
    full = label == "ena_osc4"
    base_mr = [(1, 1), (2, 1)]
    mr = [(im, ir) for im in range(4) for ir in range(3)] if full else base_mr
    for im, ir in mr:
        for idv in range(3):
            out.append((f"gm_{im + 1}_{ir + 1}_{idv}", MAGS[im], DISTS[ir], "gm", idv, None))
    for im, ir in mr:
        if full:
            sel = [(0, ip) for ip in range(9)] if (im, ir) in base_mr else [(0, 0), (0, 3), (0, 6), (1, 4)]
        elif label.startswith("ena_osc"):
            sel = [(0, ip) for ip in range(9)] + [(1, 2), (1, 5)]
        else:
            sel = [(0, 1), (0, 3), (0, 5), (0, 7)]
        for idm, ip in sel:
            out.append((f"osc_{im + 1}_{ir + 1}_{idm + 1}_{ip + 1}", MAGS[im], DISTS[ir], "osc", idm, ip))
    if label.startswith("ena_osc"):
        for ie, (mag, dist) in enumerate(EDGE, 1):
            out += [(f"edge_{ie}_{idv}", mag, dist, "gm", idv, None) for idv in range(3)]
            out.append((f"edge_{ie}_osc", mag, dist, "osc", 0, 4))
    return out


CASES = [(lab, r) for lab in label_list() for r in runs(lab)]
IDS = [f"{a}:{b[0]}" for a, b in CASES]


def make_run(p, spec):
    _, mag, dist, kind, idm, ip = spec
    if kind == "gm":
        return setup_run(p, mag, dist, rrup=0.0, iaorins=1, idva=idm), 0.0
    return setup_run(p, mag, dist, rrup=0.0, iaorins=2, idva=0, damp=DAMPS[idm]), PERS[ip]
