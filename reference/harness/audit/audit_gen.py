"""Generator of the random SMSIM audit cases (seeded, reproducible).

    python audit_gen.py            writes reference/data/audit/smsim/<program>/<case>/{case.params, input files, case.json}

Every case is a params file plus the control input of one driver program. The params files and control files use bare
file names (the two BT pars files are copied into the run folder at run time from reference/data/audit/pars), so nothing
refers to an absolute path. `gen_all()` is also called by the tests, so the case lists are those of this file.
"""

import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE.parents[1] / "data" / "audit"
SM = DATA / "smsim"
PARS1 = "bt15_wna_acr_trms4osc.dk_rms2pk.pars"
PARS2 = "bt15_ena_scr_trms4osc.dk_rms2pk.pars"
SEED = 20261129
RV_PROGRAMS = ("gm_rv_drvr", "tbl_rv_drvr", "tmrsk_loop_rv_drvr", "tsk_loop_rv")
N_LOOSE = 6  # extra cases of the RV programs with eps_int = 1e-4 or 1e-3 (Fortran's odeint is then far from the integral)
N_CASES = {"a_ts_drvr": 30, "gm_rv_drvr": 32, "gm_td_drvr": 30, "tbl_rv_drvr": 30, "tmrsk_loop_rv_drvr": 30,
           "tmrsk_loop_td_drvr": 30, "tsk_loop_rv": 30, "fas_drvr": 30, "fas_td_drvr": 45, "fmrsk_loop_fas_drvr": 30}


def g(x, nd=4):
    return f"{x:.{nd}g}"


def rnd_params(rng, td, case_idx, force=None):
    """Return (text, info). td False: RV-style params (the window line is still written, the RV drivers ignore it)."""
    force = force or {}
    info = {}
    rho = round(rng.uniform(2.4, 3.2), 2)
    beta = round(rng.uniform(3.0, 4.0), 2)
    info.update(rho=rho, beta=beta)
    # source
    numsource = force.get("numsource", int(rng.choice([1, 1, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 11, 12, 12, 13])))
    if numsource == 1:
        pf, pd = [(2.0, 1.0), (4.0, 0.5), (2.0, 1.0)][rng.integers(3)]
        src = f"1 {pf} {pd} 0.0 0.0"
    elif numsource == 11:
        pf, pd = [(4.0, 0.25), (2.0, 0.5), (1.0, 1.0)][rng.integers(3)]
        src = f"11 {pf} {pd} {pf} {pd}"
    elif numsource == 12:
        src = "12 2.0 1.0 2.0 1.0"
    else:
        src = f"{numsource} 2.0 1.0 0.0 0.0"
    info["numsource"] = numsource
    # stress
    if numsource == 2:
        stress = f"1 {g(rng.uniform(60, 200))} {g(rng.uniform(-0.2, 0.2))} 7.0 4.0 0.0"
        istress = 1
    elif numsource == 12:
        # source 12 stops when the stress is below a minimum that depends on fa and eps (see the params file notes)
        stress = f"1 {g(rng.uniform(300, 400))} 0.0 6.5 4.0 0.0"
        istress = 1
    else:
        istress = force.get("istress", int(rng.choice([1, 1, 1, 2, 3, 4])))
        if istress == 1:
            stress = (f"1 {g(rng.uniform(40, 350))} {g(rng.choice([0.0, 0.0, rng.uniform(-0.3, 0.3)]))} "
                      f"{g(rng.uniform(5, 7))} 4.0 0.0")
        elif istress == 2:
            stress = "2 26900.0 -5.057 0.652 0.0 0.0"
        elif istress == 3:
            stress = f"3 {g(rng.uniform(2.6, 3.4))} {g(rng.uniform(0.2, 0.5))} 0.0 0.0 0.0"
        else:
            stress = "4 0.0 0.0 0.0 0.0 0.0"
    info["istress"] = istress
    if numsource == 11:
        scal = f"{g(rng.uniform(0.7, 1.3))} {g(rng.uniform(-0.45, -0.3))} 0.0  0.0 0.0 0.0"
    elif numsource == 12:
        scal = f"{g(rng.uniform(2.3, 2.5))} {g(rng.uniform(-0.6, -0.45))} 0.0 {g(rng.uniform(2.4, 2.6))} {g(rng.uniform(-0.7, -0.6))} 0.0"
    else:
        scal = "0.0 0.0 0.0  0.0 0.0 0.0"
    # finite-fault factor
    kf = force.get("fff", int(rng.integers(0, 7)))
    info["fff"] = kf
    fff = {0: "0 0 0.0 0.0 0.0 0.0 0.0",
           1: f"1 1 {g(rng.uniform(-2.0, -0.1))} {g(rng.uniform(0.1, 0.5))} 0.0 0.0 0.0",
           2: f"2 1 {g(rng.uniform(-1.5, -0.5))} {g(rng.uniform(0.15, 0.3))} 0.0 0.0 0.0",
           3: "1 2 -1.72 0.43 -0.405 0.235 0.0",
           4: f"1 3 -1.8276 0.43 -0.5126 0.235 {g(rng.uniform(1.0, 3.0))}",
           5: f"1 999 -1.72 0.43 -0.405 0.235 {g(rng.uniform(0.5, 3.0))}",
           6: "2 1000 -0.8712 0.4451 1.1513 5.0948 7.2725"}[kf]
    # geometrical spreading
    gopt = force.get("gsprd", int(rng.integers(0, 8)))
    info["gsprd"] = gopt
    gp = "10.0 0.0 0.0 0.0 0.0 0.0"
    if gopt == 2:
        gp = f"{g(rng.uniform(30, 80))} {g(rng.uniform(-1.3, -0.9))} {g(rng.uniform(-1.6, -1.0))} {g(rng.uniform(-0.7, -0.4))} 1.0 {g(rng.uniform(2.5, 4.5))}"
    elif gopt in (4, 5):
        gp = f"{g(rng.uniform(5, 12))} 0.0 0.0 0.0 0.0 0.0"
    if gopt == 6:
        gs = f"1.0\n0\n{g(rng.uniform(-1.3, -0.9))} {g(rng.uniform(30, 70))} {g(rng.uniform(-0.7, -0.4))} {g(rng.uniform(0.5, 1.5))}"
    elif gopt == 7:
        gs = f"1.0\n0\n{g(rng.uniform(-1.3, -0.9))} {g(rng.uniform(30, 70))} {g(rng.uniform(-0.7, -0.4))} 0.0"
    else:
        nseg = int(rng.integers(1, 4))
        rl = [1.0] + sorted(round(float(x), 1) for x in rng.uniform(20, 120, nseg - 1))
        if nseg == 3 and rl[2] - rl[1] < 5:
            rl[2] = rl[1] + 30.0
        sl = [-1.0 + rng.uniform(-0.3, 0.3)] + list(-0.5 - rng.uniform(0, 0.3, nseg - 1))
        lines = [f"{rl[i]} {g(sl[i])} {g(rng.choice([0.0, 0.0, 0.1]))} 6.5" for i in range(nseg)]
        gs = f"{rng.choice([1.0, 1.0, 2.0])}\n{nseg}\n" + "\n".join(lines)
        if gopt == 4:
            gs = f"1.0\n{nseg}\n" + "\n".join(lines)
        if gopt in (1, 2, 3, 4, 5):
            pass
    # Q
    qk = force.get("q", int(rng.integers(0, 4)))
    info["q"] = qk
    cq = g(rng.uniform(3.2, 3.8))
    if qk == 0:
        qline = f"1.0 {int(rng.uniform(150, 900))} {g(rng.uniform(0.2, 0.8))} 1.0 1.0 1.0 {int(rng.uniform(150, 900))} {g(rng.uniform(0.2, 0.8))} {cq}"
    elif qk == 1:
        f1 = rng.uniform(1.5, 3.0)
        f2 = f1 + rng.uniform(1.0, 6.0)
        qline = f"1.0 {int(rng.uniform(150, 600))} {g(rng.uniform(0.3, 0.6))} {g(f1)} {g(f2)} 1.0 {int(rng.uniform(300, 900))} {g(rng.uniform(0.1, 0.4))} {cq}"
    elif qk == 2:
        qline = f"-2.0 {g(rng.uniform(150, 350))} {g(rng.uniform(0.4, 0.8))} {g(rng.uniform(0.05, 0.3))} {g(rng.uniform(4, 6))} 0.0 0.0 0.0 {cq}"
    else:
        qline = f"0.5 {int(rng.uniform(150, 600))} 0.0 1.0 1.0 1.0 {int(rng.uniform(150, 600))} 0.0 {cq}"
    # durations
    wfa, wfb = [(0.5, 0.5), (1.0, 0.0), (0.5, 0.0), (0.7, 0.3)][rng.integers(4)]
    nk = int(rng.integers(2, 8))
    rd = [0.0] + sorted(round(float(x), 1) for x in rng.uniform(5, 450, nk - 1))
    for i in range(1, nk):
        if rd[i] <= rd[i - 1]:
            rd[i] = rd[i - 1] + 5.0
    du = [0.0]
    for i in range(1, nk):
        du.append(round(du[-1] + float(rng.uniform(-3, 12)), 1))
        du[-1] = max(du[-1], 0.0)
    pd_lines = "\n".join(f"{rd[i]} {du[i]}" for i in range(nk))
    pdur = f"{nk}\n{pd_lines}\n{g(rng.uniform(0.0, 0.15))}"
    # crustal amplification
    na = int(rng.integers(2, 12))
    fa = np.logspace(-3, math.log10(rng.uniform(5, 25)), na)
    am = 1.0 + np.cumsum(rng.uniform(0.0, 0.25, na))
    if rng.random() < 0.3:
        am = np.ones(na)
    amp = f"{na}\n" + "\n".join(f"{fa[i]:.4E} {am[i]:.4f}" for i in range(na))
    # site diminution
    if rng.random() < 0.2:
        site = f"{g(rng.uniform(8, 40))} 0.0 0.0 6.0"
    else:
        site = f"0.0 {g(rng.uniform(0.01, 0.06))} {g(rng.choice([0.0, 0.0, rng.uniform(-0.008, 0.008)]))} {g(rng.uniform(5, 7))}"
    lowcut = rng.choice(["0.0 8", "0.0 8", f"{g(rng.uniform(0.02, 0.6))} {int(rng.choice([4, 8, 12]))}"])
    ht = int(rng.choice([0, 0, 1, 2]))
    f1 = rng.uniform(10, 25)
    hcut = f"{ht} {g(f1)} {g(f1 + rng.uniform(5, 25))} {g(rng.uniform(1.0, 3.0))}"
    osc = int(rng.integers(0, 6))
    epsint = force.get("eps_int", "1.0E-5")
    ampc = rng.choice(["0.001", "0.0001", "0.01"])
    rvp = f"10.0 {epsint} {ampc} {osc}"
    info.update(osc_crrctn=osc, itype_hcfilt=ht, eps_int=str(epsint))
    # window + timing
    wtype = int(rng.integers(0, 2))
    wnd = f"{wtype} {g(rng.uniform(0.02, 0.1))} {g(rng.uniform(0.1, 0.3))} {g(rng.uniform(0.03, 0.1))} {g(rng.uniform(1.5, 3.0))} {g(rng.uniform(1.0, 1.5))}"
    dt = float(rng.choice([0.005, 0.01, 0.01, 0.02]))
    nsims = int(rng.integers(2, 6))
    seed = int(rng.integers(1, 99999))
    iran = int(rng.integers(0, 2)) if td else 0
    tim = f"{g(rng.uniform(1.0, 2.0))} {dt} {g(rng.choice([0.0, 5.0, 50.0]))} {seed}.0 {nsims} {iran}"
    info.update(window=wtype, dt=dt, nsims=nsims, seed=seed, iran_type=iran, gsprd_q=qk)
    text = "\n".join([
        "!REVISION OF PROGRAM INVOLVING A CHANGE IN THE PARAMETER FILE ON THIS DATE:", "   02/25/21", "!TITLE:",
        f"  audit case {case_idx}", "!RHO, BETA, PRTITN, RADPAT, FS:", f"   {rho} {beta} 0.71 0.55 2.0",
        "!SPECTRAL SHAPE:", src, "!STRESS SPECIFICATION:", stress, "!SPECTRAL SCALING:", scal, "!FINITE_FAULT FACTOR:", fff,
        "!GEOMETRICAL SPREADING OPTION:", f" {gopt}", "!PARAMETERS FOR THE FREQUENCY DEPENDENT GSPRD:", gp, "!GSPRD:", gs,
        "!Q MODEL:", qline, "!SOURCE DURATION:", f"{wfa} {wfb}", "!PATH DURATION:", pdur, "!CRUSTAL AMPLIFICATION:", amp,
        "!SITE DIMINUTION PARAMETERS:", site, "!LOW-CUT FILTER PARAMETERS:", lowcut, "!HIGH-CUT FILTER PARAMETERS:", hcut,
        "!RV PARAMS:", rvp, "!Name of pars file 1:", PARS1, "!Name of pars file 2:", PARS2, "!WINDOW PARAMS:", wnd,
        "!TIMING STUFF:", tim, ""])
    return text, info


def rnd_mr(rng):
    m = round(float(rng.uniform(3.0, 8.0)), 1)
    r = round(float(10 ** rng.uniform(0.0, math.log10(300.0))), 1)
    return m, r


def rnd_periods(rng, n=None, special=False):
    n = n or int(rng.integers(1, 5))
    per = sorted(round(float(10 ** rng.uniform(math.log10(0.02), math.log10(10.0))), 3) for _ in range(n))
    return per


def rnd_damp(rng):
    return round(float(rng.choice([0.05, 0.05, 0.02, 0.01, 0.1, 0.2, rng.uniform(0.01, 0.15)])), 3)


def lines_gm(rng, params, td, extra_fs=False):
    """Stdin lines of gm_rv_drvr, gm_td_drvr and fas_td_drvr."""
    L = ["audit case", params, ""]
    psv = rng.random() < 0.85
    L.append("y" if psv else "n")
    indiv = False
    nper = 0
    if psv:
        indiv = rng.random() < 0.5
        L.append("y" if indiv else "n")
        d = rnd_damp(rng)
        if indiv:
            per = rnd_periods(rng)
            L.append(f"{d} {len(per)}")
            L += [str(p) for p in per]
        else:
            if rng.random() < 0.3:
                L.append("y")
                L.append(str(d))
            else:
                lo = round(float(rng.uniform(0.02, 0.2)), 3)
                hi = round(float(rng.uniform(1.0, 10.0)), 2)
                L += ["n", f"{d} {lo} {hi} {int(rng.integers(2, 12))}"]
    ncase = int(rng.integers(1, 3))
    for k in range(ncase):
        m, r = rnd_mr(rng)
        L += [str(m), str(r)]
        if psv:
            L.append("")  # default response-spectrum column file name
            if not indiv:
                w = rng.random() < 0.6
                L.append("y" if w else "n")
                if w:
                    L.append("")
        if td:
            sv = rng.random() < 0.4
            L.append("y" if sv else "n")
            if sv:
                L.append("1")
                L.append("")
            if extra_fs:
                L.append("")
        L.append("y" if k < ncase - 1 else "n")
    return L


def gen_all(force=False):
    """Write all cases. Returns {program: [case dir names]}."""
    SM.mkdir(parents=True, exist_ok=True)
    out = {}
    master = np.random.default_rng(SEED)
    for prog, n in N_CASES.items():
        nl = N_LOOSE if prog in RV_PROGRAMS else 0
        seeds = master.integers(0, 2 ** 31, n + nl)
        names = []
        for k in range(n + nl):
            rng = np.random.default_rng(int(seeds[k]))
            name = f"c{k:02d}" if k < n else f"l{k - n:02d}"
            fc = {} if k < n else {"eps_int": ["1.0E-4", "1.0E-3"][(k - n) % 2]}
            d = SM / prog / name
            d.mkdir(parents=True, exist_ok=True)
            td = prog in ("a_ts_drvr", "gm_td_drvr", "tmrsk_loop_td_drvr", "fas_td_drvr")
            text, info = rnd_params(rng, td, k, fc)
            (d / "case.params").write_text(text)
            files = {}
            if prog == "a_ts_drvr":
                files["stdin.txt"] = "a_ts_drvr.ctl\n"
                m, r = rnd_mr(rng)
                nsims = info["nsims"]
                files["a_ts_drvr.ctl"] = "\n".join(
                    ["!Control file for program a_ts_drvr", "!Comment:", " audit", "!Name of Summary File:", " a_ts_drvr.sum",
                     "!Name of File with Input Parameters:", " case.params", "!Stem name for smc files.", " smc_",
                     "! M, R:", f" {m} {r}", "!Total number of simulations, number of first simulation to save, number to save:",
                     f" {nsims} 1 {min(2, nsims)}", ""])
                info.update(m=m, r=r)
            elif prog in ("gm_rv_drvr", "gm_td_drvr", "fas_td_drvr"):
                L = lines_gm(rng, "case.params", prog != "gm_rv_drvr", extra_fs=prog == "fas_td_drvr")
                files["stdin.txt"] = "\n".join(L) + "\n"
            elif prog == "tbl_rv_drvr":
                nm = int(rng.integers(1, 4))
                m0 = round(float(rng.uniform(3.0, 6.5)), 1)
                dm = round(float(rng.uniform(0.5, 1.5)), 1)
                lo = round(float(rng.uniform(1.0, 20.0)), 1)
                hi = round(float(rng.uniform(50.0, 300.0)), 1)
                nd = int(rng.integers(2, 5))
                v1 = float(rng.choice([310, 500, 760])); v2 = float(rng.choice([760, 1500, 2000]))
                npr = int(rng.integers(1, 5))
                perl = [-1.0 if rng.random() < 0.2 else (0.0 if rng.random() < 0.2 else round(float(10 ** rng.uniform(-1.5, 1.0)), 3))
                        for _ in range(npr)]
                lines = [f" {p} {round(float(rng.uniform(0.5, 8.0)), 1)}" for p in perl]
                files["tbl_rv_drvr.ctl"] = "\n".join(
                    ["! Control file for program tbl_rv_drvr", "! Revision", "   08/24/10", "!", "!Name of Summary File:", " tbl.sum",
                     "!Comment:", " audit", "!Name of File with Input Parameters:", " case.params", "!Tag:", " tbl_", "!V1 V2",
                     f" {v1} {v2}", "!mag", f" {m0} {dm} {nm}", "!r", f" {lo} {hi} {nd}", "!Units (0=cgs; 1=g):",
                     f" {int(rng.integers(0, 2))}", "!Type of Response Spectrum (0=Sd; 1=PSV; 2=PSA):", f" {int(rng.integers(0, 3))}",
                     "!damp, nper", f" {rnd_damp(rng)} {npr}", "!per, h"] + lines + [""])
                files["stdin.txt"] = "tbl_rv_drvr.ctl\n"
            elif prog == "fas_drvr":
                L = ["audit", "case.params", ""]
                if rng.random() < 0.5:
                    fr = sorted(round(float(10 ** rng.uniform(-1.0, 1.6)), 3) for _ in range(int(rng.integers(1, 6))))
                    L += ["y", f"{len(fr)}"] + [str(x) for x in fr]
                else:
                    L += ["n", f"{round(float(rng.uniform(0.05, 0.5)), 3)} {round(float(rng.uniform(10, 60)), 1)} {int(rng.integers(2, 14))}"]
                if rng.random() < 0.6:
                    L.append("y")
                    dmp = rnd_damp(rng)
                    if rng.random() < 0.5:
                        per = rnd_periods(rng)
                        L += ["y", f"{dmp} {len(per)}"] + [str(x) for x in per]
                    else:
                        L += ["n", f"{dmp} 0.05 {round(float(rng.uniform(1, 10)), 1)} {int(rng.integers(2, 5))}"]
                else:
                    L.append("n")
                nc = int(rng.integers(1, 3))
                for kk in range(nc):
                    m, r = rnd_mr(rng)
                    L += [str(r), str(m), "fas.col" if kk == 0 else f"fas{kk}.col", "y" if kk < nc - 1 else "n"]
                files["stdin.txt"] = "\n".join(L) + "\n"
            elif prog == "tmrsk_loop_td_drvr":
                files["case.ctl"], files["stdin.txt"] = _loop_ctl(rng, "td", info["numsource"])
            elif prog == "tmrsk_loop_rv_drvr":
                files["case.ctl"], files["stdin.txt"] = _loop_ctl(rng, "rv", info["numsource"])
            elif prog == "tsk_loop_rv":
                files["case.ctl"], files["stdin.txt"], mr = _loop_ctl(rng, "tsk", info["numsource"])
                files["MR.txt"] = mr
            elif prog == "fmrsk_loop_fas_drvr":
                files["case.ctl"], files["stdin.txt"] = _loop_ctl(rng, "fas", info["numsource"])
            for fn, txt in files.items():
                (d / fn).write_text(txt)
            info["program"] = prog
            (d / "case.json").write_text(json.dumps(info, indent=1, default=str))
            names.append(name)
        out[prog] = names
    return out


def _k0_stress(rng, L, order_extra=True):
    pass


def _loop_ctl(rng, kind, numsource=1):
    """Control file text of the loop programs. Returns (ctl, stdin[, mr file])."""
    date = "03/03/23"
    out = []
    title = {"td": "tmrsk_loop_td_drvr", "rv": "tmrsk_loop_rv_drvr", "tsk": "TSKfromLoop.MRfromFile.rv_drvr",
             "fas": "fmrsk_loop_fas_drvr"}[kind]
    if kind == "tsk":
        date = "03/02/23"
    if kind == "fas":
        date = "01/24/21"
    out += [f"!! Control file for program {title}", "!! Revision date of the control file:", f"   {date}", "!! Name of Summary File:",
            "case.sum", "!! Comment:", "<comment>", "!! Name of file with SMSIM input parameters:", "case.params",
            "!! Name of Output Column File:", "case.col"]
    if kind != "fas":
        out += ["!! Write a subset of usual output information:", str(rng.choice(["Y", "N"]))]
    if kind == "fas":
        out += ["!! Character tag (first character skipped by the Fortran read):", "  a"]
    elif kind == "td":
        out += ["!! Character tag (first character is skipped by the Fortran read):", " tag12345"]
    else:
        out += ["!! Character tag:", "tmrs"]
    if kind != "fas":
        out += ["!! Fractional damping:", str(rnd_damp(rng))]
    mr_text = None
    if kind == "tsk":
        n = int(rng.integers(1, 4))
        mrl = [rnd_mr(rng) for _ in range(n)]
        mr_text = "  M    R\n" + "\n".join(f"{m} {r}" for m, r in mrl) + "\n"
        out += ["!! M and R file:", "MR.txt"]
    if kind == "rv":
        order = str(rng.choice(["SKTMR", "KTMRS", "STKMR", "SKMRT", "SKTRM"]))
        out += ["!! Order of loops:", order]
    if kind == "tsk":
        order = str(rng.choice(["KST", "KTS", "SKT", "STK", "TKS", "TSK"]))
        out += ["!! Order of loops:", order]
    if kind == "fas":
        freq = rng.random() < 0.5
        out += ["!! Are the predictor variables frequencies? (Y/N):", "Y" if freq else "N"]
        pv = rnd_periods(rng, int(rng.integers(2, 5)))
        if freq:
            pv = [round(float(x), 3) for x in 10 ** np.sort(rng.uniform(-0.7, 1.3, int(rng.integers(2, 4))))]
        if rng.random() < 0.5:
            out += ["!! log-spaced predictor variables (0) or individual (1):", "1", "!! predictor variables:", f"{len(pv)} " + " ".join(map(str, pv))]
        else:
            out += ["!! log-spaced predictor variables (0) or individual (1):", "0", "!! predictor variables:", f"{int(rng.integers(2, 5))} {pv[0]} {pv[-1] * 1.5 + 0.3:.3f}"]
    elif kind in ("td", "rv", "tsk"):
        # periods
        sub = rng.random() < 0.5
        if kind == "td":
            out += ["!! log-spaced periods (0) or individual periods (1):"]
            if sub:
                per = rnd_periods(rng)
                out += ["1", "!! periods:", f"{len(per)} " + " ".join(map(str, per))]
            else:
                out += ["0", "!! periods:", f"{int(rng.integers(1, 4))} 0.1 {round(float(rng.uniform(1, 4)), 1)}"]
        else:
            out += ["!! log-spaced periods (0) or individual periods (1):"]
            if sub:
                per = rnd_periods(rng)
                if rng.random() < 0.5:
                    per = [-1.0, 0.0] + per[:2]
                out += ["1"]
                if kind != "tsk":
                    out += ["!! compute pgv and pga also if log-spaced? (Y/N):", "Y"]
                else:
                    out += ["!! compute pgv and pga also if log-spaced? (Y/N):", "Y"]
                out += ["!! periods:", f"{len(per)} " + " ".join(map(str, per))]
            else:
                out += ["0", "!! compute pgv and pga also if log-spaced? (Y/N):", str(rng.choice(["Y", "N"])),
                        "!! periods:", f"{int(rng.integers(2, 5))} 0.1 {round(float(rng.uniform(1, 4)), 1)}"]
    if kind in ("td", "rv", "fas"):
        out += ["!! magnitudes: individual (1) or linearly spaced (0):"]
        if rng.random() < 0.6:
            ms = sorted({round(float(rng.uniform(3.5, 7.5)), 1) for _ in range(int(rng.integers(1, 3)))})
            out += ["1", "!! magnitudes:", f"{len(ms)} " + " ".join(map(str, ms))]
        else:
            m0 = round(float(rng.uniform(4.0, 6.0)), 1)
            out += ["0", "!! magnitudes:", f"{m0} 1.0 {m0 + 1.0}"]
    # k0
    out += ["!! k0 from params (-1), log (0), individual (1):"]
    kc = int(rng.choice([-1, -1, 0, 1]))
    out += [str(kc), "!! k0 line:"]
    if kc == -1:
        out += ["1"]
    elif kc == 0:
        out += [f"{int(rng.integers(1, 3))} 0.01 {g(rng.uniform(0.02, 0.05))}"]
    else:
        out += [f"2 {g(rng.uniform(0.005, 0.02))} {g(rng.uniform(0.025, 0.05))}"]
    if kind in ("td", "rv", "fas"):
        out += ["!! log-spaced distances (0) or individual (1):"]
        if rng.random() < 0.6:
            rs = sorted({round(float(10 ** rng.uniform(0.3, 2.4)), 1) for _ in range(int(rng.integers(1, 3)))})
            out += ["1", "!! distances:", f"{len(rs)} " + " ".join(map(str, rs))]
        else:
            lo = round(float(rng.uniform(5, 30)), 1)
            out += ["0", "!! distances:", f"{int(rng.integers(1, 3))} {lo} {round(lo * 4, 1)}"]
    case = int(rng.integers(1, 3))
    out += ["!! case h4rjb2rrup:", str(case)]
    if kind != "fas":
        out += ["!! mech:", str(int(rng.choice([1, 1, 2, 3])))]
    out += ["!! case 1 parameters:", "3.75  8.0", " 0.0 -1.706666667   0.303407407", " 7.50  0.0"] if case == 1 else \
        ["!! case 1 parameters:", "3.75  0.0", " 0.0 0.0 0.0", " 7.50  0.0"]
    out += ["!! stress from params (-1), log (0), individual (1):"]
    sc = int(rng.choice([-1, -1, 0, 1]))
    if numsource not in (1, 11):
        sc = -1  # the loop programs stop when a stress loop is asked for a source that does not use stress
    out += [str(sc), "!! stress line:"]
    if sc == -1:
        out += ["2 100.0 200.0"]
    elif sc == 0:
        out += [f"{int(rng.integers(1, 3))} {g(rng.uniform(50, 100))} {g(rng.uniform(120, 300))}"]
    else:
        out += [f"2 {g(rng.uniform(50, 100))} {g(rng.uniform(120, 300))}"]
    out += ["", "Stop", ""]
    ctl = "\n".join(str(x) for x in out)
    if kind == "tsk":
        return ctl, "case.ctl\n", mr_text
    return ctl, "case.ctl\n"


if __name__ == "__main__":
    r = gen_all()
    print({k: len(v) for k, v in r.items()})
