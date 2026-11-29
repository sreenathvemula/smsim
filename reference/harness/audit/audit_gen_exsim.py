"""Generator of the random EXSIM_DMB audit cases (seeded, reproducible).

    python audit_gen_exsim.py     writes reference/data/audit/exsim/<case>/{<case>.params, amplification files, case.json}

The params text is built with `build` of reference/harness/exsim/make_exsim_dmb_cases.py (the 08/16/24 format). All file names are
bare names: the run folder holds the params file and the amplification files of the case.
"""

import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "exsim"))
import make_exsim_dmb_cases as M  # noqa: E402  (only `build` and BASE are used; importing writes nothing)

DATA = HERE.parents[1] / "data" / "audit" / "exsim"
SEED = 20261130
N_CASES = 40


def g(x, nd=4):
    return f"{x:.{nd}g}"


def amp_text(rng, n, fmax=30.0):
    f = np.logspace(-2.0, math.log10(fmax), n)
    a = 1.0 + np.cumsum(rng.uniform(0.0, 0.2, n))
    return f"{n} ! nfrequencies\n" + "".join(f" {f[i]:.4g} {a[i]:.4f}\n" for i in range(n))


def make_case(rng, k):
    label = f"x{k:02d}"
    kw = {}
    info = {}
    mag = round(float(rng.uniform(4.6, 7.0)), 2)
    stress = round(float(rng.uniform(40, 200)), 1)
    kw["ms"] = f"  {mag} {stress}"
    kw["rho_line"] = f"    {round(float(rng.uniform(2.4, 3.2)), 2)} {round(float(rng.uniform(3.2, 3.9)), 2)} 0.707 0.55 2.0"
    # geometrical spreading
    nseg = int(rng.integers(1, 4))
    rl = [1.0] + sorted(round(float(x), 1) for x in rng.uniform(30, 150, nseg - 1))
    for i in range(1, nseg):
        if rl[i] <= rl[i - 1] + 5:
            rl[i] = rl[i - 1] + 30.0
    sl = [-1.0 + rng.uniform(-0.4, 0.3)] + [float(x) for x in rng.uniform(-0.6, 0.3, nseg - 1)]
    kw["gsprd"] = ["    1.0", f"    {nseg}"] + [f"      {rl[i]} {g(sl[i])} {g(rng.choice([0.0, 0.0, 0.1, -0.1]))} 6.5" for i in range(nseg)]
    # Q
    if rng.random() < 0.5:
        kw["q"] = f"   1.0 {int(rng.uniform(300, 1200))} {g(rng.uniform(0.0, 0.6))} 1.4242 1.4242 1.0 893.0 0.32 {g(rng.uniform(3.4, 3.9))}   "
    else:
        f1 = rng.uniform(0.5, 2.0)
        kw["q"] = (f"   1.0 {int(rng.uniform(300, 1200))} {g(rng.uniform(0.1, 0.5))} {g(f1)} {g(f1 + rng.uniform(1, 6))} 1.0 "
                   f"{int(rng.uniform(400, 1000))} {g(rng.uniform(0.1, 0.5))} {g(rng.uniform(3.4, 3.9))}   ")
    # path duration
    nk = int(rng.integers(1, 7))
    rd = [0.0] + sorted(round(float(x), 1) for x in rng.uniform(5, 200, nk - 1))
    for i in range(1, nk):
        if rd[i] <= rd[i - 1]:
            rd[i] = rd[i - 1] + 5.0
    du = [0.0]
    for i in range(1, nk):
        du.append(max(0.0, round(du[-1] + float(rng.uniform(-1, 4)), 1)))
    kw["dur"] = [f"    {nk}"] + [f"    {rd[i]} {du[i]}" for i in range(nk)] + [f"  {g(rng.uniform(0.0, 0.1))}"]
    # site diminution, low cut, window
    if rng.random() < 0.2:
        kw["site_dim"] = f"    {g(rng.uniform(8, 30))} 0.0 0.0 6.0"
    else:
        kw["site_dim"] = f"    0.0 {g(rng.uniform(0.003, 0.05))} {g(rng.choice([0.0, 0.0, rng.uniform(-0.003, 0.003)]))} {g(rng.uniform(5, 7))}"
    kw["lowcut"] = " 0.0 8" if rng.random() < 0.3 else f" {g(rng.uniform(0.02, 0.3))} {int(rng.choice([4, 8, 12]))}"
    kw["window"] = (f"    {int(rng.integers(0, 2))} {g(rng.uniform(0.03, 0.1))} {g(rng.uniform(0.1, 0.3))} {g(rng.uniform(0.03, 0.08))} "
                    f"{g(rng.uniform(1.8, 2.5))} {g(rng.uniform(1.0, 2.5))}")
    dt = float(rng.choice([0.005, 0.01, 0.01, 0.02]))
    nsims = int(rng.integers(1, 4))
    seed = int(rng.integers(1, 99999))
    tpad = round(float(rng.uniform(2.0, 6.0)), 1)
    kw["timing"] = f" {tpad} {round(float(rng.uniform(2.0, 6.0)), 1)} {dt} {seed}.0 {nsims}"
    # fault
    ftype = str(rng.choice(["R", "S", "N", "U"]))
    kw["ftype"] = f"  {ftype}"
    Ltot = 10 ** (-2.4 + 0.58 * mag) * rng.uniform(0.7, 1.3)
    Wtot = 10 ** (-1.6 + 0.4 * mag) * rng.uniform(0.7, 1.3)
    nl = int(rng.integers(2, 8))
    nw = int(rng.integers(1, 6))
    dl = round(Ltot / nl, 1)
    dw = round(Wtot / nw, 1)
    dl, dw = max(dl, 0.5), max(dw, 0.5)
    Ltot, Wtot = round(dl * nl + 0.01, 2), round(dw * nw + 0.01, 2)
    kw["fault"] = f"  {Ltot}  {Wtot}  {dl} {dw} {g(rng.uniform(40, 120))}"
    kw["strike"] = f"  {g(rng.uniform(0, 359))} {g(rng.uniform(25, 90))} {g(rng.uniform(0.5, 5.0))}"
    kw["vrup"] = f"  {g(rng.uniform(0.6, 0.9))}"
    hk = int(rng.integers(0, 3))
    if hk == 0:
        kw["hypo"] = f" -1.0 -1.0 -{int(rng.integers(1, 4))}"
    elif hk == 1:
        kw["hypo"] = f" {g(rng.uniform(0.2, 0.9) * Ltot)} {g(rng.uniform(0.2, 0.9) * Wtot)} 1"
    else:
        kw["hypo"] = f" -1.0 -1.0 -{int(rng.integers(1, 3))}"
    kw["rise"] = f" {int(rng.integers(1, 3))}"
    kw["dyn"] = f"  {int(rng.integers(0, 2))}   {g(rng.choice([20.0, 50.0, 100.0]))}"
    kw["scalef"] = f"  {int(rng.integers(1, 4))}"
    sw = int(rng.choice([-1, -1, 1, 1, 0]))
    kw["slipw"] = f"  {sw}"
    files = {}
    kw["slipf"] = "  slipw.txt"
    files["slipw.txt"] = " ".join(f"{1 + 0.5 * math.sin(i):.3f}" for i in range(nl * nw + 8)) + "\n"
    if rng.random() < 0.35:
        kw["papa"] = f"  1   {g(rng.uniform(0.8, 1.6))}  {g(rng.uniform(25, 95))}  {g(rng.uniform(3, 7))}  {g(rng.uniform(8, 25))}"
    else:
        kw["papa"] = "  0   1.0  90.0  4.0  10."
    files["crust.txt"] = amp_text(rng, int(rng.integers(1, 9)))
    files["siteamp.txt"] = amp_text(rng, int(rng.integers(1, 6)))
    kw["crust"] = "  crust.txt"
    kw["site"] = "  siteamp.txt"
    kw["fas_avg"] = f"  {int(rng.integers(1, 4))}"
    kw["psa_sims"] = f"  {int(rng.integers(1, 4))}"
    kw["psa_hypos"] = f"  {int(rng.integers(1, 4))}"
    kw["wsite"] = " Y" if rng.random() < 0.7 else " N"
    kw["stem"] = f" run_{label}"
    kw["damp"] = f" {g(rng.choice([5.0, 5.0, 2.0, 10.0, rng.uniform(1, 15)]))}"
    nf = int(rng.integers(3, 20))
    kw["nfreq"] = f"  {nf} {g(rng.uniform(0.1, 0.5))}   {g(rng.uniform(15, 30))}"
    nfo = int(rng.integers(1, 5))
    fl = [-1.0, 99.0, 0.5, 1.0, 2.5, 5.0, 10.0]
    kw["nfout"] = f" {nfo} "
    kw["fout"] = " " + " ".join(str(x) for x in fl[:nfo])
    # sites
    cf = int(rng.integers(1, 4))
    ns = int(rng.integers(1, 4))
    kw["coordflag"] = f"  {cf}"
    kw["move"] = " Y" if rng.random() < 0.25 else " N"
    if cf == 1:
        lat, lon = 35.0, -118.0
        kw["latlon"] = f"  {lat} {lon}"
        sites = [f"  {lat + rng.uniform(-1.5, 1.5):.3f} {lon + rng.uniform(-1.5, 1.5):.3f}" for _ in range(ns)]
    elif cf == 2:
        sites = [f"  {g(10 ** rng.uniform(0.7, 2.3))} {g(rng.uniform(0, 359))}" for _ in range(ns)]
    else:
        sites = [f"  {g(rng.uniform(-150, 150))} {g(rng.uniform(-150, 150))}" for _ in range(ns)]
    kw["sites"] = sites + [" stop"]
    info.update(mag=mag, stress=stress, dt=dt, nsims=nsims, seed=seed, nl=nl, nw=nw, ftype=ftype, hypo=kw["hypo"], papa=kw["papa"],
                coordflag=cf, nsites=ns, slipw=sw, scale=kw["scalef"], rise=kw["rise"], dyn=kw["dyn"])
    return label, kw, files, info


def gen_all():
    DATA.mkdir(parents=True, exist_ok=True)
    master = np.random.default_rng(SEED)
    seeds = master.integers(0, 2 ** 31, N_CASES)
    labels = []
    for k in range(N_CASES):
        rng = np.random.default_rng(int(seeds[k]))
        label, kw, files, info = make_case(rng, k)
        d = DATA / label
        d.mkdir(parents=True, exist_ok=True)
        (d / f"{label}.params").write_text(M.build(label, **kw))
        for fn, txt in files.items():
            (d / fn).write_text(txt)
        (d / "case.json").write_text(json.dumps(info, indent=1, default=str))
        labels.append(label)
    return labels


if __name__ == "__main__":
    print(len(gen_all()), "cases in", DATA)
