"""tbl_rv_drvr with the cells of a table computed together (the fast counterpart of `examples/tbl_rv_drvr.run_driver`).

The example program evaluates every cell of a table (one magnitude, one distance, one period) with its own call of `gm_rv`. The
cells of one table do not depend on each other, so this module collects the magnitude and distance of every cell of a table first,
computes all of them with `smsim.fast.cells.gm_cells` (one pass over arrays of runs) and then writes the table lines. The
statements and the output are those of the example program, including its behaviour that is not obvious:

* `rmod_calc` is called once per distance, before the loop over magnitudes, with the magnitude that the previous call left (the
  last magnitude of the previous distance, 0 before the first), and every magnitude of the distance uses that rmod and f_ff.
* gsprd option 2 sets `r_ref = 1` after the first spectrum, so the constant of the second cell of a run uses another `r_ref`.
  Option 1 sets `r1_dmb_gsprd`. The same changes are made to the Params of the driver, at the same place in the sequence.
* Cells that `gm_cells` leaves to the scalar code (see `smsim.fast.cells`) run through `gm_rv_fast` in the order of the cells.

`use_fast(tbl_rv_drvr)` replaces `run_driver` by `make_run_driver(module)`.
"""

import copy
from contextlib import ExitStack
from dataclasses import replace
from pathlib import Path

import numpy as np

from ..constants import TWOPI
from ..driver_io import date_lines, is_blank4
from ..fortran_io import Console, es_, f32, f_, i_, ld_int
from ..params import read_params
from ..paramsio import banner, write_params
from ..path import const_am0_gsprd, rmod_calc
from ..rv import get_fup
from ..site import bjfv1v2f
from ..source import spect_scale
from ..spectrum import gsprd_freq_side_effects, setup_run
from ..util import date_and_time, skipcmnt, time_diff, trim_text
from .cells import Cells, gm_cells
from .rv import gm_rv_fast

_f32 = np.float32

def _eval_cells(p, cells, rmods, f_ffs, amags, rs, fup, iaorins, idva, perosc, damp, state_rref):
    """gmsim of each cell as float32, in the order of the cells; applies the COMMON changes of gm_rv to p."""
    gm, done = gm_cells(p, cells, fup, iaorins, idva, perosc, damp)
    out = np.empty(len(amags), dtype=_f32)
    for k in range(len(amags)):
        if done[k]:
            out[k] = _f32(gm[k])
            continue
        pc = copy.copy(p)
        pc.r_ref = float(cells.r_ref[k])
        run = setup_run(pc, float(amags[k]), float(rs[k]), rrup=0.0, iaorins=iaorins, idva=idva, damp=float(damp))
        gs = const_am0_gsprd(pc, run.scale.am0, float(amags[k]), float(rmods[k]), 0.0)
        run = replace(run, rmod=float(rmods[k]), f_ff=float(f_ffs[k]), gs=gs)
        out[k] = _f32(gm_rv_fast(run, fup, float(perosc)).gmsim)
    return out


def make_run_driver(mod):
    """run_driver(lines, workdir=".", echo=True) of the module `mod` (tbl_rv_drvr) with batched cells."""

    def run_driver(lines, workdir=".", echo=True):
        with ExitStack() as stack:
            _run_driver(mod, lines, workdir, echo, stack)

    return run_driver


def _run_driver(mod, lines, workdir, echo, stack):
    con = Console(lines, echo)
    wd = Path(workdir)

    while True:
        con.prompt(" Enter name of control file (cr = tbl_rv_drvr.ctl; ctl-brk to quit): ")
        f_ctl = con.read_line()[:80]
        if is_blank4(f_ctl):
            f_ctl = "tbl_rv_drvr.ctl"
        f_ctl = trim_text(f_ctl)
        if (wd / f_ctl).exists():
            break
        con.prompt(" ******* CONTROL FILE " + f_ctl + " DOES NOT EXIST, ENTER A VALID FILE NAME ******* ")
    ctl = Console((wd / f_ctl).read_text().splitlines(), echo=False)

    skipcmnt(ctl)
    date_ctl_in = trim_text(ctl.read_a(30))
    if "08/24/10" != date_ctl_in:
        con.prompt(" The control file has the wrong date; STOP!")
        return

    cm = skipcmnt(ctl)
    f_sum = trim_text(ctl.read_a(80))
    nu_sum = stack.enter_context(open(wd / f_sum, "w"))

    def wsum(text=""):
        nu_sum.write(text + "\n")

    banner(nu_sum)
    for c in cm:
        wsum(c)
    wsum(f_sum)
    for c in skipcmnt(ctl):
        wsum(c)
    message = trim_text(ctl.read_a(80))
    wsum(" " + message)
    for c in skipcmnt(ctl):
        wsum(c)
    f_param = trim_text(ctl.read_a(80))
    wsum(f_param)
    for c in skipcmnt(ctl):
        wsum(c)
    tag4fname = trim_text(ctl.read_a(60))
    wsum(tag4fname)

    for c in skipcmnt(ctl):
        wsum(c)
    v1, v2 = (_f32(v) for v in ctl.read_list(2))
    wsum("  " + f_(7, 2, v1) + " " + f_(7, 2, v2))

    for c in skipcmnt(ctl):
        wsum(c)
    amaglow, damag, nmag = ctl.read_list(3)
    amaglow, damag, nmag = _f32(amaglow), _f32(damag), int(nmag)
    wsum("  " + f_(4, 2, amaglow) + " " + f_(4, 2, damag) + " " + i_(2, nmag))
    amag4print = [_f32(_f32(imag) * damag + amaglow) for imag in range(nmag)]
    amaghigh = amag4print[nmag - 1]

    for c in skipcmnt(ctl):
        wsum(c)
    rrlow, rrhigh, ndist = ctl.read_list(3)
    rrlow, rrhigh, ndist = _f32(rrlow), _f32(rrhigh), int(ndist)
    wsum("  " + f_(6, 2, rrlow) + " " + f_(7, 2, rrhigh) + " " + i_(3, ndist))
    dlogr = _f32(_f32(1.0) / _f32(ndist - 1)) * np.log10(_f32(rrhigh / rrlow))

    wsum(" *** Results computed using tbl_rv_drvr ***")
    date, time_begin = date_and_time()
    wsum()
    for ln in date_lines(date, time_begin):
        wsum(ln)
    wsum()
    wsum(" file with parameters: " + f_param[:20])

    p = read_params(wd / f_param, tdflag=False)
    write_params(nu_sum, p, False)
    fup = get_fup(p.fm, p.akappa, p.amp_cutoff)
    wsum(" fup calculated in driver = " + es_(10, 3, fup))

    for c in skipcmnt(ctl):
        wsum(c)
    i_units = ctl.read_ints(1)[0]
    wsum(ld_int(i_units))
    for c in skipcmnt(ctl):
        wsum(c)
    i_type_rs = ctl.read_ints(1)[0]
    wsum(ld_int(i_type_rs))
    for c in skipcmnt(ctl):
        wsum(c)
    damp, nper = ctl.read_list(2)
    damp, nper = _f32(damp), int(nper)
    wsum("  " + f_(5, 3, damp) + " " + i_(3, nper))
    for c in skipcmnt(ctl):
        wsum(c)

    amag = _f32(0.0)
    unit_fctr = _f32(0.0)
    freq_osc = _f32(0.0)
    opt = p.i_gsprd_option
    scales = {}
    for _ in range(nper):
        perosc, h = (_f32(v) for v in ctl.read_list(2))
        wsum()
        if perosc > 0.0:
            freq_osc = _f32(TWOPI) / perosc

        f_tbl = mod.construct_fname(tag4fname, perosc)
        nu_tbl = stack.enter_context(open(wd / f_tbl, "w"))

        def wtbl(text=""):
            nu_tbl.write(text + "\n")

        if perosc < 0.0:  # pgv
            wtbl(" log pgv(cm/s)")
            iaorins, idva, amp_bjf, unit_fctr = 1, 1, _f32(1.0), _f32(1.0)
        elif perosc == 0.0:  # pga
            if i_units == 0:
                wtbl(" log pga(cm/s/s)")
                unit_fctr = _f32(1.0)
            else:
                wtbl(" log pga(g)")
                unit_fctr = _f32(1.0) / _f32(981.0)
            iaorins, idva = 1, 2
            amp_bjf = _f32(bjfv1v2f(perosc, v1, v2))
        else:  # response spectrum
            iaorins, idva = 2, 0
            amp_bjf = _f32(bjfv1v2f(perosc, v1, v2))
            if i_type_rs == 0:
                wtbl(" log Sd(cm), T, damp = " + f_(8, 4, perosc) + " " + f_(5, 2, damp))
                unit_fctr = _f32(1.0)
            elif i_type_rs == 1:
                wtbl(" log psv(cm/s), T, damp = " + f_(8, 4, perosc) + " " + f_(5, 2, damp))
                unit_fctr = _f32(1.0)
            elif i_type_rs == 2:
                if i_units == 0:
                    wtbl(" log psa(cm/s/s), T, damp = " + f_(8, 4, perosc) + " " + f_(5, 2, damp))
                    unit_fctr = _f32(1.0)
                else:
                    wtbl(" log psa(g), T, damp = " + f_(8, 4, perosc) + " " + f_(5, 2, damp))
                    unit_fctr = _f32(1.0) / _f32(981.0)
            else:
                con.prompt(f" QUITTING!!! Illegal value of i_type_rs (={i_type_rs:3d})")

        wsum(" Writing results into table " + f_tbl)
        wsum(" Perosc, h, V1, V2, AmpBJF: " + f_(7, 3, perosc) + " " + f_(6, 2, h) + " " + f_(6, 1, v1)
             + f_(6, 1, v2) + " " + es_(10, 3, amp_bjf))

        for ln in date_lines(date, time_begin):
            wtbl(ln)
        wtbl(" file with input parameters: " + f_param[:20])
        wtbl(" maglow, maghigh, dmag, nmag:")
        wtbl("  " + "".join(" " + f_(5, 2, v) for v in (amaglow, amaghigh, damag)) + " " + i_(3, nmag))
        wtbl(" rlow, rhigh, dlogr, ndist:")
        wtbl("  " + "".join(" " + f_(6, 1, v) for v in (rrlow, rrhigh, dlogr)) + " " + i_(3, ndist))
        wtbl("     Rxh logRxh    h       R  logR   f_ff    rmod"
             + "".join("       " + f_(4, 2, a) + " logPSA" for a in amag4print))

        # ---- the cells of the table: distance, then magnitude (the stale amag of rmod_calc is that of the previous distance)
        rxh_l, r_l, rmod_l, fff_l = [], [], [], []
        c_amag, c_r, c_rmod, c_fff = [], [], [], []
        for idist in range(ndist):
            rxh = _f32(rrlow * _f32(10.0) ** (dlogr * _f32(idist)))
            r = _f32(np.sqrt(_f32(rxh ** 2 + h ** 2)))
            rmod_s, f_ff_s = rmod_calc(float(r), float(amag), p)
            rmod_s, f_ff_s = f32(rmod_s), f32(f_ff_s)
            rxh_l.append(rxh)
            r_l.append(r)
            rmod_l.append(rmod_s)
            fff_l.append(f_ff_s)
            for imag in range(nmag):
                amag = amag4print[imag]
                if con.echo:
                    con.prompt(f"+ Compute: per, r, f_ff, rmod, m = {f_(7, 3, perosc)} {f_(6, 1, r)} {f_(4, 1, f_ff_s)} "
                               f"{f_(6, 1, rmod_s)} {f_(5, 2, amag)}")
                c_amag.append(float(amag))
                c_r.append(float(r))
                c_rmod.append(float(rmod_s))
                c_fff.append(float(f_ff_s))
        c_amag, c_r, c_rmod, c_fff = (np.array(v) for v in (c_amag, c_r, c_rmod, c_fff))
        ncell = c_amag.size
        sc = []
        for a in c_amag:
            s = scales.get(a)
            if s is None:
                s = scales[a] = spect_scale(p, float(a), 0.0)
            sc.append(s)
        # r_ref seen by the const of each cell: option 2 sets it to 1 after the first spectrum of the run
        r_ref = np.full(ncell, float(p.r_ref))
        if opt == 2 and ncell:
            r_ref[1:] = 1.0
        cells = Cells(c_amag, c_rmod, r_ref, sc)
        gm = _eval_cells(p, cells, c_rmod, c_fff, c_amag, c_r, fup, iaorins, idva, float(perosc), float(damp), None)
        if ncell:
            # the changes that gm_rv leaves in COMMON (the cells that the scalar code ran have made them already)
            gsprd_freq_side_effects(SimpleNamespace_run(p, float(c_rmod[-1])))
        if perosc > 0.0:  # only for response spectra
            if i_type_rs == 0:
                gm = (gm / freq_osc).astype(_f32)
            if i_type_rs == 2:
                gm = (gm * freq_osc).astype(_f32)
        vals_all = (amp_bjf * unit_fctr * gm).astype(_f32)
        for idist in range(ndist):
            vals = vals_all[idist * nmag:(idist + 1) * nmag]
            rxh, r, rmod_s, f_ff_s = rxh_l[idist], r_l[idist], rmod_l[idist], fff_l[idist]
            wtbl(" " + f_(7, 2, rxh) + "  " + f_(5, 2, np.log10(rxh)) + " " + f_(4, 1, h) + " " + f_(7, 2, r) + " "
                 + f_(5, 2, np.log10(r)) + " " + f_(7, 2, f_ff_s) + " " + f_(7, 2, rmod_s)
                 + "".join(" " + es_(10, 3, v) + " " + f_(6, 3, mod.log10_f32(v)) for v in vals))
        nu_tbl.close()

    wsum()
    date, time_end = date_and_time()
    wsum(" Total elapsed time (sec):  " + es_(10, 3, time_diff(time_begin, time_end)))
    nu_sum.close()


class SimpleNamespace_run:
    """Just enough of a RunState for gsprd_freq_side_effects: params and rmod."""

    def __init__(self, params, rmod):
        self.params = params
        self.rmod = rmod
