"""Python equivalent of SMSIM's a_ts_drvr: a suite of simulated acceleration time series.

Usage (from the folder that holds the control and params files, as for the Fortran program)

    python a_ts_drvr.py [a_ts_drvr.ctl] [--outdir DIR]

The control file has the format of a_ts_drvr.ctl (see run_ena/a_ts_drvr.ctl): comment lines starting
with ! or |, then in order a one-line message, the summary file name, the params file name, the stem
of the smc file names, "M R", and "nsims_total nsims_start nsims2save". Each saved series goes to
<stem><isim as 5 digits>.smc. The summary file lists the sample counts, the sorted peak
accelerations and their arithmetic and geometric means.

The summary file has the lines of the Fortran one (banner, echo of the params file by write_params, the
tables), apart from the date, time and elapsed-time values. Differences from the Fortran program: no
screen banner or prompt (the control file name is an argument), and a seed of -999 uses the clock through
iseed_from_seed (the Fortran count cannot be reproduced).
"""

import argparse
import sys
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from smsim.fortran_io import es_, es_d, f_, fstop, i_, ld_line, sp  # noqa: E402
from smsim.fortran_io import Records
from smsim.params import read_params  # noqa: E402
from smsim.paramsio import banner, write_params  # noqa: E402
from smsim.rng import Rng, iseed_from_seed  # noqa: E402
from smsim.smcio import default_heads, fortran_es, smc_write  # noqa: E402
from smsim.spectrum import setup_run  # noqa: E402
from smsim.timedomain import acc_ts  # noqa: E402
from smsim.util import avg_std, date_and_time, fmax, mnmax, sort2, time_diff  # noqa: E402
from smsim.window import get_npts_for_td_calcs  # noqa: E402

_f32 = np.float32


@dataclass
class Result:
    """What the run produced, for tests and scripts."""

    pga: np.ndarray  # peak acceleration of each simulation, in order
    nstart: int
    nstop: int
    npw2: int
    te: float
    smc_files: list = field(default_factory=list)
    sum_file: str = ""


def read_control(path):
    """Read the control file. Ports the reads of a_ts_drvr; returns a dict."""
    rd = Records(Path(path).read_text(), str(path))
    out = {}
    rd.skipcmnt()
    out["message"] = rd.read_a(80)
    rd.skipcmnt()
    out["f_sum"] = rd.read_a(200).strip()
    rd.skipcmnt()
    out["f_params"] = rd.read_a(200).strip()
    rd.skipcmnt()
    out["stem"] = rd.read_a(200).strip()
    rd.skipcmnt()
    out["amag"], out["r"] = rd.read_list("rr")
    rd.skipcmnt()
    out["nsims_total"], out["nsims_start"], out["nsims2save"] = rd.read_list("iii")
    return out


def run(ctl_path, outdir=None):
    """Run a_ts_drvr for one control file. Writes the summary and smc files into outdir (default: cwd).

    The summary file has the lines of the Fortran one, including the banner, the echo of the params
    file (write_params) and one line per saved series with the real header value for the sample rate.
    """
    ymd, time_start = date_and_time()
    date = f"{ymd[0:4]}/{ymd[4:6]}/{ymd[6:8]}"
    tstart = f"{time_start[0:2]}:{time_start[2:4]}:{time_start[4:10]}"
    # The control file is read record by record, as Fortran does, so that an error in a late line leaves
    # the summary file as far as it had been written.
    rd = Records(Path(ctl_path).read_text(), str(ctl_path))
    outdir = Path(outdir) if outdir else Path.cwd()
    rd.skipcmnt()
    message = rd.read_a(80)
    rd.skipcmnt()
    f_sum = outdir / rd.read_a(200).strip()
    sumf = open(f_sum, "w")

    def w(text=""):
        sumf.write(text + "\n")

    w(" Summary file for program a_ts_drvr")
    w("   Using control file: " + Path(ctl_path).name.ljust(200))
    w(" *** Results computed using A_TS_DRVR ***")
    banner(sumf)
    w(message.ljust(80)[:80])
    w()
    w(" Date: " + date)
    w(" Time Start: " + tstart)
    w()
    rd.skipcmnt()
    name_params = rd.read_a(200).strip()
    f_params = Path(name_params)
    if not f_params.exists():  # as Fortran: relative to the working folder, then to the control file
        f_params = Path(ctl_path).resolve().parent / name_params
    if not f_params.exists():
        sumf.close()
        fstop(" ******* Parameter file " + name_params + " does not exist; QUITTING!!! ******* ")
    w(" file with parameters: " + name_params)
    p = read_params(f_params, tdflag=True)
    write_params(sumf, p, True)
    rd.skipcmnt()
    stem = rd.read_a(200).strip()
    w(" Stem = " + stem)
    rd.skipcmnt()
    amag, r = (_f32(v) for v in rd.read_list("rr"))
    w(" amag    r =")
    w("  " + f_(4, 2, amag) + " " + f_(7, 2, r))
    run_ = setup_run(p, float(amag), float(r), rrup=0.0)  # a_ts_drvr never sets rrup (0 in COMMON)
    rd.skipcmnt()
    nsims_total, nsims_start, nsims2save = rd.read_list("iii")
    w(" nsims_total, nsims_start, nsims2save = ")
    w(ld_line(nsims_total, nsims_start, nsims2save))
    ctl = {"f_params": name_params}
    grid = get_npts_for_td_calcs(p, run_)
    w(" nstart, nstop = " + " " + i_(6, grid.nstart) + " " + i_(6, grid.nstop))
    w(" npw2, te = " + " " + i_(6, grid.npw2) + " " + " " + f_(8, 2, grid.te))
    rng = Rng(iseed_from_seed(p.seed))
    dt = _f32(p.dt)
    pga = np.zeros(max(nsims_total, 0), dtype=_f32)  # Fortran: pga(3000), the loops below do not run for nsims_total <= 0
    smc_files = []
    jsim = 0
    for isim in range(1, nsims_total + 1):
        acc = acc_ts(p, run_, grid, rng)
        amin, amax = mnmax(acc, 1, grid.npw2)
        pga[isim - 1] = fmax(abs(amin), abs(amax))
        if isim >= nsims_start and jsim < nsims2save:
            jsim += 1
            f_smc = outdir / f"{stem}{isim:05d}.smc"
            ch, ih, rh = default_heads()
            ih[16] = grid.npw2
            rh[1] = _f32(1.0 / float(dt))  # real_head(2) = 1.0d0 / dble(dt)
            w(" jsim, real_head(2), dble(real_head(2)), 1.0d0/dble(dt),        dt = " + " " + i_(6, jsim)
              + " " + es_d(15, 6, rh[1]) + " " + es_d(15, 6, rh[1]) + " " + es_d(15, 6, 1.0 / float(dt))
              + " " + es_(15, 6, dt))
            comments = [
                "|",
                "| File made using program a_ts_drvr",
                f"|   on {date} at time {tstart}",
                f"|   simulation  {jsim:6d} of  {p.nsims:6d}",
                f"|   starting at simulation  {nsims_start:6d}",
                f"|    using control file {Path(ctl_path).name}",
                f"|    and params file {ctl['f_params']}",
                "|   for M = " + " " + f_(4, 2, amag) + " and R, Rmod = " + " " + f_(7, 2, r) + " " + f_(7, 2, _f32(run_.rmod)),
                f"|   fa, fb =  {fortran_es(run_.scale.fa, 11, 4)} {fortran_es(run_.scale.fb, 11, 4)}",
                f"|   and dursource, durpath =  {fortran_es(grid.dursource, 11, 4)} {fortran_es(grid.durpath, 11, 4)}",
                f"|   and dursource + durpath =  {fortran_es(grid.dursource + grid.durpath, 11, 4)}",
                "|",
            ]
            ih[15] = len(comments)
            itype = 1 if p.fcut == 0.0 else 2
            smc_write(f_smc, acc, ch, itype, ih, rh, comments, "standard")
            smc_files.append(str(f_smc))
    pga_sorted, index = sort2(pga, np.arange(1, max(nsims_total, 0) + 1, dtype=_f32))
    arith, _ = avg_std(pga, 1, nsims_total)
    geom, _ = avg_std(pga, 2, nsims_total)
    w()
    w(" index" + sp(7) + "pga")
    for i_idx, a in zip(index, pga_sorted):
        w(" " + i_(5, int(i_idx)) + " " + es_(10, 3, a))
    w()
    w(" arithmetic mean = " + " " + es_(10, 3, arith))
    w(" geometric mean = " + " " + es_(10, 3, geom))
    w()
    w()
    time_stop = date_and_time()[1]
    w(" Time Stop: " + f"{time_stop[0:2]}:{time_stop[2:4]}:{time_stop[4:10]}")
    w(" Elapsed time (sec): " + " " + es_(10, 3, time_diff(time_start, time_stop)))
    sumf.close()
    return Result(pga, grid.nstart, grid.nstop, grid.npw2, grid.te, smc_files, str(f_sum))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("ctl", nargs="?", default="a_ts_drvr.ctl")
    ap.add_argument("--outdir", default=None)
    a = ap.parse_args()
    res = run(a.ctl, a.outdir)
    print(f"{len(res.smc_files)} smc files written; summary in {res.sum_file}")


if __name__ == "__main__":
    main()
