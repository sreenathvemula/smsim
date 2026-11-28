"""Run gm_add_noise_td (smsim/addnoise.py) from a small control file and write a results file.

There is no Fortran main program for gm_add_noise_td.for (a subroutine with no caller in Boore's source
folder), so this script has no Fortran counterpart to match. Its inputs and outputs are of its own design.

    python gm_add_noise_td.py control.txt [--outdir DIR]

The control file has one `key = value` per line, `!` starts a comment. Keys (defaults in brackets):
    params       params file (time-domain format)                              [required]
    mag, dist    M and R (km)                                                  [required]
    per          periods in s, blank or comma separated; -2 = WA, -3 = WWSSN-SP [0.1 0.5 1.0]
    damp         oscillator damping                                            [0.05]
    seed2        noise seed, iseed2 = -abs(seed2)                              [31]
    white        white-noise amplitude (cm/s^2)                                [0]
    spike_freq, spike_amp   spike frequencies (Hz) and amplitudes, equal counts [none]
    itype_mean   0 none, -1 spec_mean, 1 mean over t4_start..t4_stop          [0]
    t4_start, t4_stop, spec_mean                                               [1.0, 6.0, 0.0]
    flc, fhc, nslope_lc, nslope_hc, icaus, taper_beginning, taper_end          [0, 0, 0, 0, 0, 0, 0]
    save_fas     Y to write the Fourier spectrum                               [N]
    nfreq_fas    number of frequencies of the spectrum                         [100]
    nacc_save    simulation whose acc, vel, dis are written (0 = none)         [0]
    out          results file name                                             [gm_add_noise_td.out]
The results file lists the peak values, durations, Arias intensities, response spectra, and (if requested) the
Fourier spectrum and the saved series, as `name values` lines.
"""

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from smsim.addnoise import gm_add_noise_td  # noqa: E402
from smsim.params import read_params  # noqa: E402
from smsim.rng import Rng, iseed_from_seed  # noqa: E402
from smsim.smcio import fortran_es  # noqa: E402
from smsim.spectrum import setup_run  # noqa: E402
from smsim.window import get_npts_for_td_calcs  # noqa: E402

DEFAULTS = dict(per="0.1 0.5 1.0", damp="0.05", seed2="31", white="0", spike_freq="", spike_amp="", itype_mean="0",
                t4_start="1.0", t4_stop="6.0", spec_mean="0.0", flc="0", fhc="0", nslope_lc="0", nslope_hc="0",
                icaus="0", taper_beginning="0", taper_end="0", save_fas="N", nfreq_fas="100", nacc_save="0",
                out="gm_add_noise_td.out")


def read_control(path):
    """Parse the key = value control file into a dict of strings (defaults filled in)."""
    c = dict(DEFAULTS)
    for line in Path(path).read_text().splitlines():
        line = line.split("!")[0].strip()
        if line:
            k, v = line.split("=", 1)
            c[k.strip()] = v.strip()
    for k in ("params", "mag", "dist"):
        if k not in c:
            raise ValueError(f"control file lacks {k}")
    return c


def floats(s):
    return [float(t) for t in s.replace(",", " ").split()]


def run(ctl_path, outdir=None):
    """Run the simulations of the control file; returns the AddNoiseResult and the results file path."""
    c = read_control(ctl_path)
    pfile = Path(c["params"])
    if not pfile.exists():
        pfile = Path(ctl_path).resolve().parent / c["params"]
    p = read_params(pfile, tdflag=True)
    run_ = setup_run(p, float(c["mag"]), float(c["dist"]), rrup=0.0)
    grid = get_npts_for_td_calcs(p, run_)
    res = gm_add_noise_td(
        p, run_, grid, Rng(iseed_from_seed(p.seed)), floats(c["per"]), float(c["damp"]), -abs(int(c["seed2"])),
        float(c["white"]), floats(c["spike_freq"]), floats(c["spike_amp"]), c["save_fas"], int(c["nfreq_fas"]),
        int(c["nacc_save"]), int(c["itype_mean"]), float(c["t4_start"]), float(c["t4_stop"]), float(c["spec_mean"]),
        float(c["flc"]), int(c["nslope_lc"]), float(c["fhc"]), int(c["nslope_hc"]), int(c["icaus"]),
        float(c["taper_beginning"]), float(c["taper_end"]))

    def line(name, vals):
        vals = [vals] if isinstance(vals, float) else vals
        return name + " " + " ".join(fortran_es(v, 16, 8) for v in vals)

    out = Path(outdir or ".") / c["out"]
    lines = [f"npw2 {grid.npw2}", f"psvcalc {res.psvcalc}"]
    for name in ("pgasim", "pgasim_std", "pgvsim", "pgvsim_std", "pgdsim", "pgdsim_std", "arias", "arias_std",
                 "pgasimgm", "pgasimgm_std", "pgvsimgm", "pgvsimgm_std", "pgdsimgm", "pgdsimgm_std", "ariasgm",
                 "ariasgm_std", "dur_75_05", "dur_75_05gm"):
        lines.append(line(name, float(getattr(res, name))))
    if res.psvcalc == "Y":
        n = len(floats(c["per"]))
        for name in ("psvsim", "psvsim_std", "psvsimgm", "psvsimgm_std"):
            lines.append(line(name, [float(v) for v in getattr(res, name)[:n]]))
    if int(c["nacc_save"]) > 0:
        for name in ("acc_save", "vel_save", "dis_save"):
            lines.append(line(name, [float(v) for v in getattr(res, name)]))
    if c["save_fas"][:1] == "Y":
        lines.append(line("freq_fas_sim", [float(v) for v in res.freq_fas_sim]))
        lines.append(line("fas_sim", [float(v) for v in res.fas_sim]))
    out.write_text("\n".join(lines) + "\n")
    return res, out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("ctl")
    ap.add_argument("--outdir", default=None)
    a = ap.parse_args()
    _, out = run(a.ctl, a.outdir)
    print(f"results in {out}")


if __name__ == "__main__":
    main()
