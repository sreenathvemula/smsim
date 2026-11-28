"""Interpolation of a crustal amplification table (crustal_amps_interpolate.for and
crustal_amps_interpolate_function.for).

Public API
    crustal_amps_interpolate_function(f, famp, amp, interp_type) -> amplification at f (float32)
    run_crustal_amps_interpolate(ctl_file, workdir=".")           the program

interp_type: 1 linear f and A, 2 linear f and log A, 3 log f and linear A, 4 log f and log A.
The value is the first amplitude below famp[0] and the last above famp[-1]. Between knots it
interpolates in the cell found by the Numerical Recipes locate. smsim.site.crustal_amp_factor does
the same for the spectrum, in float64.

Control file (see control_files/crustal_amps_interpolate.ctl): comment lines, the control file
date 02/10/15, the table file, velocity and density of the table and of the modified amplification,
the frequency flag (0 log spaced: nfreqs, freq_start, freq_stop; 1 listed: nfreqs and the
frequencies), the interpolation type and the output file. The output lists f, log10 f, the
amplification and the amplification times sqrt(vel_out dens_out / (vel_in dens_in)).

All computations are float32 with the operation order of the Fortran. A real exponent is powf
(float64 rounded to float32). Relative file names are taken relative to workdir, as Fortran takes
them relative to the working folder.

Fortran stops (ValueError here): wrong control file date, freq_start <= 0 for log spaced frequencies,
and an interpolation type outside 1 to 4. For that last case the Fortran program has already written
the output file header up to the line that says the type is not valid, and so has this function.
The control file shipped in control_files has 0.005 100 50 on the frequency line, which the program
reads as nfreqs = 0.005 and Fortran stops with a read error, so ValueError is raised for it too.
"""

import os
import re

import numpy as np

from . import f32math as fm
from .fortran_io import f_, i_, Records
from .reff import locate_nr
from .smcio import fortran_es
from .util import trim_c

F = np.float32
DATE_CTL_CORRECT = "02/10/15"


def crustal_amps_interpolate_function(f, famp, amp, interp_type, namps=None):
    """Amplification at frequency f from the table (famp, amp) of namps points. Ports the function.

    Raises ValueError for an interp_type outside 1 to 4 (Fortran leaves the result undefined, and
    the program never calls the function with such a type).
    """
    famp = np.asarray(famp, dtype=F)
    amp = np.asarray(amp, dtype=F)
    n = len(famp) if namps is None else namps
    f = F(f)
    if f <= famp[0]:
        return amp[0]
    if f >= famp[n - 1]:
        return amp[n - 1]
    j = locate_nr(famp[:n], f) - 1  # 0-based lower knot
    if interp_type == 1:
        slope = (amp[j + 1] - amp[j]) / (famp[j + 1] - famp[j])
        return F(amp[j] + slope * (f - famp[j]))
    if interp_type == 2:
        slope = fm.log10(amp[j + 1] / amp[j]) / (famp[j + 1] - famp[j])
        return F(amp[j] * fm.power(F(10.0), slope * (f - famp[j])))
    if interp_type == 3:
        slope = (amp[j + 1] - amp[j]) / fm.log10(famp[j + 1] / famp[j])
        return F(amp[j] + slope * fm.log10(f / famp[j]))
    if interp_type == 4:
        slope = fm.log10(amp[j + 1] / amp[j]) / fm.log10(famp[j + 1] / famp[j])
        return F(amp[j] * fm.power(f / famp[j], slope))
    raise ValueError(f"interp_type = {interp_type} is not 1 to 4")


_INTERP_TEXT = {1: "; linear f, linear A", 2: "; linear f, log A", 3: "; log f, linear A",
                4: "; log f, log A"}


def run_crustal_amps_interpolate(ctl_file, workdir="."):
    """The program crustal_amps_interpolate. Reads ctl_file, writes the output file named in it.

    Returns a dict with the table (famp, amp), the output frequencies and the two amplification
    columns, for tests and scripts.
    """
    def path(name):
        return name if os.path.isabs(name) else os.path.join(workdir, name)

    ctl = Records.from_file(ctl_file)
    ctl.skipcmnt()
    date_in, _ = trim_c(ctl.read_a(30).ljust(30))
    if date_in.rstrip(" ") != DATE_CTL_CORRECT:
        print(" The control file has the wrong date (date_ctl_in(1:nc_date_ctl_in))")
        print(" The correct date is (date_ctl_correct(1:nc_date_ctl_correct)); STOP!")
        raise ValueError("The control file has the wrong date")
    ctl.skipcmnt()
    f_amps, _ = trim_c(ctl.read_a(200).ljust(200))
    f_amps = f_amps.rstrip(" ")
    print(" Working on file " + f_amps)
    tab = Records.from_file(path(f_amps))
    tab.skipcmnt()
    (namps,) = tab.read_list("i")
    print("  namps = ", namps)
    famp = np.zeros(namps, dtype=F)
    amp = np.zeros(namps, dtype=F)
    for i in range(namps):
        famp[i], amp[i] = tab.read_list("ff")
    ctl.skipcmnt()
    vel_in, dens_in = ctl.read_list("ff")
    ctl.skipcmnt()
    vel_out, dens_out = ctl.read_list("ff")
    ctl.skipcmnt()
    (ifreqflag,) = ctl.read_list("i")
    ctl.skipcmnt()
    if ifreqflag == 0:
        nfreqs, freq_start, freq_stop = ctl.read_list("iff")
        if freq_start <= 0.0:
            print(" freq_start <= 0.0, which is not allowed for log-spaced frequencies. QUITTING")
            raise ValueError("freq_start <= 0.0 for log-spaced frequencies")
        if nfreqs == 1:
            dlogfreq = F(0.0)
        else:
            dlogfreq = fm.log10(freq_stop / freq_start) / F(nfreqs - 1)
        freq_out = [freq_start * fm.power(F(10.0), F(i) * dlogfreq) for i in range(nfreqs)]
    else:
        # one read statement: nfreqs and then nfreqs frequencies, possibly over several records
        first = [t for t in re.split(r"[ 	,]+", ctl.lines[ctl.pos]) if t][0]
        nfreqs = int(first)
        vals = ctl.read_list("i" + "f" * nfreqs)
        freq_out = [F(v) for v in vals[1:]]
    ctl.skipcmnt()
    (interp_type,) = ctl.read_list("i")
    ctl.skipcmnt()
    f_out, _ = trim_c(ctl.read_a(200).ljust(200))
    f_out = f_out.rstrip(" ")

    amp_in = []
    amp_mod = []
    lines = ["! Interpolating crustal amps file: " + f_amps,
             "! vel, dens for input amps = " + " " + f_(4, 2, vel_in) + " " + f_(4, 2, dens_in),
             "! vel, dens for modified amps = " + " " + f_(4, 2, vel_out) + " " + f_(4, 2, dens_out)]
    ok = interp_type in _INTERP_TEXT
    if ok:
        lines.append("!  interp_type = " + " " + i_(1, interp_type) + _INTERP_TEXT[interp_type])
        lines.append("! namps_in, namps_out = " + " " + i_(4, namps) + " " + i_(4, nfreqs))
        lines.append(" " * 11 + "f" + " " * 8 + "logf" + " " * 9 + "amp" + " " + "amp-modified")
        scale = fm.sqrt((vel_out * dens_out) / (vel_in * dens_in))
        for f in freq_out:
            a = crustal_amps_interpolate_function(f, famp, amp, interp_type)
            am = scale * a
            amp_in.append(a)
            amp_mod.append(am)
            lines.append(" " + fortran_es(f, 11, 4) + " " + fortran_es(fm.log10(f), 11, 4) + " "
                         + fortran_es(a, 11, 4) + "  " + fortran_es(am, 11, 4))
    else:
        lines.append("!  interp_type =" + " " + i_(1, interp_type) + "; not valid--QUIT")
    with open(path(f_out), "w") as fh:
        for ln in lines:
            fh.write(ln + "\n")
    if not ok:
        raise ValueError(f"interp_type = {interp_type} is not valid")
    return {"famp": famp, "amp": amp, "freq": np.array(freq_out, dtype=F),
            "amp_in": np.array(amp_in, dtype=F), "amp_modified": np.array(amp_mod, dtype=F)}
