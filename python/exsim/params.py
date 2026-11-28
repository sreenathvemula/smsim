"""Parameters of EXSIM_DMB: the params file, its echo and the amplification files.

Ports getInputParameters, getAmps and writePar of exsim_dmb.for (EXSIM_DMB 2024-09-25, params file
version 08/16/24). EXSIM's getInputParameters is not the one in reff.for: it also reads the
SMSIM-style block (rho, spreading, Q, path duration, kappa, low-cut filter, window, time padding, seed),
the source block (hypocentre, rise time, pulsing, slip weights, analytical pulse), the amplification
file names, the averaging flags, the output block and the site list, and it creates random slip weights.

Public API
    read_params(path, base_dir=None, read_amps=True) -> Params
        Read the params file path. Files named inside it (the slip weight file, the crustal and site
        amplification files) are opened relative to base_dir, or to the working directory when
        base_dir is None, as the Fortran program opens them. With read_amps the contents of the two
        amplification files are read too (the main program calls getAmps right after
        getInputParameters).
        Stops of the Fortran program (wrong version, illegal islipweight, missing amplification file) print the Fortran message and raise smsim.fortran_io.FortranValueError. A
        slip weight file or site list that ends early raises EOFError, where Fortran gives a run time
        error.
        A slip weight file that does not exist is created empty, as the Fortran open with status='unknown'
        does, and the read then raises EOFError. With read_amps=False the amplification files are not read:
        run_exsim reads them (get_amps) after its first screen line, where the main program calls getAmps.
        iseed is INTEGER: a seed of 2147483647 or more gives -2147483648, as the 32-bit conversion and negation do.
    get_amps(p, base_dir=None) -> None
        Fill p.n_crustal_amps, p.freq_crustal_amps, p.amp_crustal_amps and the site-amplification
        equivalents from the files named in p. Ports getAmps.
    write_params(fh, p, iseed=None) -> None
        Write to the open text file fh what writePar writes to the "_parameters.out" file. iseed
        defaults to p.iseed, the generator state when read_params returned. The Fortran program
        prints the current iseed, which differs once ran1 has been called again.
    Params
        Dataclass with the Fortran names (case as in the source). REAL values are numpy.float32
        scalars, INTEGER values are int, LOGICAL values are bool, arrays are numpy float32.
        Fields set by read_params, in the order of the file:
          title, rho, beta, prtitn, rtp, fs, r_ref, nsprd_segs, rlow, a_s, b_s, m_s (arrays of
          length nsprd_segs), fr1, qr1, s1q, ft1, ft2, fr2, qr2, s2q, c_q, qt1, stq, ndur_hinges,
          rpathdur, pathdur (arrays), durslope, fmax, akappa_0, dkappadmag, amagkref, akappa, flocut,
          nslope, iwind, taper, eps_w, eta_w, f_tb2te, f_te_xtnd, tpadl, tpadt, dt, seed (REAL as
          read), iseed, nsims, amag, stress, FaultLat, FaultLon, FaultStrike, FaultDip, h,
          fault_type, FaultLength, FaultWidth, dl, dw, stress_ref, nl, nw, nsubs, specify_length,
          specify_width, vrup_beta, hyp_loc_fl, hyp_loc_fw, n_hypocenters, RandomHypocenters, i0_in,
          j0_in, i_rise_time, iDynamicFlag, pulsingPercent, iflagscalefactor, islipweight,
          f_slip_weights, slipWeights (array nl x nw, index [i-1, j-1]), iPapaFlag, PapaGama, PapaNu,
          PapaT0, PapaPeak, f_crustal_amps, f_site_amps, iflagfas_avg, iflagpsa_avg_over_sims,
          iflagpsa_avg_over_hypos, write_site_files, f_stem, damp, nfreq, freq1, freq2, nfout,
          freq_out (array of length nfout), isitecoordflag, move_site, isitecoordflag_reset,
          numberOfSites, siteLocation (array numberOfSites x 2, after the move of the sites),
          n_crustal_amps, freq_crustal_amps, amp_crustal_amps, n_site_amps, freq_site_amps,
          amp_site_amps.
        Fields that the Fortran main program keeps in COMMON and sets itself: pi and twopi (REAL
        4*atan(1) and its double), c4taper, fc4taper (set by computeStochasticWave, default 0.0),
        totalMoment (set by the caller, default 0.0).
        rng: smsim.rng.Rng at the state after the read. The Fortran COMMON variable iseed is
        rng.idum. Random slip weights (islipweight = 1) are the first draws from it, so the main
        program must continue with p.rng, not start a new Rng.

Conventions. Subfault numbers i, j and hypocentre numbers i0, j0 are 1-based, as in the output files;
arrays are 0-based (slipWeights[i-1, j-1]). The sites listed after the move for isitecoordflag 2 and
move_site are in kilometres north and east, and isitecoordflag is then 3 (isitecoordflag_reset True).
All arithmetic follows the order of the Fortran in single precision.

Array sizes follow the input: the Fortran limits (10 spreading segments, 6 path-duration hinges, 10 output
frequencies, 3000 sites, 500 amplification frequencies and 500 response frequencies) do not exist here, and the
stop for nfreq above 500 is removed with them. Character strings are not cut to the Fortran lengths (title 60,
fault_type 10, slip weight file 80, amplification files 30, f_stem 120, site line 200): they keep their full length, with
leading and trailing blanks removed as trim_c does.
"""

import os
from dataclasses import dataclass, field

import numpy as np

from smsim.fortran_io import (Records, es_, f_, fstop, i_, ld_line, FortranValueError)
from smsim.rng import Rng
from smsim.util import trim_c, upstr

from . import _f32 as fm
from .output import site_w

F = np.float32

VERSION_CTL = "08/16/24"


@dataclass
class Params:
    """Everything getInputParameters and getAmps return, with the names of the Fortran source."""

    title: str = ""
    rho: F = F(0)
    beta: F = F(0)
    prtitn: F = F(0)
    rtp: F = F(0)
    fs: F = F(0)
    r_ref: F = F(0)
    nsprd_segs: int = 0
    rlow: np.ndarray = None
    a_s: np.ndarray = None
    b_s: np.ndarray = None
    m_s: np.ndarray = None
    fr1: F = F(0)
    qr1: F = F(0)
    s1q: F = F(0)
    ft1: F = F(0)
    ft2: F = F(0)
    fr2: F = F(0)
    qr2: F = F(0)
    s2q: F = F(0)
    c_q: F = F(0)
    qt1: F = F(0)
    stq: F = F(0)
    ndur_hinges: int = 0
    rpathdur: np.ndarray = None
    pathdur: np.ndarray = None
    durslope: F = F(0)
    fmax: F = F(0)
    akappa_0: F = F(0)
    dkappadmag: F = F(0)
    amagkref: F = F(0)
    akappa: F = F(0)
    flocut: F = F(0)
    nslope: int = 0
    iwind: int = 0
    taper: F = F(0)
    eps_w: F = F(0)
    eta_w: F = F(0)
    f_tb2te: F = F(0)
    f_te_xtnd: F = F(0)
    tpadl: F = F(0)
    tpadt: F = F(0)
    dt: F = F(0)
    seed: F = F(0)
    iseed: int = 0
    nsims: int = 0
    amag: F = F(0)
    stress: F = F(0)
    FaultLat: F = F(0)
    FaultLon: F = F(0)
    FaultStrike: F = F(0)
    FaultDip: F = F(0)
    h: F = F(0)
    fault_type: str = ""
    FaultLength: F = F(0)
    FaultWidth: F = F(0)
    dl: F = F(0)
    dw: F = F(0)
    stress_ref: F = F(0)
    nl: int = 0
    nw: int = 0
    nsubs: int = 0
    specify_length: bool = True
    specify_width: bool = True
    vrup_beta: F = F(0)
    hyp_loc_fl: F = F(0)
    hyp_loc_fw: F = F(0)
    n_hypocenters: int = 0
    RandomHypocenters: bool = False
    i0_in: int = 0
    j0_in: int = 0
    i_rise_time: int = 0
    iDynamicFlag: int = 0
    pulsingPercent: F = F(0)
    iflagscalefactor: int = 0
    islipweight: int = 0
    f_slip_weights: str = ""
    slipWeights: np.ndarray = None
    iPapaFlag: int = 0
    PapaGama: F = F(0)
    PapaNu: F = F(0)
    PapaT0: F = F(0)
    PapaPeak: F = F(0)
    f_crustal_amps: str = ""
    f_site_amps: str = ""
    iflagfas_avg: int = 0
    iflagpsa_avg_over_sims: int = 0
    iflagpsa_avg_over_hypos: int = 0
    write_site_files: bool = False
    f_stem: str = ""
    damp: F = F(0)
    nfreq: int = 0
    freq1: F = F(0)
    freq2: F = F(0)
    nfout: int = 0
    freq_out: np.ndarray = None
    isitecoordflag: int = 0
    move_site: bool = False
    isitecoordflag_reset: bool = False
    numberOfSites: int = 0
    siteLocation: np.ndarray = None
    n_crustal_amps: int = 0
    freq_crustal_amps: np.ndarray = None
    amp_crustal_amps: np.ndarray = None
    n_site_amps: int = 0
    freq_site_amps: np.ndarray = None
    amp_site_amps: np.ndarray = None
    # COMMON block values that the main program sets
    pi: F = field(default_factory=lambda: fm.pi())
    twopi: F = field(default_factory=lambda: F(2.0) * fm.pi())
    c4taper: F = F(0)
    fc4taper: F = F(0)
    totalMoment: F = F(0)
    rng: Rng = None
    iseed_read: int = 0  # iseed as set from the params seed, before any random slip weights


# Wells and Coppersmith (1994) regressions, log10 of length and width in km against magnitude, by fault type
_WC_LENGTH = {"S": (-2.57, 0.62), "R": (-2.42, 0.58), "N": (-1.88, 0.50)}
_WC_LENGTH_OTHER = (-2.44, 0.59)
_WC_WIDTH = {"S": (-0.76, 0.27), "R": (-1.61, 0.41), "N": (-1.14, 0.35)}
_WC_WIDTH_OTHER = (-1.01, 0.32)


def _wc(table, other, ftype, amag):
    a, b = table.get(ftype, other)
    return fm.power(F(10.0), F(a) + F(b) * amag)  # 10.0**(a+b*amag), REAL exponent


def _path(name, base_dir):
    return name if base_dir is None else os.path.join(base_dir, name)


def _str(rec):
    """read(nu,'(a)') into a character variable, then trim_c: leading and trailing blanks and tabs removed.

    Fortran cuts the line to the length of its variable (version 30, title 60, fault_type 10, files 30 and 80, f_stem 120).
    Here the whole line is kept, because a cut would change a file name.
    """
    line = rec.read_a(10 ** 9)
    s, nc = trim_c(line.ljust(max(len(line), 1)))
    return s[:nc]


def create_random_weight(rng, nl, nw):
    """Random slip weights, an (nl, nw) float32 array. Ports createRandomWeight.

    Draws ran1 for i = 1..nl (outer) and j = 1..nw (inner); a draw of 0 becomes 0.001.
    """
    sw = np.zeros((nl, nw), dtype=F)
    for i in range(nl):
        for j in range(nw):
            v = rng.ran1()
            sw[i, j] = F(0.001) if v <= 0.0 else v
    return sw


def read_params(path, base_dir=None, read_amps=True):
    """Read an EXSIM_DMB params file and return Params. Ports getInputParameters (and getAmps if read_amps)."""
    rec = Records.from_file(path)
    p = Params()
    pi = fm.pi()
    d2r = pi / F(180.0)

    rec.skipcmnt()
    version_in = _str(rec)
    if VERSION_CTL != version_in:
        print()
        print("  STOPPING because the parameter file has the wrong version number.")
        print("  It is likely that some parameters and/or the order in which they")
        print("  are read have changed.  Please change your file to match the current")
        print("  parameter file.")
        raise FortranValueError("wrong version number")

    # SMSIM-style parameters
    rec.skipcmnt()
    p.title = _str(rec)
    rec.skipcmnt()
    p.rho, p.beta, p.prtitn, p.rtp, p.fs = (F(v) for v in rec.read_list("fffff"))
    rec.skipcmnt()
    (p.r_ref,) = (F(v) for v in rec.read_list("f"))
    (p.nsprd_segs,) = rec.read_list("i")
    rows = [rec.read_list("ffff") for _ in range(p.nsprd_segs)]
    p.rlow, p.a_s, p.b_s, p.m_s = (np.array([r[k] for r in rows], dtype=F) for k in range(4))
    rec.skipcmnt()
    (p.fr1, p.qr1, p.s1q, p.ft1, p.ft2, p.fr2, p.qr2, p.s2q, p.c_q) = (F(v) for v in rec.read_list("f" * 9))
    p.qt1 = p.qr1 * fm.power(p.ft1 / p.fr1, p.s1q)
    qt2 = p.qr2 * fm.power(p.ft2 / p.fr2, p.s2q)
    p.stq = F(0.0)
    if p.ft1 != p.ft2:
        p.stq = fm.log10(qt2 / p.qt1) / fm.log10(p.ft2 / p.ft1)
    rec.skipcmnt()
    (p.ndur_hinges,) = rec.read_list("i")
    rows = [rec.read_list("ff") for _ in range(p.ndur_hinges)]
    p.rpathdur = np.array([r[0] for r in rows], dtype=F)
    p.pathdur = np.array([r[1] for r in rows], dtype=F)
    (p.durslope,) = (F(v) for v in rec.read_list("f"))
    rec.skipcmnt()
    p.fmax, p.akappa_0, p.dkappadmag, p.amagkref = (F(v) for v in rec.read_list("ffff"))
    rec.skipcmnt()
    flocut, p.nslope = rec.read_list("fi")
    p.flocut = F(flocut)
    rec.skipcmnt()
    v = rec.read_list("ifffff")
    p.iwind = v[0]
    p.taper, p.eps_w, p.eta_w, p.f_tb2te, p.f_te_xtnd = (F(x) for x in v[1:])
    rec.skipcmnt()
    v = rec.read_list("ffffi")
    p.tpadl, p.tpadt, p.dt, p.seed = (F(x) for x in v[:4])
    p.nsims = v[4]
    p.iseed = fm.wrap32(-fm.fint(abs(p.seed)))
    p.iseed_read = p.iseed
    p.rng = Rng(p.iseed)

    # EXSIM-specific parameters
    rec.skipcmnt()
    p.amag, p.stress = (F(v) for v in rec.read_list("ff"))
    if p.akappa_0 != 0.0:
        p.akappa = p.akappa_0 + p.dkappadmag * (p.amag - p.amagkref)
    else:
        p.akappa = F(0.0)

    rec.skipcmnt()
    p.FaultLat, p.FaultLon = (F(v) for v in rec.read_list("ff"))
    rec.skipcmnt()
    p.FaultStrike, p.FaultDip, p.h = (F(v) for v in rec.read_list("fff"))
    rec.skipcmnt()
    ft = _str(rec)
    p.fault_type = upstr(ft[:1]) + ft[1:]  # call upstr(fault_type(1:1))
    rec.skipcmnt()
    p.FaultLength, p.FaultWidth, p.dl, p.dw, p.stress_ref = (F(v) for v in rec.read_list("fffff"))

    stress_factor = fm.power(p.stress_ref / p.stress, F(1.0) / F(3.0))
    p.specify_length = True
    p.specify_width = True
    ftype = p.fault_type[:1]
    if p.FaultLength == 0.0:
        p.specify_length = False
        p.FaultLength = stress_factor * _wc(_WC_LENGTH, _WC_LENGTH_OTHER, ftype, p.amag)
    if p.FaultWidth == 0.0:
        p.specify_width = False
        p.FaultWidth = stress_factor * _wc(_WC_WIDTH, _WC_WIDTH_OTHER, ftype, p.amag)

    with np.errstate(all="ignore"):
        p.nl = max(fm.fint(p.FaultLength / p.dl), 1)
        p.nw = max(fm.fint(p.FaultWidth / p.dw), 1)
        p.nsubs = p.nl * p.nw
        p.dl = p.FaultLength / F(p.nl)  # nl and nw are integers, so dl and dw change
        p.dw = p.FaultWidth / F(p.nw)

    rec.skipcmnt()
    (p.vrup_beta,) = (F(v) for v in rec.read_list("f"))
    rec.skipcmnt()
    v = rec.read_list("ffi")
    p.hyp_loc_fl, p.hyp_loc_fw = F(v[0]), F(v[1])
    p.n_hypocenters = v[2]
    with np.errstate(all="ignore"):
        if p.nl == 1 and p.nw == 1:
            p.i0_in, p.j0_in = 1, 1
            p.n_hypocenters = 1
            p.RandomHypocenters = False
        elif p.n_hypocenters > 0:
            p.i0_in = fm.fint(p.hyp_loc_fl / p.dl) + 1  # position to subfault index
            p.j0_in = fm.fint(p.hyp_loc_fw / p.dw) + 1
            p.n_hypocenters = 1
            p.RandomHypocenters = False
        else:
            p.i0_in, p.j0_in = 0, 0
            p.RandomHypocenters = True
            p.n_hypocenters = abs(p.n_hypocenters)

    rec.skipcmnt()
    (p.i_rise_time,) = rec.read_list("i")
    rec.skipcmnt()
    v = rec.read_list("if")
    p.iDynamicFlag, p.pulsingPercent = v[0], F(v[1])
    rec.skipcmnt()
    (p.iflagscalefactor,) = rec.read_list("i")
    rec.skipcmnt()
    (p.islipweight,) = rec.read_list("i")
    rec.skipcmnt()
    p.f_slip_weights = _str(rec)

    if p.islipweight == -1:
        p.slipWeights = np.ones((p.nl, p.nw), dtype=F)
    elif p.islipweight == 0:
        # read(nu,*)((slipWeights(i,j), i=1,nl), j=1,nw): i varies fastest
        slip_path = _path(p.f_slip_weights, base_dir)
        if not os.path.exists(slip_path):  # open(status='unknown') creates a missing file, and the read then fails
            open(slip_path, "w").close()
        srec = Records.from_file(slip_path)
        vals = srec.read_list("f" * (p.nl * p.nw))
        p.slipWeights = np.array(vals, dtype=F).reshape((p.nw, p.nl)).T.copy()
    elif p.islipweight == 1:
        p.slipWeights = create_random_weight(p.rng, p.nl, p.nw)
        p.iseed = p.rng.idum
    else:
        print(ld_line(" islipweight = ", p.islipweight))
        print(ld_line("NOT A LEGAL VALUE; STOPPING"))
        raise FortranValueError("islipweight not a legal value")

    rec.skipcmnt()
    v = rec.read_list("iffff")
    p.iPapaFlag = v[0]
    p.PapaGama, p.PapaNu, p.PapaT0, p.PapaPeak = (F(x) for x in v[1:])

    # path and site
    rec.skipcmnt()
    p.f_crustal_amps = _str(rec)
    if not os.path.exists(_path(p.f_crustal_amps, base_dir)):
        print(ld_line(" file " + p.f_crustal_amps + " does not exist; QUITTING!!!"))
        raise FortranValueError("crustal amplification file does not exist")
    rec.skipcmnt()
    p.f_site_amps = _str(rec)
    if not os.path.exists(_path(p.f_site_amps, base_dir)):
        print(ld_line(" file " + p.f_site_amps + " does not exist; QUITTING!!!"))
        raise FortranValueError("site amplification file does not exist")

    # averages
    rec.skipcmnt()
    (p.iflagfas_avg,) = rec.read_list("i")
    rec.skipcmnt()
    (p.iflagpsa_avg_over_sims,) = rec.read_list("i")
    rec.skipcmnt()
    (p.iflagpsa_avg_over_hypos,) = rec.read_list("i")

    # output
    rec.skipcmnt()
    buf_in = upstr(rec.read_a(10).ljust(10))
    buf_in, _ = trim_c(buf_in)
    p.write_site_files = buf_in[:1] == "Y"
    rec.skipcmnt()
    p.f_stem = _str(rec)
    rec.skipcmnt()
    (p.damp,) = (F(v) for v in rec.read_list("f"))
    rec.skipcmnt()
    v = rec.read_list("iff")
    p.nfreq, p.freq1, p.freq2 = v[0], F(v[1]), F(v[2])
    rec.skipcmnt()
    (p.nfout,) = rec.read_list("i")
    rec.skipcmnt()
    p.freq_out = np.array([F(x) for x in rec.read_list("f" * p.nfout)], dtype=F)

    # sites
    rec.skipcmnt()
    (p.isitecoordflag,) = rec.read_list("i")
    rec.skipcmnt()
    buf_in = upstr(rec.read_a(10).ljust(10))
    buf_in, _ = trim_c(buf_in)
    p.move_site = buf_in[:1] == "Y"
    if p.move_site and p.FaultStrike != 0.0:
        print(" Inside getInputParameters:")
        print("   move_site, FaultStrike = ")
        print(ld_line(p.move_site, p.FaultStrike))
        p.move_site = False
        print(ld_line(" WARNING: Cannot request move site if the fault strike /= 0.0; "
                      "resetting move site to ", p.move_site))
    rec.skipcmnt()
    sites = []
    while True:
        buf, nc = trim_c(rec.read_a(10 ** 9))
        buf = upstr(buf)
        if buf[:4] == "STOP":
            break
        sites.append([F(x) for x in Records(buf[:nc]).read_list("ff")])
    p.numberOfSites = len(sites)
    p.siteLocation = np.array(sites, dtype=F).reshape((p.numberOfSites, 2))

    flag_in = p.isitecoordflag
    for i in range(p.numberOfSites):
        loc = p.siteLocation[i]
        if p.move_site and flag_in == 1:
            pass  # Fortran: "eventually might do something with this case"
        elif p.move_site and flag_in == 2:
            p.isitecoordflag = 3
            p.isitecoordflag_reset = True
            r, az = loc[0], loc[1]
            xn = r * fm.cos(d2r * az)
            xe = r * fm.sin(d2r * az)
            loc[0] = p.FaultLength / F(2.0) + xn
            loc[1] = xe
        elif p.move_site and flag_in == 3:
            if loc[0] == 0.0:  # move to the midpoint of the upper edge
                loc[0] = p.FaultLength / F(2.0)
            if loc[1] == 0.0:  # move to the far end
                loc[0] = p.FaultLength + loc[0]

    if read_amps:
        get_amps(p, base_dir)
    return p


def get_amps(p, base_dir=None):
    """Read the crustal and site amplification files named in p into p. Ports getAmps.

    Each file holds the number of frequencies, then one line per frequency with the frequency and the
    amplification. The rest of each line is ignored.
    """
    for name, nattr, fattr, aattr in (
            (p.f_crustal_amps, "n_crustal_amps", "freq_crustal_amps", "amp_crustal_amps"),
            (p.f_site_amps, "n_site_amps", "freq_site_amps", "amp_site_amps")):
        arec = Records.from_file(_path(name, base_dir))
        (n,) = arec.read_list("i")
        rows = [arec.read_list("ff") for _ in range(n)]
        setattr(p, nattr, n)
        setattr(p, fattr, np.array([r[0] for r in rows], dtype=F))
        setattr(p, aattr, np.array([r[1] for r in rows], dtype=F))


_DASH = "-----------------------------------------------"


def write_params(fh, p, iseed=None):
    """Write the modeling parameters to fh in the layout of writePar. Ports writePar."""
    if iseed is None:
        iseed = p.iseed

    def w(text=""):
        fh.write(text + "\n")

    ft1 = p.fault_type[:1] or " "
    w("         modeling parameters     ")
    w("Fault Strike              = " + f_(8, 2, p.FaultStrike))
    w("Fault dip                 = " + f_(8, 2, p.FaultDip))
    w("Fault depth to upper edge = " + f_(8, 2, p.h))
    if not p.specify_length:
        w(" Fault length from Wells and Coppersmith for fault type " + ft1
          + ", using a reference stress of " + " " + f_(6, 1, p.stress_ref))
    w("Fault Length              = " + f_(9, 3, p.FaultLength))
    if not p.specify_width:
        w(" Fault width from Wells and Coppersmith for fault type " + ft1
          + ", using a reference stress of " + " " + f_(6, 1, p.stress_ref))
    w("Fault Width               = " + f_(9, 3, p.FaultWidth))
    w("ratio of rupture to s-wave velocity = " + f_(8, 2, p.vrup_beta))
    w("FaultLat                  = " + f_(8, 2, p.FaultLat))
    w("FaultLon                  = " + f_(8, 2, p.FaultLon))
    w("No.of subs along strike   = " + i_(8, p.nl))
    w("No.of subs along dip      = " + i_(8, p.nw))
    w("subfault length           = " + f_(8, 2, p.dl))
    w("subfault width            = " + f_(8, 2, p.dw))
    w("i_rise_time (1=orig,2=1/f0) = " + i_(2, p.i_rise_time))
    w("iseed, nsims = " + " " + i_(11, iseed) + " " + i_(4, p.nsims))
    w(_DASH)
    w("input hypocenter at position    = " + " " + es_(10, 3, p.hyp_loc_fl) + " " + es_(10, 3, p.hyp_loc_fw))
    w("input hypocenter at subfault    = " + i_(4, p.i0_in) + i_(4, p.j0_in))
    w("n_hypocenters    = " + i_(4, p.n_hypocenters))
    w("Mag.                      = " + f_(8, 2, p.amag))
    w(_DASH)
    w("dt (sec)                  = " + f_(8, 4, p.dt))
    w("beta (km/s)               = " + f_(8, 2, p.beta))
    w("density (rho), gr/cm3     = " + f_(8, 2, p.rho))
    w("prtitn                    = " + f_(8, 2, p.prtitn))
    w("rtp                       = " + f_(8, 2, p.rtp))
    w("fs                        = " + f_(8, 2, p.fs))
    w("pulsing Percentage        = " + f_(8, 2, p.pulsingPercent))
    w("iflagscalefactor (1=vel^2; 2=acc^2;  3=asymptotic acc^2 (dmb)) = " + i_(1, p.iflagscalefactor))
    w("flocut, nslope            = " + " " + f_(6, 3, p.flocut) + " " + i_(2, p.nslope))
    w("iflagfas_avg              = " + i_(1, p.iflagfas_avg))
    w("iflagpsa_avg_over_hypos   = " + i_(1, p.iflagpsa_avg_over_hypos))
    w("iflagpsa_avg_over_sims   = " + i_(1, p.iflagpsa_avg_over_sims))
    w("stress parameter (bars)   = " + f_(8, 2, p.stress))
    w("fmax                      = " + f_(8, 2, p.fmax))
    w("kappa                     = " + f_(8, 4, p.akappa))
    w(_DASH)
    w("         Corner Frequency    ")
    if p.iDynamicFlag == 1:
        w("Dynamic Corner Frequency Flag is  ON = " + i_(4, p.iDynamicFlag))
    else:
        w("Dynamic Corner Frequency Flag is  OFF = " + i_(4, p.iDynamicFlag))
        w("Corner Frequency is static")
    w(_DASH)
    w(" fr1, qr1, s1q, ft1, ft2, fr2, qr2, s2q, c_q, qt1, stq  = ")
    w(ld_line(p.fr1, p.qr1, p.s1q, p.ft1, p.ft2, p.fr2, p.qr2, p.s2q, p.c_q, p.qt1, p.stq))
    w(" Path duration: ndur_hinges, rpathdur, pathdur, durslope: ")
    w(" " + i_(2, p.ndur_hinges))
    for i in range(p.ndur_hinges):
        w(" " + f_(5, 1, p.rpathdur[i]) + " " + f_(6, 2, p.pathdur[i]))
    w(" " + f_(6, 3, p.durslope))
    w(" gspread: i, nsprd_segs, r_ref, rlow, a_s, b_s, m_s")
    for i in range(p.nsprd_segs):
        w(ld_line(i + 1, p.nsprd_segs, p.r_ref, p.rlow[i], p.a_s[i], p.b_s[i], p.m_s[i]))
    w(_DASH)
    if p.iwind == 0:
        w("window applied               = tapered boxcar")
    if p.iwind == 1:
        w("window applied               = Saragoni-Hart")
    w(_DASH)
    w(" Crustal amps from file " + p.f_crustal_amps)
    w("    freq     amp")
    for i in range(p.n_crustal_amps):
        w(" " + f_(7, 3, p.freq_crustal_amps[i]) + " " + f_(7, 3, p.amp_crustal_amps[i]))
    w(_DASH)
    w(" site amps from file " + p.f_site_amps)
    w("    freq     amp")
    for i in range(p.n_site_amps):
        w(" " + f_(7, 3, p.freq_site_amps[i]) + " " + f_(7, 3, p.amp_site_amps[i]))
    w(_DASH)
    w(_DASH)
    w("         Analytical Pulse parameters     ")
    w(_DASH)
    if p.iPapaFlag == 1:
        w("Analytical Flag is  ON   = " + i_(4, p.iPapaFlag))
        w("Analytical Gama          = " + f_(8, 3, p.PapaGama))
        w("Analytical Nu            = " + f_(8, 3, p.PapaNu))
        w("Analytical T0            = " + f_(8, 3, p.PapaT0))
        w("Analytical Peak          = " + f_(8, 3, p.PapaPeak))
    else:
        w("Analytical Flag is  OFF   =  " + i_(4, p.iPapaFlag))
    w()
    w("tpadl, tpadt, dt(sec)                     :" + " " + f_(9, 3, p.tpadl) + " " + f_(9, 3, p.tpadt)
      + " " + f_(9, 3, p.dt))
    for i in range(p.numberOfSites):
        w("For site" + " " + i_(site_w(3, i + 1), i + 1) + " " + "siteLocation coordinates 1&2 = " + " "
          + f_(8, 2, p.siteLocation[i, 0]) + " " + f_(8, 2, p.siteLocation[i, 1]))
    if p.move_site:
        w("Site may have been moved to midpoint or end of surface projection of upper edge of fault")
