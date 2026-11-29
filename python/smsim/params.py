"""Read an SMSIM *.params file (ports get_params).

The COMMON blocks of smsim.fi that get_params fills become fields of Params. The flag tdflag selects the
same branch as in Fortran: the time-domain window and timing lines, or the random-vibration pars files.
Tables of any size are read: Bt12Pars arrays follow nm and nr of the pars file.
"""

import copy
import warnings
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .f32math import logf
from .fortran_io import FortranStop, Records, fstop
from .util import trim_text

DATE_PARAMS_FILE_CORRECT = "02/25/21"


def _empty():
    return np.zeros(0)


class ParamsStop(FortranStop, ValueError):
    """get_params stops (STOP) after writing its message lines to the screen."""


class ParsFileMissing(FortranStop, FileNotFoundError):
    """get_params stops because a Trms4osc pars file does not exist."""


@dataclass
class Bt12Pars:
    """Boore-Thompson Trms4osc adjustment table (bt12osc.fi, one of the WNA or ENA blocks).

    Arrays are indexed [magnitude, distance] (Fortran (j, i), 0-based). c has shape (7, nm, nr).
    """

    nm: int
    nr: int
    m: np.ndarray  # magnitudes, length nm
    logr: np.ndarray  # log10 of Rps (km), length nr
    c: np.ndarray  # coefficients c1..c7
    td_rv_pga: np.ndarray
    td_rv_pgv: np.ndarray


@dataclass
class Params:
    """Everything get_params sets. Defaults are the zero-initialised Fortran COMMON values.

    A Params object is the COMMON block of one program run, and the routines that Fortran runs on COMMON change it in the
    same way. gsprd option 2 sets r_ref = 1 and option 1 sets r1_dmb_gsprd = min(rmod, 60) when spect_amp calls gsprd_freq
    (spectrum.gsprd_freq_side_effects, called by acc_ts, gm_rv and the drivers that call smsimfas). With option 2 and
    r_ref /= 1 the next const_am0_gsprd call then gives another const (a factor r_ref), so the second spectrum of a run, or a
    second run on the same object, is not the first. The drivers read a new Params for every run, so no run sees the
    changes of another. A program that calls acc_ts, gm_rv or smsimfas on one object for independent runs has to pass a
    copy() for each of them.
    """

    title: str = ""
    # /const_params/
    rho: float = 0.0
    beta: float = 0.0
    prtitn: float = 0.0
    rtp: float = 0.0
    fs: float = 0.0
    # /source_shape_params/
    numsource: int = 0
    pf_a: float = 0.0
    pd_a: float = 0.0
    pf_b: float = 0.0
    pd_b: float = 0.0
    # /stress_specification_params/ (stress itself is computed later, in spect_scale)
    istress_model: int = 0
    scoeff01: float = 0.0
    scoeff02: float = 0.0
    scoeff03: float = 0.0
    scoeff04: float = 0.0
    scoeff05: float = 0.0
    stressc: float = 0.0
    dlsdm: float = 0.0
    # /source_scale_params/ (only the members get_params sets)
    amagc: float = 0.0
    fbdfa: float = 0.0
    c1_fa: float = 0.0
    c2_fa: float = 0.0
    amagc4fa: float = 0.0
    c1_eps: float = 0.0
    c2_eps: float = 0.0
    amagc4eps: float = 0.0
    mag4eps1: float = 0.0
    # /f_ff_params/
    iflag_f_ff: int = 0
    nlines_f_ff: int = 0
    c1_log10_f_ff: float = 0.0
    c2_log10_f_ff: float = 0.0
    c3_log10_f_ff: float = 0.0
    c4_log10_f_ff: float = 0.0
    dm_f_ff: float = 0.0
    mh_f_ff: float = 0.0
    m1t_f_ff: float = 0.0
    m2t_f_ff: float = 0.0
    c0t_f_ff: float = 0.0
    c1t_f_ff: float = 0.0
    c2t_f_ff: float = 0.0
    c3t_f_ff: float = 0.0
    # /gsprd_params/ (rlow, a_s, b_s, m_s hold nsprd_segs entries; empty for gsprd options 6, 7)
    i_gsprd_option: int = 0
    r_ref: float = 0.0
    nsprd_segs: int = 0
    rlow: np.ndarray = field(default_factory=_empty)
    a_s: np.ndarray = field(default_factory=_empty)
    b_s: np.ndarray = field(default_factory=_empty)
    m_s: np.ndarray = field(default_factory=_empty)
    # /dmb_gsprd_params/
    r1_dmb_gsprd: float = 0.0
    pgsprd_r_le_r1_lf: float = 0.0
    pgsprd_r_le_r1_hf: float = 0.0
    pgsprd_r_gt_r1: float = 0.0
    ft1_dmb_gsprd: float = 0.0
    ft2_dmb_gsprd: float = 0.0
    # /stafford_gsprd_params/ (option 6 sets all five, option 7 sets the first three)
    g1_gsprd: float = 0.0
    rt_gsprd: float = 0.0
    g2_gsprd: float = 0.0
    xi_gsprd: float = 0.0
    grat_gsprd: float = 0.0
    # /q_params/
    fr1: float = 0.0
    qr1: float = 0.0
    s1: float = 0.0
    ft1: float = 0.0
    ft2: float = 0.0
    fr2: float = 0.0
    qr2: float = 0.0
    s2: float = 0.0
    c_q: float = 0.0
    # /source_dur_params/
    w_fa: float = 0.0
    w_fb: float = 0.0
    # /path_dur_params/ (rdur, dur hold nknots entries)
    nknots: int = 0
    rdur: np.ndarray = field(default_factory=_empty)
    dur: np.ndarray = field(default_factory=_empty)
    slast: float = 0.0
    # /site_amp_params/ (famp, amp hold namps entries)
    namps: int = 0
    famp: np.ndarray = field(default_factory=_empty)
    amp: np.ndarray = field(default_factory=_empty)
    # /site_dimin_params/
    fm: float = 0.0
    akappa: float = 0.0
    dkappadmag: float = 0.0
    amagkref: float = 0.0
    # /lowcut_filter__params/ (nslope = 2*norder is the value after forcing to a multiple of 4)
    fcut: float = 0.0
    nslope: int = 0
    norder: int = 0
    # /highcut_filter__params/
    itype_hcfilt: int = 0
    fhc1: float = 0.0
    fhc2: float = 0.0
    eta_hcfilt: float = 0.0
    # /rv/ inputs
    zup: float = 0.0
    eps_int: float = 0.0
    amp_cutoff: float = 0.0
    osc_crrctn: int = 0
    # /trms4osc_files/ and the tables read from them (random-vibration path only, osc_crrctn 3 to 5)
    wna_trms4osc_pars_file_name: str = ""
    ena_trms4osc_pars_file_name: str = ""
    bt12wna: "Bt12Pars | None" = None
    bt12ena: "Bt12Pars | None" = None
    # /wind_params/ (time-domain path only)
    indxwind: int = 0
    taper: float = 0.0
    eps_w: float = 0.0
    eta_w: float = 0.0
    f_tb2te: float = 0.0
    f_te_xtnd: float = 0.0
    # /tdsim_params/ (time-domain path only). seed = -999 asks for a clock-based seed.
    dur_fctr: float = 0.0
    dt: float = 0.0
    tshift: float = 0.0
    seed: float = 0.0
    nsims: int = 0
    iran_type: int = 0


def _params_copy(self):
    """An independent copy (deep, arrays included): the COMMON block for another run."""
    return copy.deepcopy(self)


Params.copy = _params_copy


def _resolve_pars_file(name, params_dir):
    """Fortran opens the name as given (relative to the current folder). Also try the folder of
    the params file, so a run does not depend on the working directory."""
    p = Path(name)
    if p.exists():
        return p
    if not p.is_absolute() and (params_dir / p).exists():
        return params_dir / p
    return None


def _read_bt12(path):
    """Read one Trms4osc pars file (the loops in get_params that fill the BT12 common blocks)."""
    rd = Records.from_file(path)
    rd.skip()
    rd.skip()
    nm, nr = rd.read_list("ii")
    rd.skip()
    m = np.zeros(nm)
    logr = np.zeros(nr)
    c = np.zeros((7, nm, nr))
    pga = np.zeros((nm, nr))
    pgv = np.zeros((nm, nr))
    for i in range(nr):  # distance is the outer loop in the file
        for j in range(nm):
            v = rd.read_list("r" * 11)
            m[j] = v[0]
            logr[i] = float(np.float32(np.log10(float(np.float32(v[1])))))  # alog10 of a REAL, stored as REAL
            c[:, j, i] = v[2:9]
            pga[j, i] = v[9]
            pgv[j, i] = v[10]
    return Bt12Pars(nm, nr, m, logr, c, pga, pgv)


def read_params(path, tdflag=True):
    """Read an SMSIM params file into a Params. Ports get_params(f_params, tdflag).

    tdflag=True reads the time-domain window and timing lines. tdflag=False skips them and, when
    osc_crrctn is 3 to 5, also loads the two Trms4osc pars files named in the params file.
    Where Fortran stops with a message (wrong file date, bad nlines_f_ff or itype_hcfilt, missing
    pars file) this raises ValueError or FileNotFoundError.
    """
    path_in = str(path)  # f_params as the caller wrote it (it appears in a message)
    path = Path(path)
    rd = Records.from_file(path)
    p = Params()

    rd.skipcmnt()
    date_in = trim_text(rd.read_a(20))  # character*20
    if date_in != DATE_PARAMS_FILE_CORRECT:
        fstop(" The program is stopping because you are using an outdated *.params file.",
              " The parameters file you specified (" + path_in + ") has the date " + date_in,
              "  The proper date is " + DATE_PARAMS_FILE_CORRECT, kind=ParamsStop)

    rd.skipcmnt()
    p.title = rd.read_a(70).rstrip()

    rd.skipcmnt()
    p.rho, p.beta, p.prtitn, p.rtp, p.fs = rd.read_list("rrrrr")

    rd.skipcmnt()
    p.numsource, p.pf_a, p.pd_a, p.pf_b, p.pd_b = rd.read_list("irrrr")

    rd.skipcmnt()
    p.istress_model, p.scoeff01, p.scoeff02, p.scoeff03, p.scoeff04, p.scoeff05 = rd.read_list(
        "irrrrr"
    )
    if p.istress_model == 1:
        p.stressc, p.dlsdm, p.amagc, p.fbdfa = p.scoeff01, p.scoeff02, p.scoeff03, p.scoeff04

    rd.skipcmnt()
    p.c1_fa, p.c2_fa, p.amagc4fa, p.c1_eps, p.c2_eps, p.amagc4eps = rd.read_list("rrrrrr")
    if p.numsource == 12:
        p.mag4eps1 = -9.9 if p.c2_eps == 0.0 else -p.c1_eps / p.c2_eps
    if 3 <= p.numsource <= 10:  # these sources do not use stress
        p.stressc = 0.0
        p.dlsdm = 0.0

    # Finite-fault factor. mh_f_ff is the magnitude where the two log10(f_ff) lines intersect.
    rd.skipcmnt()
    (p.iflag_f_ff, p.nlines_f_ff, p.c1_log10_f_ff, p.c2_log10_f_ff, p.c3_log10_f_ff,
     p.c4_log10_f_ff, p.dm_f_ff) = rd.read_list("iirrrrr")
    _f_ff_transition(p)

    rd.skipcmnt()
    (p.i_gsprd_option,) = rd.read_list("i")

    rd.skipcmnt()
    (p.r1_dmb_gsprd, p.pgsprd_r_le_r1_lf, p.pgsprd_r_le_r1_hf, p.pgsprd_r_gt_r1,
     p.ft1_dmb_gsprd, p.ft2_dmb_gsprd) = rd.read_list("rrrrrr")

    rd.skipcmnt()
    (p.r_ref,) = rd.read_list("r")
    (p.nsprd_segs,) = rd.read_list("i")
    if p.i_gsprd_option == 6:
        p.g1_gsprd, p.rt_gsprd, p.g2_gsprd, p.grat_gsprd = rd.read_list("rrrr")
        f32 = np.float32  # xi_gsprd is REAL: (g2 - g1)*alog(2.0)/alog(grat), alog(2.0) folded by the compiler, alog(grat) from the C runtime
        with np.errstate(all="ignore"):
            p.xi_gsprd = float((f32(p.g2_gsprd) - f32(p.g1_gsprd)) * f32(np.log(2.0)) / logf(f32(p.grat_gsprd)))
    elif p.i_gsprd_option == 7:
        p.g1_gsprd, p.rt_gsprd, p.g2_gsprd = rd.read_list("rrr")
    else:
        seg = [rd.read_list("rrrr") for _ in range(p.nsprd_segs)]
        p.rlow, p.a_s, p.b_s, p.m_s = (np.array(col, dtype=float) for col in zip(*seg)) if seg else (
            _empty(), _empty(), _empty(), _empty())

    rd.skipcmnt()
    (p.fr1, p.qr1, p.s1, p.ft1, p.ft2, p.fr2, p.qr2, p.s2, p.c_q) = rd.read_list("r" * 9)

    rd.skipcmnt()
    p.w_fa, p.w_fb = rd.read_list("rr")

    rd.skipcmnt()
    (p.nknots,) = rd.read_list("i")
    knots = [rd.read_list("rr") for _ in range(p.nknots)]
    p.rdur, p.dur = (np.array(col, dtype=float) for col in zip(*knots)) if knots else (_empty(), _empty())
    (p.slast,) = rd.read_list("r")

    rd.skipcmnt()
    (p.namps,) = rd.read_list("i")
    amps = [rd.read_list("rr") for _ in range(p.namps)]
    p.famp, p.amp = (np.array(col, dtype=float) for col in zip(*amps)) if amps else (_empty(), _empty())

    rd.skipcmnt()
    p.fm, p.akappa, p.dkappadmag, p.amagkref = rd.read_list("rrrr")

    # Low-cut filter: nslope is forced to 4, 8, 12, ... (acausal filter, two passes of order nslope/2).
    rd.skipcmnt()
    fcut, nslope_in = rd.read_list("ri")
    p.fcut = fcut
    if nslope_in < 4:
        p.nslope = 4
        print(" !!! nslope < 4; resetting it to 4")
        warnings.warn("nslope < 4; resetting it to 4")
    else:
        p.nslope = 4 * int(float(nslope_in) / 4.0)
        if p.nslope != nslope_in:
            print(" !!! nslope not 4, 8, 12, etc; resetting to " + " " + str(p.nslope).rjust(2))
            warnings.warn(f"nslope not 4, 8, 12, etc; resetting to {p.nslope}")
    p.norder = p.nslope // 2

    rd.skipcmnt()
    p.itype_hcfilt, p.fhc1, p.fhc2, p.eta_hcfilt = rd.read_list("irrr")
    if p.itype_hcfilt not in (0, 1, 2):
        fstop(" ERROR: itype_hcfilt /= 0, 1, or 2; QUITTING!!", kind=ParamsStop)

    rd.skipcmnt()
    p.zup, p.eps_int, p.amp_cutoff, p.osc_crrctn = rd.read_list("rrri")

    # Names of the Trms4osc pars files: character*200, read with '(a)' and trimmed.
    rd.skipcmnt()
    p.wna_trms4osc_pars_file_name = trim_text(rd.read_a(200))
    rd.skipcmnt()
    p.ena_trms4osc_pars_file_name = trim_text(rd.read_a(200))

    if not tdflag and 3 <= p.osc_crrctn <= 5:
        for which in ("wna", "ena"):
            name = getattr(p, f"{which}_trms4osc_pars_file_name")
            f = _resolve_pars_file(name, path.parent)
            if f is None:
                fstop(" ******* " + which.upper() + " Trms4Osc Coefficient file " + name
                      + " DOES NOT EXIST, QUIT!!!!!!!", kind=ParsFileMissing)
            setattr(p, f"bt12{which}", _read_bt12(f))

    if tdflag:
        rd.skipcmnt()
        p.indxwind, p.taper, p.eps_w, p.eta_w, p.f_tb2te, p.f_te_xtnd = rd.read_list("irrrrr")
        rd.skipcmnt()
        p.dur_fctr, p.dt, p.tshift, p.seed, p.nsims, p.iran_type = rd.read_list("rrrrii")

    return p


def _f_ff_transition(p):
    """Set mh_f_ff and the transition coefficients that follow from nlines_f_ff.

    Evaluated in float32 in the order of the Fortran statements: c3t_f_ff is a difference of nearly
    equal terms (about 5e-9 in float32), so its printed value depends on the rounding of each step.
    """
    f = np.float32
    c1, c2, c3, c4, dm = (f(x) for x in (
        p.c1_log10_f_ff, p.c2_log10_f_ff, p.c3_log10_f_ff, p.c4_log10_f_ff, p.dm_f_ff))
    n = p.nlines_f_ff
    with np.errstate(all="ignore"):  # keep IEEE inf/nan as in Fortran
        if n == 0:
            p.mh_f_ff = 0.0  # no f_ff
        elif n == 1:
            p.mh_f_ff = float(f(99.9))
        elif n in (2, 3, 999):
            mh = (c1 - c3) / (c4 - c2)
            p.mh_f_ff = float(mh)
            if n == 3:
                # Cubic transition over magnitude range dm centred on mh_f_ff.
                half = f(0.5)
                m1t = mh - half * dm
                m2t = mh + half * dm
                c1mod = c1 + c2 * m1t
                c3mod = c3 + c4 * m2t
                delta_a = c3mod - c1mod
                delta_b = c4 - c2
                two = f(2.0)
                dm2 = dm * dm  # dm_f_ff**2.0
                p.m1t_f_ff, p.m2t_f_ff = float(m1t), float(m2t)
                p.c0t_f_ff = float(c1mod)
                p.c1t_f_ff = float(c2)
                p.c2t_f_ff = float(two * delta_a / dm2 - half * (f(3.0) * c2 + c4) / dm)
                p.c3t_f_ff = float(half * (delta_b - two * (delta_a / dm - c2)) / dm2)
            elif n == 999:
                p.m1t_f_ff = float(dm)  # actually hrat for this case (see rmod_calc)
        elif n == 1000:
            p.mh_f_ff = float(dm)
        else:
            fstop(" nlines_f_ff = " + " " + str(n).rjust(4) + " " + "is not a valid entry; QUITTING!!!", kind=ParamsStop)
