"""spect_amp in REAL (float32) arithmetic, in the order of the Fortran statements, for one frequency or an array.

The random-vibration code integrates A(f)^2 w^i with an adaptive Runge-Kutta rule (odeint), whose step sizes depend on
the last bits of the integrand, and the time-domain code multiplies the FFT of the noise by A(f), so Fortran and Python
agree to the last bit only if the spectrum is built from the same float32 operations and the same C-runtime library
functions. A float64 evaluation rounded to float32 at the end differs by a few float32 ulp, which gave other step sequences
and series that differed from Fortran by 1e-6 of their peak. This module evaluates the factors (buttrlcf, high_cut_filter,
spect_shape, crustal_amp_factor, dimin with q and kappa_f, gsprd_freq, harmoscf, or the complex poles and zeros of the
Wood-Anderson and WWSSN-SP instruments) with np.float32 operands, one rounding per Fortran operation.

Public API
    Spect32(run)           callable object: Spect32(run)(f) -> np.float32 spectral amplitude (spect_amp) for one frequency
    Spect32.vec(f)         the same on an array of frequencies (float32 array, every element equal to the scalar result)
    Spect32.factors(f)     the factors spect_amp multiplies, as a dict of np.float32 (for tests and traces)
    Spect32.supported(run) True if every branch of the run is one the Fortran evaluates (valid numsource, itype_hcfilt and
                           i_gsprd_option); the other runs stop in Fortran with a message, which the float64 functions raise

Library functions (expf, powf, logf, log10f, cosf, tanhf) are those of the C runtime that the Fortran executable
calls (f32math, through ctypes), so that their last-bit errors are the same.
"""

import numpy as np

from .constants import PI, TWOPI  # the smsim.fi literals rounded to REAL
from .f32math import cosf, expf, log10f, logf, powf, sqrtf, tanhf

F = np.float32
_PIDIV2_GSPRD = F(1.570796)  # literal in gsprd_freq (smsim.fi is not included there)


def powi(x, n):
    """x**n for REAL x and a variable INTEGER n >= 0, as libgcc __powisf2 (repeated squaring in REAL)."""
    y = x if n % 2 else F(1.0)
    n >>= 1
    while n:
        x = x * x
        if n % 2:
            y = y * x
        n >>= 1
    return y


def fmin(a, b):
    """Fortran MIN(a, b) as gfortran compiles it: a if a < b else b."""
    return a if a < b else b


def fmax(a, b):
    """Fortran MAX(a, b) as gfortran compiles it: a if a > b else b."""
    return a if a > b else b


def locate1(xx, x):
    """Numerical Recipes locate on a REAL table (list of np.float32): the 1-based lower knot, 0 or n outside."""
    n = len(xx)
    jl, ju = 0, n + 1
    ascnd = xx[n - 1] >= xx[0]
    while ju - jl > 1:
        jm = (ju + jl) // 2
        if ascnd == (x >= xx[jm - 1]):
            jl = jm
        else:
            ju = jm
    if x == xx[0]:
        return 1
    if x == xx[n - 1]:
        return n - 1
    return jl


class Spect32:
    """float32 spect_amp for one RunState: iaorins 1 (idva 0, 1, 2), 2 (oscillator, idva 0 or 2), 3 and 4 (idva forced to 0)
    and any other iaorins (h = 1)."""

    @staticmethod
    def supported(run):
        p = run.params
        return (run.scale.numsource in range(1, 14) and p.itype_hcfilt in (0, 1, 2) and 0 <= p.i_gsprd_option <= 7)

    def __init__(self, run):
        p = run.params
        sc = run.scale
        self.run = run
        self.iaorins = run.iaorins
        self.idva = run.idva
        self.fif = F(run.gs.freq_indep_factor)
        # low-cut and high-cut filters
        self.fcut = F(p.fcut)
        self.two_norder = F(2.0) * F(p.norder)
        self.itype = p.itype_hcfilt
        self.fhc1, self.fhc2, self.eta_hc = F(p.fhc1), F(p.fhc2), F(p.eta_hcfilt)
        # source shape
        self.numsource = sc.numsource
        self.fa, self.fb, self.am = F(sc.fa), F(sc.fb), F(sc.am0b_m0)
        self.pf_a, self.pd_a, self.pf_b, self.pd_b = F(sc.pf_a), F(sc.pd_a), F(sc.pf_b), F(sc.pd_b)
        # crustal amplification table
        self.famp = [F(v) for v in p.famp]
        self.amp = [F(v) for v in p.amp]
        self.namps = p.namps
        # diminution
        self.fm = F(p.fm)
        self.akappa, self.dkappadmag, self.amagkref = F(p.akappa), F(p.dkappadmag), F(p.amagkref)
        self.amag = F(run.amag)
        self.rmod = F(run.rmod)
        self.rrup = F(run.rrup)
        self.c_q = F(p.c_q)
        self.fr1, self.qr1, self.s1 = F(p.fr1), F(p.qr1), F(p.s1)
        self.ft1, self.ft2 = F(p.ft1), F(p.ft2)
        self.fr2, self.qr2, self.s2 = F(p.fr2), F(p.qr2), F(p.s2)
        self.pi = F(PI)
        self.twopi = F(TWOPI)
        if self.fr1 >= 0:
            # q keeps qt1, qt2 and st from its first call (SAVE); one params file per process gives the same values
            self.qt1 = self.qr1 * powf(self.ft1 / self.fr1, self.s1)
            self.qt2 = self.qr2 * powf(self.ft2 / self.fr2, self.s2)
            self.st = F(0.0)
            if self.ft1 != self.ft2:
                self.st = log10f(self.qt2 / self.qt1) / log10f(self.ft2 / self.ft1)
        # geometrical spreading (frequency dependent options 1 to 5)
        self.gopt = p.i_gsprd_option
        self.r_ref = F(p.r_ref)
        self.r1 = F(p.r1_dmb_gsprd)
        self.eta_lf, self.eta_hf, self.eta_gt = F(p.pgsprd_r_le_r1_lf), F(p.pgsprd_r_le_r1_hf), F(p.pgsprd_r_gt_r1)
        self.gft1, self.gft2 = F(p.ft1_dmb_gsprd), F(p.ft2_dmb_gsprd)
        # oscillator
        self.fosc = F(run.fosc)
        self.damp = F(run.damp)
        self.v = self.twopi * self.fosc
        if self.iaorins in (3, 4):  # Wood-Anderson and WWSSN-SP from poles and zeros; spect_amp sets idva = 0 for them
            self.idva = 0
            if self.iaorins == 3:
                self.nz = 2
                self.poles = [(F(-5.41925), F(-5.68479)), (F(-5.41925), F(5.68479))]
                self.gainfactor = F(2080.0) / self._pz_amp(F(100.0), F(1.0))  # fgain = 100 for idva = 0
            else:
                self.nz = 3
                self.poles = [(F(-3.725), F(-6.22)), (F(-3.725), F(6.22)), (F(-5.612), F(0.0)), (F(-13.24), F(0.0)),
                              (F(-21.08), F(0.0))]
                self.gainfactor = F(1.0) / self._pz_amp(F(1.0), F(1.0))
        pi_h = F(4.0) * F(np.arctan(np.float64(1.0)))  # harmoscf: pi = 4.0*atan(1.0) in REAL
        self.h_twopi = F(2.0) * pi_h

    # ---- factors ----------------------------------------------------------------------------------------------
    def buttrlcf(self, f):
        if self.fcut == 0.0:
            return F(1.0)
        if f == 0.0:
            return F(0.0)
        return F(1.0) / (F(1.0) + powf(self.fcut / f, self.two_norder))

    def high_cut_filter(self, f):
        if self.itype == 0 or f <= self.fhc1:
            return F(1.0)
        if f >= self.fhc2:
            return F(0.0)
        if self.itype == 1:
            return powf(F(0.5) * (F(1.0) + cosf(self.pi * (f - self.fhc1) / (self.fhc2 - self.fhc1))), self.eta_hc)
        if self.itype == 2:
            return powf(cosf(F(0.5) * self.pi * (f - self.fhc1) / (self.fhc2 - self.fhc1)), self.eta_hc)
        raise ValueError(" ERROR: itype_hcfilt /= 0, 1, or 2; QUITTING!!")

    def spect_shape(self, f):
        n = self.numsource
        fa, fb, am = self.fa, self.fb, self.am
        one = F(1.0)
        if n == 1:
            sb = one
            sa = one / powf(one + powf(f / fa, self.pf_a), self.pd_a)
        elif n in (2, 8):
            t = f / fb
            sb = one / powf(one + t * t, F(0.25))
            t = f / fa
            sa = one / powf(one + t * t, F(0.75))
        elif n in (3, 4, 6, 9, 10):
            sb = one
            ta, tb = f / fa, f / fb
            sa = (one - am) / (one + ta * ta) + am / (one + tb * tb)
        elif n == 5:
            pda = one / F(8.0)
            pfa = one / pda
            sa = one / powf(one + powf(f / fa, pfa), pda)
            sb = one / powf(one + powf(f / fb, pfa), pda)
        elif n == 7:
            sa = one
            if f >= fa:
                sa = fa / f
            t = f / fb
            sb = one / sqrtf(one + t * t)
        elif n in (11, 13):
            pf_a, pd_a, pf_b, pd_b = self.pf_a, self.pd_a, self.pf_b, self.pd_b
            if n == 13:
                pf_a, pd_a, pf_b, pd_b = F(4.0), F(0.25), F(4.0), F(0.25)
            sa = one / powf(one + powf(f / fa, pf_a), pd_a)
            sb = one / powf(one + powf(f / fb, pf_b), pd_b)
        elif n == 12:
            sb = one
            sa = ((one - am) / powf(one + powf(f / fa, self.pf_a), self.pd_a)
                  + am / powf(one + powf(f / fb, self.pf_b), self.pd_b))
        else:
            raise ValueError(f" !!!!!! numsource = {n}, .ne. legal value; quitting !!!!!!")
        return sa * sb

    def crustal_amp_factor(self, f):
        famp, amp, n = self.famp, self.amp, self.namps
        if f <= famp[0]:
            return amp[0]
        if f >= famp[n - 1]:
            return amp[n - 1]
        j = locate1(famp, f)
        slope = log10f(amp[j] / amp[j - 1]) / (famp[j] - famp[j - 1])
        return amp[j - 1] * powf(F(10.0), slope * (f - famp[j - 1]))

    def q(self, f):
        if f == 0.0:
            return F(9999.0)
        if self.fr1 < 0:
            eta = self.s1 + self.ft1 * tanhf(self.amag - self.ft2)
            return self.qr1 * powf(f, eta)
        if f <= self.ft1:
            return self.qr1 * powf(f / self.fr1, self.s1)
        if f >= self.ft2:
            return self.qr2 * powf(f / self.fr2, self.s2)
        return self.qt1 * powf(f / self.ft1, self.st)

    def dimin(self, f):
        if self.fr1 == -1.0:
            akappaq = self.rrup / (self.c_q * self.q(f))
        else:
            akappaq = self.rmod / (self.c_q * self.q(f))
        kappa = self.akappa + self.dkappadmag * (self.amag - self.amagkref)
        e = expf(-(self.pi * (kappa + akappaq) * f))
        if self.fm == 0.0:
            return e
        return e / sqrtf(F(1.0) + powf(f / self.fm, F(8.0)))

    def gsprd_pwr_dmb(self, f, r, r1):
        if r > r1:
            return self.eta_gt
        lf, hf = self.eta_lf, self.eta_hf
        if f <= self.gft1:
            return lf
        if f > self.gft1 and f <= self.gft2:
            return lf - ((lf - hf) / logf(self.gft2 / self.gft1)) * logf(f / self.gft1)
        return hf

    def gsprd_freq(self, f):
        opt = self.gopt
        r = self.rmod
        r_ref = self.r_ref
        one = F(1.0)
        if opt == 1:
            r1 = fmin(r, F(60.0))
            r2 = fmax(r / F(60.0), one)
            if f <= 1.0:
                b = F(-0.6)
            elif f >= F(3.162):
                b = F(-0.1)
            else:
                b = F(-0.6) + log10f(f)
            delta = F(0.7) - fmin(F(0.7), F(0.7) * expf(b * (r - one)))
            g = -(F(1.6) * log10f(r1)) - F(0.5) * log10f(r2) + delta
            return powf(F(10.0), g)
        if opt == 2:
            r_ref = one
            r1 = self.r1
            if r <= r_ref:
                return one / r
            if r_ref < r and r <= r1:
                return powf(r / r_ref, self.gsprd_pwr_dmb(f, r, r1))
            return powf(r1 / r_ref, self.gsprd_pwr_dmb(f, r1, r1)) * powf(r / r1, self.gsprd_pwr_dmb(f, r, r1))
        if opt == 3:
            rt = fmin(F(70.0), F(70.0) - fmin(F(57.2) * log10f(f / F(2.0)), F(40.0)))
            if r < rt:
                return powf(r_ref / r, F(1.3))
            return powf(r_ref / rt, F(1.3)) * powf(rt / r, F(0.5))
        if opt in (4, 5):
            h4 = self.r1
            r_hinge = F(50.0)
            tc = fmax(one - F(1.429) * log10f(fmax(f, one)), F(0.0))
            c13m1 = powf(F(10.0), F(1.3) - one)  # 10.0**(1.3-1.0) is folded at compile time
            if r <= r_hinge:
                if r <= h4:
                    clf = F(0.2) * cosf(_PIDIV2_GSPRD * (r - h4) / (one - h4))
                else:
                    clf = F(0.2) * cosf(_PIDIV2_GSPRD * (fmin(r, r_hinge) - h4) / (r_hinge - h4))
                if opt == 4:
                    return powf(F(10.0), tc * clf) * powf(r_ref / r, F(1.3))
                if r < 10.0:
                    return powf(F(10.0), tc * clf) * powf(r_ref / r, one)
                return c13m1 * powf(F(10.0), tc * clf) * powf(r_ref / r, F(1.3))
            if opt == 4:
                return powf(r_ref / r_hinge, F(1.3)) * powf(r_hinge / r, F(0.5))
            return c13m1 * powf(r_ref / r_hinge, F(1.3)) * powf(r_hinge / r, F(0.5))
        raise ValueError(f" i_gsprd_option = {opt} in call to gsprd_freq, for which there is no CASE; QUITTING!")

    def harmoscf(self, f):
        idva = self.idva
        twopi = self.h_twopi
        fosc, damp = self.fosc, self.damp
        if idva != 0 and idva != 2:
            dum = F(0.0)
        if idva == 0:
            t = twopi * f
            dum = t * t / (twopi * twopi)
        if idva == 2:
            dum = F(1.0) / (twopi * twopi)
        a = fosc * fosc - f * f
        b = F(2.0) * f * fosc * damp
        return dum / sqrtf(a * a + b * b)

    def _pz_amp(self, f, gain):
        """amp of poles_zeros_response in REAL complex arithmetic: gain*cabs(s**nz/prod(s - sp)), s = cmplx(0, twopi*f).

        s**n is the repeated squaring of libgcc's __powisc2 and each complex division is libgcc's Smith algorithm, the
        operations the Fortran executable runs (checked bit for bit against the Fortran spectra of iaorins 3 and 4)."""
        twopi = F(8.0) * F(np.arctan(np.float64(1.0)))  # 2.0*4.0*atan(1.0)
        s = (F(0.0), twopi * f)
        n = self.nz
        w = s if n % 2 else (F(1.0), F(0.0))
        x, n = s, n >> 1
        while n:
            x = (x[0] * x[0] - x[1] * x[1], x[0] * x[1] + x[1] * x[0])
            if n % 2:
                w = (w[0] * x[0] - w[1] * x[1], w[0] * x[1] + w[1] * x[0])
            n >>= 1
        for pr, pi_ in self.poles:
            c, d = s[0] - pr, s[1] - pi_
            a, b = w
            if abs(c) < abs(d):
                r = c / d
                den = c * r + d
                w = ((a * r + b) / den, (b * r - a) / den)
            else:
                r = d / c
                den = d * r + c
                w = ((b * r + a) / den, (b - a * r) / den)
        return gain * F(np.hypot(np.float64(w[0]), np.float64(w[1])))

    # ---- spectrum ---------------------------------------------------------------------------------------------
    def factors(self, f):
        with np.errstate(all="ignore"):
            return self._factors(F(f))

    def _factors(self, f):
        out = {
            "buttrlcf": self.buttrlcf(f), "high_cut_filter": self.high_cut_filter(f),
            "spect_shape": self.spect_shape(f), "crustal_amp_factor": self.crustal_amp_factor(f),
            "dimin": self.dimin(f),
        }
        out["gsprd_freq"] = self.gsprd_freq(f) if 0 < self.gopt < 6 else F(1.0)
        out["harmoscf"] = self.harmoscf(f) if self.iaorins == 2 else F(1.0)
        return out

    def _h(self, f):
        if self.iaorins == 2:
            return self.v * self.harmoscf(f)
        if self.iaorins in (3, 4):
            return self._pz_amp(f, self.gainfactor)
        return F(1.0)

    def __call__(self, f):
        f = F(f)
        with np.errstate(all="ignore"):  # IEEE arithmetic: overflow gives inf, 0*inf gives nan
            disp = (self.fif * self.buttrlcf(f) * self.high_cut_filter(f) * self.spect_shape(f)
                    * self.crustal_amp_factor(f) * self.dimin(f))
            if 0 < self.gopt < 6:
                disp = self.gsprd_freq(f) * disp
            return self._h(f) * powf(self.twopi * f, F(self.idva)) * disp


# ---------------------------------------------------------------------------------------------------------------
# The same spectrum on an array of frequencies (the target spectrum of the time-domain code, SMSIMFAS), with the
# vectorised C-runtime functions of f32math. Every element equals Spect32.__call__ (tests/test_f32_exact.py).
from .f32math import vcosf, vexpf, vlog10f, vlogf, vpowf  # noqa: E402


def _wmin(a, b):
    """Fortran MIN(a, b) elementwise as gfortran compiles it: a if a < b else b."""
    return np.where(a < b, a, b)


def _wmax(a, b):
    return np.where(a > b, a, b)


def _vec_buttrlcf(S, f):
    if S.fcut == 0.0:
        return np.ones(f.shape, dtype=F)
    out = F(1.0) / (F(1.0) + vpowf(S.fcut / f, S.two_norder))
    return np.where(f == 0.0, F(0.0), out).astype(F)


def _vec_high_cut(S, f):
    if S.itype == 0:
        return np.ones(f.shape, dtype=F)
    if S.itype == 1:
        core = vpowf(F(0.5) * (F(1.0) + vcosf(S.pi * (f - S.fhc1) / (S.fhc2 - S.fhc1))), S.eta_hc)
    else:
        core = vpowf(vcosf(F(0.5) * S.pi * (f - S.fhc1) / (S.fhc2 - S.fhc1)), S.eta_hc)
    return np.where(f <= S.fhc1, F(1.0), np.where(f >= S.fhc2, F(0.0), core)).astype(F)


def _vec_spect_shape(S, f):
    n = S.numsource
    fa, fb, am = S.fa, S.fb, S.am
    one = F(1.0)
    if n == 1:
        sa = one / vpowf(one + vpowf(f / fa, S.pf_a), S.pd_a)
        sb = one
    elif n in (2, 8):
        t = f / fb
        sb = one / vpowf(one + t * t, F(0.25))
        t = f / fa
        sa = one / vpowf(one + t * t, F(0.75))
    elif n in (3, 4, 6, 9, 10):
        sb = one
        ta, tb = f / fa, f / fb
        sa = (one - am) / (one + ta * ta) + am / (one + tb * tb)
    elif n == 5:
        pda = one / F(8.0)
        pfa = one / pda
        sa = one / vpowf(one + vpowf(f / fa, pfa), pda)
        sb = one / vpowf(one + vpowf(f / fb, pfa), pda)
    elif n == 7:
        sa = np.where(f >= fa, fa / f, one)
        t = f / fb
        sb = one / np.sqrt(one + t * t)
    elif n in (11, 13):
        pf_a, pd_a, pf_b, pd_b = S.pf_a, S.pd_a, S.pf_b, S.pd_b
        if n == 13:
            pf_a, pd_a, pf_b, pd_b = F(4.0), F(0.25), F(4.0), F(0.25)
        sa = one / vpowf(one + vpowf(f / fa, pf_a), pd_a)
        sb = one / vpowf(one + vpowf(f / fb, pf_b), pd_b)
    else:  # 12
        sb = one
        sa = ((one - am) / vpowf(one + vpowf(f / fa, S.pf_a), S.pd_a)
              + am / vpowf(one + vpowf(f / fb, S.pf_b), S.pd_b))
    return (sa * sb).astype(F)


def _vec_crustal(S, f):
    famp, amp, n = S.famp, S.amp, S.namps
    fa_ = np.asarray(famp, dtype=F)
    am_ = np.asarray(amp, dtype=F)
    if n > 1 and np.all(fa_[1:] > fa_[:-1]):
        j = np.searchsorted(fa_, f, side="right")  # 1-based lower knot of an interior f
        jj = np.clip(j, 1, n - 1)
        f0, f1, a0, a1 = fa_[jj - 1], fa_[jj], am_[jj - 1], am_[jj]
        slope = vlog10f(a1 / a0) / (f1 - f0)
        mid = a0 * vpowf(F(10.0), slope * (f - f0))
        mid = np.where(np.isnan(f), F(np.nan), mid)
    else:  # a table that is not strictly increasing: the bisection of locate, element by element
        mid = np.array([S.crustal_amp_factor(x) for x in f], dtype=F)
    return np.where(f <= famp[0], amp[0], np.where(f >= famp[n - 1], amp[n - 1], mid)).astype(F)


def _vec_q(S, f):
    if S.fr1 < 0:
        eta = S.s1 + S.ft1 * tanhf(S.amag - S.ft2)
        q = S.qr1 * vpowf(f, eta)
    else:
        q = np.where(f <= S.ft1, S.qr1 * vpowf(f / S.fr1, S.s1),
                     np.where(f >= S.ft2, S.qr2 * vpowf(f / S.fr2, S.s2), S.qt1 * vpowf(f / S.ft1, S.st)))
    return np.where(f == 0.0, F(9999.0), q).astype(F)


def _vec_dimin(S, f):
    dist = S.rrup if S.fr1 == -1.0 else S.rmod
    akappaq = dist / (S.c_q * _vec_q(S, f))
    kappa = S.akappa + S.dkappadmag * (S.amag - S.amagkref)
    e = vexpf(-(S.pi * (kappa + akappaq) * f))
    if S.fm == 0.0:
        return e
    return (e / np.sqrt(F(1.0) + vpowf(f / S.fm, F(8.0)))).astype(F)


def _vec_gsprd_pwr(S, f, r, r1):
    if r > r1:
        return np.full(f.shape, S.eta_gt, dtype=F)
    lf, hf = S.eta_lf, S.eta_hf
    mid = lf - ((lf - hf) / logf(S.gft2 / S.gft1)) * vlogf(f / S.gft1)
    return np.where(f <= S.gft1, lf, np.where((f > S.gft1) & (f <= S.gft2), mid, hf)).astype(F)


def _vec_gsprd_freq(S, f):
    opt, r, one = S.gopt, S.rmod, F(1.0)
    r_ref = S.r_ref
    if opt == 1:
        r1 = fmin(r, F(60.0))
        r2 = fmax(r / F(60.0), one)
        b = np.where(f <= 1.0, F(-0.6), np.where(f >= F(3.162), F(-0.1), F(-0.6) + vlog10f(f)))
        x = F(0.7) * vexpf(b * (r - one))
        delta = F(0.7) - np.where(F(0.7) < x, F(0.7), x)
        g = -(F(1.6) * log10f(r1)) - F(0.5) * log10f(r2) + delta
        return vpowf(F(10.0), g)
    if opt == 2:
        r_ref = one
        r1 = S.r1
        if r <= r_ref:
            return np.full(f.shape, one / r, dtype=F)
        if r_ref < r and r <= r1:
            return vpowf(r / r_ref, _vec_gsprd_pwr(S, f, r, r1))
        return vpowf(r1 / r_ref, _vec_gsprd_pwr(S, f, r1, r1)) * vpowf(r / r1, _vec_gsprd_pwr(S, f, r, r1))
    if opt == 3:
        rt = _wmin(F(70.0), F(70.0) - _wmin(F(57.2) * vlog10f(f / F(2.0)), F(40.0)))
        return np.where(r < rt, powf(r_ref / r, F(1.3)),
                        vpowf(r_ref / rt, F(1.3)) * vpowf(rt / r, F(0.5))).astype(F)
    # options 4 and 5
    h4 = S.r1
    r_hinge = F(50.0)
    tc = _wmax(one - F(1.429) * vlog10f(_wmax(f, one)), F(0.0))
    c13m1 = powf(F(10.0), F(1.3) - one)
    if r <= r_hinge:
        if r <= h4:
            clf = F(0.2) * cosf(_PIDIV2_GSPRD * (r - h4) / (one - h4))
        else:
            clf = F(0.2) * cosf(_PIDIV2_GSPRD * (fmin(r, r_hinge) - h4) / (r_hinge - h4))
        if opt == 4:
            return vpowf(F(10.0), tc * clf) * powf(r_ref / r, F(1.3))
        if r < 10.0:
            return vpowf(F(10.0), tc * clf) * powf(r_ref / r, one)
        return c13m1 * vpowf(F(10.0), tc * clf) * powf(r_ref / r, F(1.3))
    if opt == 4:
        g = powf(r_ref / r_hinge, F(1.3)) * powf(r_hinge / r, F(0.5))
    else:
        g = c13m1 * powf(r_ref / r_hinge, F(1.3)) * powf(r_hinge / r, F(0.5))
    return np.full(f.shape, g, dtype=F)


def _vec_harmoscf(S, f):
    idva, twopi, fosc, damp = S.idva, S.h_twopi, S.fosc, S.damp
    if idva == 0:
        t = twopi * f
        dum = t * t / (twopi * twopi)
    elif idva == 2:
        dum = F(1.0) / (twopi * twopi)
    else:
        dum = F(0.0)
    a = fosc * fosc - f * f
    b = F(2.0) * f * fosc * damp
    return (dum / np.sqrt(a * a + b * b)).astype(F)


def spect_amp_vec(S, f):
    """Spect32 on an array of frequencies (float32 array): every element equals S(f[i])."""
    f = np.atleast_1d(np.asarray(f, dtype=F))
    with np.errstate(all="ignore"):
        disp = (S.fif * _vec_buttrlcf(S, f) * _vec_high_cut(S, f) * _vec_spect_shape(S, f)
                * _vec_crustal(S, f) * _vec_dimin(S, f))
        if 0 < S.gopt < 6:
            disp = _vec_gsprd_freq(S, f) * disp
        if S.iaorins == 2:
            h = S.v * _vec_harmoscf(S, f)
        elif S.iaorins in (3, 4):
            h = np.array([S._pz_amp(x, S.gainfactor) for x in f], dtype=F)
        else:
            h = F(1.0)
        return (h * vpowf(S.twopi * f, F(S.idva)) * disp).astype(F)


Spect32.vec = spect_amp_vec
