"""Source spectrum of one subfault in EXSIM_DMB (sourceSpectra).

Public API (REAL values are float32; f in Hz, scalar or array)
    source_spectra(f, subfault_distance, const, scaling_factor, a_moment, corner_f, p, gsprd,
                   c4taper=None, fc4taper=None)
        -> acceleration Fourier amplitude (the omega-squared spectrum with the low-frequency taper, spreading,
           anelastic attenuation, kappa or fmax diminution, crustal and site amplification and the low-cut filter)
           at distance subfault_distance (km). Ports sourceSpectra.
    source_const(p)             the spectral constant prtitn rtp fs 1e-20/(4 pi rho beta**3) of computeStochasticWave
    high_cut(f, akappa, fmax, pi)  high-frequency diminution: kappa, fmax, or both (shared with computeStochasticWave)
    buttrlcf(f, fcut, norder)   float32 low-cut filter response of buttrlcf, 1/(1 + (fcut/f)**(2 norder))

Arguments. p is the Params of exsim.params (it supplies the values that Fortran keeps in COMMON: twopi, pi, the Q
parameters, akappa, fmax, nslope, flocut, c_q and the amplification tables). gsprd is the callable of
exsim.path.gsprd_f_params(p) (Fortran: gsprd_f after gsprd_f_setup). const is
prtitn*rtp*fs*1e-20/(4 pi rho beta**3) and scaling_factor, corner_f the values of computeStochasticWave.
c4taper and fc4taper are the COMMON values that computeStochasticWave sets
(c4taper = sqrt(nsubs)/scalingFactor, fc4taper = f0/sqrt(c4taper)); they default to p.c4taper and p.fc4taper.

The expression follows the Fortran order of operations in single precision.
"""

import numpy as np

from . import _f32 as fm
from .path import q_func_params
from .site import amplf

F = np.float32


def buttrlcf(f, fcut, norder):
    """Response of the norder two-pass Butterworth low-cut filter: 1 if fcut = 0, 0 at f = 0, else 1/(1+(fcut/f)**(2 norder))."""
    f = np.asarray(f, dtype=F)
    fcut = F(fcut)
    if fcut == 0.0:
        out = np.ones(f.shape, dtype=F)
    else:
        with np.errstate(all="ignore"):
            out = np.where(f == 0.0, F(0.0),
                           F(1.0) / (F(1.0) + fm.power(fcut / f, F(2.0) * F(norder)))).astype(F)
    return F(out) if out.ndim == 0 else out


def high_cut(f, akappa, fmax, pi):
    """High-frequency diminution at f (Hz, float32 array).

    exp(-pi kappa f) if fmax = 0, 1/sqrt(1 + (f/fmax)**8) if kappa = 0, the product otherwise. A zero fmax with
    kappa = 0, as the Fortran divides by it, gives 0 or NaN (at f = 0). The caller silences the numpy warnings.
    """
    one = F(1.0)
    akappa, fmax, pi = F(akappa), F(fmax), F(pi)
    if akappa == 0.0:
        out = one / fm.sqrt(one + fm.power(f / fmax, F(8.0)))
    elif fmax == 0.0:
        out = fm.exp(-pi * akappa * f)
    else:
        out = one / fm.sqrt(one + fm.power(f / fmax, F(8.0))) * fm.exp(-pi * akappa * f)
    return np.asarray(out, dtype=F)


def source_const(p):
    """Spectral constant for a subfault distance of 1 km, prtitn*rtp*fs*1e-20/(4 pi rho beta**3) (float32).

    The statement of computeStochasticWave. The factor 1e-20 converts the units of the moment and the distance.
    """
    return F(F(p.prtitn) * F(p.rtp) * F(p.fs) * F(1.0e-20)
             / (F(4.0) * F(p.pi) * F(p.rho) * fm.power(F(p.beta), F(3.0))))


def source_spectra(f, subfault_distance, const, scaling_factor, a_moment, corner_f, p, gsprd,
                   c4taper=None, fc4taper=None):
    """Acceleration amplitude spectrum of a subfault at f (see the module docstring). Ports sourceSpectra."""
    one, two = F(1.0), F(2.0)
    f = np.asarray(f, dtype=F)
    dist = F(subfault_distance)
    const, sf, am0, f0 = F(const), F(scaling_factor), F(a_moment), F(corner_f)
    c4 = F(p.c4taper if c4taper is None else c4taper)
    fc4 = F(p.fc4taper if fc4taper is None else fc4taper)
    twopi = F(p.twopi)
    pi = F(p.pi)
    akappa, fmax = F(p.akappa), F(p.fmax)
    c_q = F(p.c_q)
    with np.errstate(all="ignore"):
        w = twopi * f
        sf_hf_taper = sf * c4 * (one + fm.power(f / f0, two)) / (one + fm.power(f / fc4, two))
        sa = const * am0 * sf_hf_taper * fm.power(w, two) * (one / (one + fm.power(f / f0, two)))
        q = q_func_params(f, p)
        gamma = np.where(f == 0.0, F(0.0), w / (two * q * c_q)).astype(F)
        anelas = fm.exp(-gamma * dist)
        highc = high_cut(f, akappa, fmax, pi)
        ga = F(gsprd(dist))
        am1 = amplf(f, p.freq_crustal_amps, p.amp_crustal_amps, p.n_crustal_amps)
        am2 = amplf(f, p.freq_site_amps, p.amp_site_amps, p.n_site_amps)
        norder = int(p.nslope / 2)  # integer division; nslope must be a power of 2
        out = sa * ga * highc * anelas * am1 * am2 * buttrlcf(f, p.flocut, norder)
    out = np.asarray(out, dtype=F)
    return F(out) if out.ndim == 0 else out
