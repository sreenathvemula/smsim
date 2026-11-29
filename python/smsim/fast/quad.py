"""Quadrature of the spectral moments, vectorised over frequency and over oscillator periods.

The random-vibration code needs m_i = 2 * integral from 0 to fup of A(f)^2 (2 pi f)^i df for i = 0, 1, 2, 4. Fortran integrates
with an adaptive Runge-Kutta rule (odeint, tolerance eps_int) one moment and one period at a time. Here A(f)^2 is
evaluated on fixed Gauss-Legendre panels for all periods at once.

Panels
    * [0, f_lo], f_lo = 1 mHz: dyadic panels, finer towards 0, because the spectrum is not analytic at f = 0
      (Q = Q0 f^eta gives a sqrt-type term).
    * [f_lo, fup]: panels of equal width h0 in ln f between the kink frequencies of the spectrum (table knots of the
      crustal amplification, corner frequencies of the filters, transitions of spreading and Q, listed by
      `break_frequencies`). The integrand is analytic inside a panel, so the 8-point rule converges geometrically.
    * Oscillator of frequency fosc and damping ratio z: the response has a resonance of relative width 2 z at fosc
      (poles at distance z from the real ln f axis). The panels within +-D = 0.16 of ln fosc are replaced, for that
      period only, by a graded mesh whose width grows as 0.35 (distance to the resonance + z) up to h0, so that every
      panel keeps the same distance to the poles in units of its width (Bernstein ellipse parameter about 5.7, error of
      the 8-point rule about 1e-11). Kink frequencies inside the replaced range stay panel ends.

`QuadGrid.error_estimate` compares the result with a grid of half the panel width and 12 nodes per panel.
"""

import numpy as np

from ..constants import TWOPI
from .spectrum import break_frequencies, disp_chain, instrument_response, oscillator_factor

_GL = {}


def gauss_legendre(n):
    if n not in _GL:
        _GL[n] = np.polynomial.legendre.leggauss(n)
    return _GL[n]


POWERS = (0, 1, 2, 4)  # orders of the moments
F_LO = 1.0e-3
WINDOW = 0.16  # half width (in ln f) of the range around the resonance that gets the graded mesh
GRADE = 0.35  # panel width / (distance to the resonance + damping)


class QuadGrid:
    """Gauss-Legendre panels on [0, fup] for one RunState (see the module docstring).

    base2 (the squared disp_chain times w**(2 idva) or the instrument factor) is evaluated once per grid and instrument.
    """

    def __init__(self, run, fup, h0=0.05, ngl=8, f_lo=F_LO, brk=None):
        """brk: the break frequencies of the spectrum (`break_frequencies(run, fup)` if None)."""
        self.run, self.fup, self.h0, self.ngl = run, float(fup), h0, ngl
        xg, wg = gauss_legendre(ngl)
        self.xg, self.wg = xg, wg
        fup = self.fup
        flo = min(f_lo, fup)
        # region A: dyadic panels in [0, flo]
        ea = np.concatenate(([0.0], flo * 2.0 ** -np.arange(20, -1, -1)))
        fa = 0.5 * (ea[1:, None] + ea[:-1, None]) + 0.5 * (ea[1:, None] - ea[:-1, None]) * xg[None, :]
        wa = 0.5 * (ea[1:, None] - ea[:-1, None]) * wg[None, :]
        # region B: equal panels in ln f between the break frequencies
        brk = break_frequencies(run, fup) if brk is None else np.asarray(brk, dtype=float)
        brk = brk[(brk > flo) & (brk < fup)]
        knots = np.concatenate(([flo], brk, [fup]))
        tk = np.log(knots)
        edges = [tk[0]]
        for a, b in zip(tk[:-1], tk[1:]):
            n = max(1, int(np.ceil((b - a) / h0 - 1e-9)))
            edges.extend(a + (b - a) * np.arange(1, n + 1) / n)
        self.tedge = np.array(edges)  # panel edges in ln f
        self.tbreak = np.log(brk) if brk.size else np.zeros(0)
        t0, t1 = self.tedge[:-1, None], self.tedge[1:, None]
        tb = 0.5 * (t0 + t1) + 0.5 * (t1 - t0) * xg[None, :]
        fb = np.exp(tb)
        wb = 0.5 * (t1 - t0) * wg[None, :] * fb
        if fup <= f_lo:  # no region B (flo = fup)
            fb = np.zeros((0, ngl))
            wb = np.zeros((0, ngl))
            self.tedge = np.array([np.log(fup)])
        self.npanel = fb.shape[0]
        self.nA = fa.size
        self.f = np.concatenate((fa.ravel(), fb.ravel()))
        self.w = np.concatenate((wa.ravel(), wb.ravel()))
        self.ang = TWOPI * self.f
        self.pow = np.stack([self.ang ** m for m in POWERS], axis=1)  # (n, 4)
        self._chain = None
        self._base2 = {}
        self._bw = None

    # -- spectrum on the grid -------------------------------------------------------------------------------
    @property
    def chain2(self):
        if self._chain is None:
            self._chain = disp_chain(self.f, self.run) ** 2
        return self._chain

    def base2(self, key):
        """A^2 / (oscillator kernel) on the coarse nodes for key = ('gm', idva) or ('inst', iaorins)."""
        if key not in self._base2:
            if key[0] == "gm":
                idva = key[1]
                self._base2[key] = self.chain2 * (self.ang ** (2 * idva) if idva else 1.0)
            else:
                h, _ = instrument_response(self.f, key[1], 0, self.run.fosc, self.run.damp)
                self._base2[key] = self.chain2 * np.asarray(h) ** 2
        return self._base2[key]

    # -- moments ----------------------------------------------------------------------------------------------
    def moments_smooth(self, key):
        """(m0, m1, m2, m4) of one spectrum without a resonance (ground motion or Wood-Anderson and WWSSN-SP)."""
        q = self.w * self.base2(key)
        return 2.0 * (q @ self.pow)

    def moments_oscillator(self, fosc, damp):
        """Moments of A = 2 pi fosc harmoscf(f, fosc, damp, idva 0) * disp_chain for an array of oscillator frequencies.

        Returns an array (nper, 4). damp is a scalar.
        """
        fosc = np.atleast_1d(np.asarray(fosc, dtype=float))
        nper = fosc.size
        key = ("gm", 0)
        base = self.base2(key)
        to = np.log(fosc)
        # panels of region B replaced by the graded mesh of each oscillator
        p_lo = np.clip(np.searchsorted(self.tedge, to - WINDOW, side="right") - 1, 0, max(self.npanel - 1, 0))
        p_hi = np.clip(np.searchsorted(self.tedge, to + WINDOW, side="right") - 1, 0, max(self.npanel - 1, 0))
        inside = (to + WINDOW > self.tedge[0]) & (to - WINDOW < self.tedge[-1]) & (self.npanel > 0)
        if self._bw is None:  # weight * disp^2 * w^m of every node, shape (n, 4)
            self._bw = (self.w * base)[:, None] * self.pow
        kern = oscillator_factor(self.f[None, :], fosc[:, None], damp) ** 2
        if self.npanel:
            drop = (np.arange(self.npanel)[None, :] >= p_lo[:, None]) & (np.arange(self.npanel)[None, :] <= p_hi[:, None]) & inside[:, None]
            kern[:, self.nA:] *= ~np.repeat(drop, self.ngl, axis=1)
        out = kern @ self._bw
        if inside.any():
            out[inside] += self._window_part(fosc[inside], to[inside], p_lo[inside], p_hi[inside], damp)
        return 2.0 * out

    def _window_part(self, fosc, to, p_lo, p_hi, damp):
        """Integral over the replaced panels with the graded mesh, shape (n_inside, 4)."""
        h0, ngl = self.h0, self.ngl
        # distances s_k from the resonance: s_0 = 0, s_{k+1} = s_k + min(GRADE (s_k + damp), h0)
        s = [0.0]
        while s[-1] < WINDOW + h0 + 1e-12:
            s.append(s[-1] + min(GRADE * (s[-1] + damp), h0))
        s = np.array(s)
        ta = self.tedge[p_lo]
        tb = self.tedge[p_hi + 1]
        left = np.clip(to[:, None] - s[None, :], ta[:, None], tb[:, None])
        right = np.clip(to[:, None] + s[None, :], ta[:, None], tb[:, None])
        parts = [left, right, np.clip(self.tbreak[None, :] + 0.0 * to[:, None], ta[:, None], tb[:, None]),
                 ta[:, None], tb[:, None]]
        edges = np.sort(np.concatenate(parts, axis=1), axis=1)
        e0, e1 = edges[:, :-1, None], edges[:, 1:, None]
        t = 0.5 * (e0 + e1) + 0.5 * (e1 - e0) * self.xg[None, None, :]
        f = np.exp(t)
        wt = 0.5 * (e1 - e0) * self.wg[None, None, :] * f
        shape = f.shape
        base = disp_chain(f.ravel(), self.run).reshape(shape) ** 2
        kern = oscillator_factor(f, fosc[:, None, None], damp) ** 2
        q = (wt * base * kern).reshape(f.shape[0], -1)
        ang = (TWOPI * f).reshape(f.shape[0], -1)
        return np.stack([(q * ang ** m).sum(axis=1) for m in POWERS], axis=1)

    # -- convergence check ------------------------------------------------------------------------------------------
    def error_estimate(self, fosc=None, damp=None, key=("gm", 2)):
        """Largest relative difference of the four moments between this grid and one with half the panel width and 12 nodes.

        fosc and damp given: oscillator moments for those frequencies. Otherwise the smooth spectrum `key`.
        """
        fine = QuadGrid(self.run, self.fup, self.h0 / 2.0, 12)
        if fosc is None:
            a, b = self.moments_smooth(key), fine.moments_smooth(key)
        else:
            a, b = self.moments_oscillator(fosc, damp), fine.moments_oscillator(fosc, damp)
        return float(np.max(np.abs(a - b) / np.abs(b)))
