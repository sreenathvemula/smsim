"""FastRvLoop: the random-vibration loop of tmrsk_loop_rv_drvr, TSKfromLoop.MRfromFile.rv_drvr and the Sea22 driver, batched.

`smsim.looprv.RvLoop.point` runs gm_rv for one period at one magnitude and distance and writes one line of the column file.
The loop programs call it for every point of a nest of loops, which gives many calls with one period each. FastRvLoop keeps
the same interface and defers the work: `point` records what the point needs (a copy of the parameters, the run state, the
period) and does at once only what later statements of the driver read, the stress that `spect_scale` leaves in `p.stressc` and the
gsprd side effect of `gm_rv` on `p`. The column file lines are written when the first of these happens: the driver writes to the
column file or closes it, or 4096 points are pending. The summary file lines (the summary line of a point and every line the
driver writes while points are pending) are kept in order with the points and written after the column line of the point they
follow, so that a run that Fortran stops at one point (an error in the peak factor, for example) leaves the same lines in both files. Then all the pending points with the same
parameters, magnitude, distance, damping and `fup` form one group, and the group is run as one `motion_batch` over its
distinct periods (one quadrature grid, all periods at once). The lines are written in the order of the points and the values
that Fortran keeps in COMMON between calls (the `stale` dictionary of RvLoop) are updated in that order.

A run whose params file has an `osc_crrctn` outside 0 to 5 takes the values of the previous call (`RvCommon.stale`), so such a run
is evaluated point by point in order.
"""

import copy
from dataclasses import replace

import numpy as np

from ..looprv import RvLoop, _StaleView, update_stressc
from ..spectrum import gsprd_freq_side_effects, setup_run
from .cells import motion_cells
from .rv import gm_rv_fast, motion_batch

FLUSH_AT = 4096
_MUTABLE = ("akappa", "dkappadmag", "amagkref", "stressc", "istress_model", "dlsdm", "fr1", "qr1", "s1", "ft1", "ft2", "fr2",
            "qr2", "s2", "r_ref", "r1_dmb_gsprd", "c_q")


_IDX = {n: i for i, n in enumerate(_MUTABLE)}
_STRUCT = ("fr1", "fr2", "qr2", "s2", "r_ref", "r1_dmb_gsprd", "c_q")  # the parameters that all runs of a motion_cells batch share
_Q4 = ("qr1", "s1", "ft1", "ft2")  # shared too, unless the Q model is Stafford's (fr1 < 0), where they are arrays over the runs


def _struct_key(pt):
    """What the points of one motion_cells batch share: the shared parameters, iaorins, idva, damping, fup and the period."""
    sk = pt.key[0]
    q4 = tuple(sk[_IDX[n]] for n in _Q4) if sk[_IDX["fr1"]] >= 0 else ()
    return (tuple(sk[_IDX[n]] for n in _STRUCT), q4) + tuple(pt.key[4:8]) + (pt.perosc,)


class _Point:
    __slots__ = ("key", "run", "p", "perosc", "iaorins", "isample", "fup", "amag", "rjb", "h", "rrup", "rmod", "f_ff", "damp")


class FastRvLoop(RvLoop):
    """RvLoop with deferred, batched evaluation (see the module docstring). Same constructor and methods."""

    def __init__(self, p, damp, less_output, nu_col, nu_sum, samples=None):
        super().__init__(p, damp, less_output, nu_col, nu_sum, samples)
        self._pending = []
        self._flushing = False
        self._snap = None
        self._snap_key = None
        self._runs = {}
        self._events = []  # (number of points recorded before it, function): summary file writes that wait for the points
        for name in ("write", "blank", "ld", "fmt", "close"):
            orig = getattr(nu_col, name)

            def wrapped(*a, _orig=orig, _name=name, **k):
                try:
                    if self._pending and not self._flushing:
                        self.flush()
                except BaseException:
                    if _name == "close":
                        _orig(*a, **k)
                    raise
                return _orig(*a, **k)
            setattr(nu_col, name, wrapped)
        for name in ("write", "blank", "ld", "fmt"):
            orig = getattr(nu_sum, name)

            def wrapped_sum(*a, _orig=orig, **k):
                if self._pending and not self._flushing:
                    self._events.append((len(self._pending), lambda: _orig(*a, **k)))
                    return None
                return _orig(*a, **k)
            setattr(nu_sum, name, wrapped_sum)
        orig_close = nu_sum.close

        def close_sum(*a, **k):
            try:
                if self._pending and not self._flushing:
                    self.flush()
            except BaseException:  # the program stops at a point: both files keep what Fortran had written until then
                orig_close(*a, **k)
                nu_col.close()
                raise
            return orig_close(*a, **k)
        nu_sum.close = close_sum

    def _snapshot(self):
        p = self.p
        key = tuple(getattr(p, n) for n in _MUTABLE)
        if key != self._snap_key:
            self._snap = copy.copy(p)
            self._snap_key = key
        return self._snap, key

    def point(self, perosc):
        """Core for one period at the point set by prepare(): records the point (see the module docstring)."""
        F32 = np.float32
        perosc = F32(perosc)
        damp = F32(self.damp)
        if perosc == -1.0:
            iaorins, idva = 1, 1
        elif perosc == 0.0:
            iaorins, idva = 1, 2
        elif perosc > 0.0:
            iaorins, idva = 2, 0
        elif perosc == -2.0:
            iaorins, idva = 3, 0
        elif perosc == -3.0:
            iaorins, idva = 4, 0
        else:
            return super().point(perosc)  # the reference stops with its message
        nsamp = 1 if self.samples is None else len(self.samples)
        run = None
        for isample in range(1, nsamp + 1):
            if self.samples is not None:
                q0, ea, eb, eg = self.samples[isample - 1]
                p = self.p
                p.fr1, p.qr1, p.s1, p.ft1, p.ft2, p.fr2, p.qr2, p.s2 = -1.0, q0, ea, eb, eg, 0.0, 0.0, 0.0
            snap, skey = self._snapshot()
            key = (skey, float(self.amag), float(self.rjb), float(self.h), iaorins, idva, float(damp), self.fup)
            run = self._runs.get(key)
            if run is None:
                if len(self._runs) > 2 * FLUSH_AT:
                    self._runs.clear()
                run = self._runs[key] = setup_run(snap, float(self.amag), self.rrup, rjb=float(self.rjb), rrup=self.rrup,
                                                  h4rjb2rrup=float(self.h), iaorins=iaorins, idva=idva, damp=float(damp))
            gsprd_freq_side_effects(replace(run, params=self.p))  # what gm_rv does to the COMMON values, applied to p now
            update_stressc(self.p, float(self.amag))
            pt = _Point()
            pt.key, pt.run, pt.p, pt.perosc, pt.iaorins, pt.isample, pt.fup = key, run, snap, float(perosc), iaorins, isample, self.fup
            pt.amag, pt.rjb, pt.h, pt.rrup, pt.rmod, pt.f_ff, pt.damp = (self.amag, self.rjb, self.h, self.rrup, self.rmod,
                                                                       self.f_ff, self.damp)
            self._pending.append(pt)
        args = (self.damp, float(perosc), float(self.amag), float(self.rjb), self.rrup, self.rrup, self.f_ff, self.rmod,
                run.scale.stress)
        self._events.append((len(self._pending), lambda: self._sum_line_values(*args)))
        if len(self._pending) >= FLUSH_AT:
            self.flush()

    # ------------------------------------------------------------------------------------------------
    def _view(self, pt):
        """The object whose attributes RvLoop._write reads, as they were when the point was recorded."""
        v = copy.copy(self)
        v.p = pt.p
        v.amag, v.rjb, v.h, v.rrup, v.rmod, v.f_ff, v.damp = pt.amag, pt.rjb, pt.h, pt.rrup, pt.rmod, pt.f_ff, pt.damp
        return v

    def flush(self):
        """Evaluate the pending points and write their column lines in order."""
        if not self._pending or self._flushing:
            return
        self._flushing = True
        try:
            pts, self._pending = self._pending, []
            events, self._events = self._events, []
            sequential = pts[0].run.params.osc_crrctn not in range(6)
            results = [None] * len(pts)
            if not sequential:
                try:
                    groups = {}
                    for i, pt in enumerate(pts):
                        groups.setdefault(pt.key, []).append(i)
                    # Runs with one period each and the same structure (they differ in magnitude, distance, kappa, stress or the
                    # Q parameters of a Stafford model) are evaluated together, one pass over the arrays of runs
                    # (smsim.fast.cells.motion_cells). The other groups run `motion_batch`: one run, all its periods.
                    single = {}
                    for key, idx in groups.items():
                        if len({pts[i].perosc for i in idx}) == 1:
                            single.setdefault(_struct_key(pts[idx[0]]), []).append(key)
                    done = set()
                    for keys in single.values():
                        if len(keys) < 2:
                            continue
                        pt0 = pts[groups[keys[0]][0]]
                        out = motion_cells([pts[groups[k][0]].run for k in keys], pt0.fup, pt0.perosc, _StaleView(self.stale))
                        if out[0] is None:
                            continue
                        for k, r in zip(keys, out):
                            for i in groups[k]:
                                results[i] = r
                            done.add(k)
                    for key, idx in groups.items():
                        if key in done:
                            continue
                        pt0 = pts[idx[0]]
                        uniq = sorted({pts[i].perosc for i in idx})
                        out = motion_batch(pt0.run, pt0.fup, uniq, _StaleView(self.stale))
                        by_per = dict(zip(uniq, out))
                        for i in idx:
                            results[i] = by_per[pts[i].perosc]
                except Exception:  # noqa: BLE001  (a stop of the reference code: run the points in order, to stop at the same one)
                    results = [None] * len(pts)
            ev = 0
            for i, pt in enumerate(pts):
                res = results[i]
                if res is None:  # sequential: the values left by the previous call matter
                    res = gm_rv_fast(pt.run, pt.fup, pt.perosc, common=_StaleView(self.stale))
                self._absorb(res, pt.iaorins)
                RvLoop._write(self._view(pt), res, pt.run, np.float32(pt.perosc), pt.iaorins, pt.isample)
                while ev < len(events) and events[ev][0] <= i + 1:
                    events[ev][1]()
                    ev += 1
        finally:
            self._flushing = False

    def _sum_line_values(self, damp, perosc, amag, rjb, rrup, r, f_ff, rmod, stress):
        """The summary line of one point (`RvLoop._sum_line`) from the values the point had."""
        nu = self.nu_sum
        nu.blank()
        nu.write(" damp, perosc, amag, rjb, rrup, r, f_ff, rmod, stress = ")
        nu.ld(damp, perosc, amag, rjb, rrup, r, f_ff, rmod, stress)
