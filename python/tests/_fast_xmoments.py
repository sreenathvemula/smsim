"""Run the fast code with the spectral moments of the reference (the odeint moments that equal the Fortran moments).

The fast random-vibration code integrates the four moments to 1e-9 or better, Fortran's odeint stops at eps_int and is off by up to
1e-3 to 1e-2 (measured in test_fast_audit_api.py). `reference_moments()` replaces the fast moments by the reference ones inside
`smsim.fast.rv` (periods of one run: `_moments`) and `smsim.fast.cells` (cells of a table: `moments_cells`), so that everything
after the moments is still the fast code. A difference from Fortran that remains with these moments is not caused by the
moment error. One that disappears was.
"""

import copy
from contextlib import contextmanager
from types import SimpleNamespace

import numpy as np


@contextmanager
def reference_moments():
    import smsim.fast.cells as cells_mod
    import smsim.fast.rv as rv_mod
    from smsim.path import const_am0_gsprd
    from smsim.rv import amom_rv
    from smsim.spectrum import RunState

    def periods(run, fup, grid, perosc, damp):
        out = []
        for per in perosc:
            r = rv_mod._run_i(run, float(per))
            out.append([amom_rv(i, r, fup, run.params.eps_int) for i in (0, 1, 2, 4)])
        return np.array(out)

    def cells(p, cs, freq_indep, fup, iaorins, idva, fosc, damp, grid=None, rrup=0.0):
        out = []
        for k in range(cs.amag.size):
            pc = copy.copy(p)
            pc.r_ref = float(cs.r_ref[k])
            gs = const_am0_gsprd(pc, cs.scales[k].am0, float(cs.amag[k]), float(cs.rmod[k]), rrup)
            run = RunState(pc, float(cs.amag[k]), float(cs.rmod[k]), float(cs.rmod[k]), 0.0, rrup, 0.0, float(cs.rmod[k]),
                           cs.scales[k], gs, iaorins, idva, float(fosc), float(damp))
            out.append([amom_rv(i, run, fup, p.eps_int) for i in (0, 1, 2, 4)])
        return np.array(out)

    saved = (rv_mod._moments, cells_mod.moments_cells)
    rv_mod._moments = periods
    cells_mod.moments_cells = cells
    try:
        yield
    finally:
        rv_mod._moments, cells_mod.moments_cells = saved
