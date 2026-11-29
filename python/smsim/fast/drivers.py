"""Run the existing example drivers (a_ts_drvr, gm_rv_drvr, gm_td_drvr, the loop programs) with the fast numerics.

The example programs in `python/examples` call `acc_ts`, `gm_td` and `gm_rv` of the reference modules. `use_fast` replaces
those names, in the modules you pass and in `smsim.looprv`, by the functions of `smsim.fast` with the same signatures, so
every input, output file and printed line of the driver stays as it is and only the numbers come from the fast code:

    import a_ts_drvr, gm_rv_drvr
    from smsim.fast.drivers import use_fast
    with use_fast(a_ts_drvr, gm_rv_drvr):
        a_ts_drvr.run("a_ts_drvr.ctl")

`acc_ts_compat` serves the series one by one from batches (1, 2, 4, ... series, at most `batch_size`), so a driver that calls
acc_ts in a loop gets the batch speed. Use one `Rng` for one magnitude and distance, as every driver does.
"""

from contextlib import contextmanager
from dataclasses import replace

import numpy as np

from .. import fortran_io as _io
from .. import looprv as _looprv
from .. import params as _params
from .. import reff as _reff
from .. import smcio as _smcio
from .. import timedomain as _td
from . import fmt as _fmt
from .params import read_bt12_fast
from .reff import compute_distances_fast
from .smc import series_lines_fast
from .programs import fs_td_compat, smsimfas_fast, write_avd_series_fast, write_fas_block_fast
from .rng import GaussStream
from .addnoise import gm_add_noise_td_fast
from . import tbl as _tbl
from .looprv import FastRvLoop
from .rv import gm_rv_fast, gm_rv_many_fast
from .td import DEFAULT_MAX_BYTES, TdSim, gm_td_fast


def _stream_from_rng(rng):
    if rng.iy != 0 or rng.iset != 0:
        raise RuntimeError("the fast time-domain code needs an Rng that has not been used (one run per Rng)")
    return GaussStream(rng.idum)


def acc_ts_compat(p, run, grid, rng, stages=None):
    """Drop-in for `smsim.timedomain.acc_ts`: the next series of the run, as float32. See the module docstring.

    stages (the dump of intermediate arrays) is only available from the reference: with stages the reference runs.
    """
    if stages is not None:
        return _td.acc_ts(p, run, grid, rng, stages)
    st = getattr(rng, "_fast_td", None)
    key = (id(run), id(grid), id(p))
    if st is None:
        sim = TdSim(p, run, grid, _stream_from_rng(rng), DEFAULT_MAX_BYTES, copy_params=False)
        st = rng._fast_td = {"key": key, "sim": sim, "buf": None, "pos": 0, "next": 1}
    elif st["key"] != key:
        raise RuntimeError("acc_ts_compat: the Rng was used for another run; make a new Rng for each magnitude and distance")
    if st["buf"] is None or st["pos"] >= st["buf"].shape[0]:
        nb = min(st["next"], st["sim"].batch_size())
        st["buf"] = st["sim"].batch(nb)
        st["pos"] = 0
        st["next"] *= 2
    out = st["buf"][st["pos"]]
    st["pos"] += 1
    return out.astype(np.float32)


def gm_td_compat(p, run, grid, rng, per=(), damp=0.05, psvcalc=True, nacc_save=1, nsims=None, sd_sims=None):
    """Drop-in for `smsim.timedomain.gm_td` (same arguments and GmTdResult; float64 arrays). sd_sims writes SD_sims.out."""
    res = gm_td_fast(p, run, grid, _stream_from_rng(rng), per, damp, psvcalc, nacc_save, nsims, copy_params=False)
    if psvcalc and sd_sims is not None:
        _td.write_sd_sims(sd_sims, np.asarray(per, dtype=np.float32), res.psv4.astype(np.float32))
    return res


def _smsim_modules():
    import importlib
    names = ("driver_io", "paramsio", "fs_td", "ratios", "timedomain", "crustal_amps", "reff")
    return [_looprv] + [importlib.import_module(f"smsim.{n}") for n in names]


@contextmanager
def use_fast(*modules, td=True, rv=True, io=True):
    """Replace the slow routines of the given example modules and of the smsim modules they call, then restore them.

    td: acc_ts and gm_td (the series of the time-domain programs). rv: gm_rv. io: the output editing (ffmt, f_, es_, i_ of
    `smsim.fast.fmt`) and the reading of the Trms4osc tables (`smsim.fast.params`).
    """
    core = [_looprv, *modules]
    saved = []

    def patch(m, name, new):
        saved.append((m, name, getattr(m, name)))
        setattr(m, name, new)

    try:
        for m in core:
            for name, new, on in (("gm_rv", gm_rv_fast, rv), ("gm_rv_many", gm_rv_many_fast, rv), ("RvLoop", FastRvLoop, rv),
                                  ("acc_ts", acc_ts_compat, td), ("gm_td", gm_td_compat, td), ("gm_add_noise_td", gm_add_noise_td_fast, td),
                                  ("smsimfas", smsimfas_fast, td), ("fs_td", fs_td_compat, td),
                                  ("write_fas_block", write_fas_block_fast, io), ("write_avd_series", write_avd_series_fast, io)):
                if on and hasattr(m, name):
                    patch(m, name, new)
        if io:
            for m in [*_smsim_modules(), *modules]:
                for name, new in _fmt.REPLACEMENTS.items():
                    if hasattr(m, name):
                        patch(m, name, new)
        for m in modules:
            if rv and getattr(m, "__name__", "") == "tbl_rv_drvr" and hasattr(m, "run_driver"):
                patch(m, "run_driver", _tbl.make_run_driver(m))  # the cells of a table in one pass
        patch(_reff, "compute_distances", compute_distances_fast)  # the effective distance of the program reff
        if io:
            patch(_params, "_read_bt12", read_bt12_fast)
            patch(_io, "strtof", _fmt.strtof_fast)
            patch(_smcio, "series_lines", series_lines_fast)  # the series of the smc files written by a_ts_drvr
        yield
    finally:
        for m, name, old in reversed(saved):
            setattr(m, name, old)
