"""Faster reading of the Trms4osc tables of a params file (the part of read_params that takes most of the time).

`smsim.params._read_bt12` reads the 2 x 24 KB table files of the random-vibration path with one list-directed read per line.
`read_bt12_fast` converts the whole text at once with numpy. A file in the usual layout (4 header lines, then one row of 11
plain numbers per line) gives the same table as the reference. Any other layout (D exponents, commas, a row that spans lines,
an extra line) is passed to the reference reader. `smsim.fast.drivers.use_fast` installs it in `smsim.params`.
"""

import numpy as np

from .. import params as _params

_ref_read_bt12 = _params._read_bt12


def read_bt12_fast(path):
    """Same Bt12Pars as `smsim.params._read_bt12`, read with numpy for files in the usual layout."""
    try:
        with open(path) as fh:
            lines = fh.read().splitlines()
        nm, nr = (int(t) for t in lines[2].replace(",", " ").split()[:2])
        rows = lines[4:4 + nm * nr]
        if len(rows) != nm * nr or any(len(ln.split()) != 11 for ln in rows):
            raise ValueError("layout")
        a = np.array(" ".join(rows).split(), dtype=np.float64).reshape(nr, nm, 11)
        a32 = a.astype(np.float32).astype(np.float64)  # the reference holds REAL values
        logr = np.log10(a32[:, 0, 1]).astype(np.float32).astype(np.float64)
        c = np.ascontiguousarray(np.transpose(a32[:, :, 2:9], (2, 1, 0)))
        pga = np.ascontiguousarray(a32[:, :, 9].T)
        pgv = np.ascontiguousarray(a32[:, :, 10].T)
        # the reference overwrites m[j] with the value of the last distance row: same values in a regular table
        m = a32[nr - 1, :, 0].copy()
        return _params.Bt12Pars(nm, nr, m, logr, c, pga, pgv)
    except (ValueError, IndexError):
        return _ref_read_bt12(path)
