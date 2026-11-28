"""get_npts_for_td_calcs against the original Fortran (reference/harness/test_td_npts.for).

Six params files (ENA and variants with the box window, a low-cut filter that lengthens the pad,
uniform noise and a coarser dt), each at M 3.5, 5, 6, 7.5 and R 1, 20, 100 km. The integer outputs
(nstart, nstop, npw2, ntaper) must be equal; the durations and te use rtol 1e-5.
"""

import numpy as np
import pytest

from _ref import REF, SMSIM, read_name_values
from smsim.params import read_params
from smsim.spectrum import setup_run
from smsim.window import get_npts_for_td_calcs

HARNESS = REF.parent / "harness"
MAGS = [3.5, 5.0, 6.0, 7.5]
DISTS = [1.0, 20.0, 100.0]


def _cases():
    out = {}
    for line in (HARNESS / "test_td_npts.cases").read_text().split("\n"):
        if line.strip():
            label, loc = line.split()
            out[label] = REF / loc.split(":", 1)[1]
    return out


CASES = _cases()


@pytest.mark.parametrize("label", list(CASES))
def test_npts(label):
    p = read_params(CASES[label], tdflag=True)
    d = read_name_values(REF / f"td_npts_{label}.txt")
    for im, m in enumerate(MAGS, 1):
        for ir, r in enumerate(DISTS, 1):
            v = np.array(d[f"npts_{im}_{ir}"], dtype=float)
            run = setup_run(p, m, r, rrup=0.0)
            g = get_npts_for_td_calcs(p, run)
            tag = f"{label} M{m} R{r}"
            assert (g.nstart, g.nstop, g.npw2, g.ntaper) == (v[0], v[1], v[2], v[4]), tag
            np.testing.assert_allclose([g.te, run.rmod, g.dursource, g.durpath, g.durex, g.tshift],
                                       v[[3, 5, 6, 7, 8, 9]], rtol=1e-5, err_msg=tag)
