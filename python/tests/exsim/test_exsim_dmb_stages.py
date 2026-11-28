"""Stage-by-stage comparison of one run with the instrumented Fortran program (stages.txt of run_fortran/<label>).

reference/harness/exsim/make_exsim_stage_src.py inserts dump calls into a copy of exsim_dmb.for. Python collects
the same quantities (run_exsim(stages=...)). Tags, in the order the program computes them: f0, nact, smom, rise, sdep
(subfault quantities), sdist, dpath, dsub, ravg (per site), hyp, hypt, tarr, dely (per hypocentre: sample counts, arrival
times, delays), noise (windowed subfault noise), scal, avamp, wave (subfault series), ints (nsubsource, iFFTsub, ishift,
nhigh: integers), stut, total, total2 (summed series), husid, simsc, psa, fa, accum, nnfa, avgpsa, avgfa, avgpg,
avgavg* and site1 (averaged FAS and PSA).

Tolerance: none. Every stage, the integers and the float32 series, spectra and averages alike, must equal the Fortran
value of the same float32 bit pattern (the dumps use es17.9e3, which round-trips a float32; a NaN equals a NaN). The measured
largest difference is 0 for every stage of all twelve runs. The Python code repeats each REAL operation in the Fortran order
and calls the C-runtime sinf, expf, powf, logf, atanf (smsim.f32math), the correctly rounded cos and sin of the FORK
twiddle factors and the hypotf of cabs.
"""

from collections import defaultdict

import numpy as np
import pytest

from _exrun import FORTRAN, run_python

LABELS = "base papa_on scale_1 scale_3 wind_box dyn_off rise_1 hypo_fixed slip_random lowfreq_avg1 lowfreq_avg2 sites_flag3_move".split()


def _collect(label):
    st = []
    run_python(label, stages=st)
    py = defaultdict(list)
    for t in st:
        py[t[0]].append(np.concatenate([np.atleast_1d(np.asarray(x, dtype=float)).ravel() for x in t[1:]]))
    fo = defaultdict(list)
    for ln in (FORTRAN / label / "stages.txt").read_text().split("\n"):
        if ln.strip():
            tag, *vals = ln.split()
            fo[tag].append(np.array([float(np.float32(float(v))) if ("." in v or "E" in v) else float(v) for v in vals]))
    return py, fo


@pytest.mark.parametrize("label", LABELS)
def test_stages(label):
    py, fo = _collect(label)
    assert set(py) >= set(fo)
    for tag, want in fo.items():
        assert len(py[tag]) == len(want), tag
        for k, (a, b) in enumerate(zip(py[tag], want)):
            assert a.size == b.size, (tag, k)
            assert np.array_equal(a.astype(np.float32), b.astype(np.float32), equal_nan=True), (tag, k)
