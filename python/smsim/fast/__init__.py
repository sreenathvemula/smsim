"""smsim.fast: float64, vectorised ground-motion simulation with the inputs and outputs of the SMSIM programs.

Modules
    rng       GaussStream: the ran1 / gasdev sequence of the Fortran executable in bulk (numba)
    spectrum  spect_amp_fast, disp_chain: Fourier amplitude spectrum on whole frequency arrays
    td        time-domain method: TdSim, acc_ts_batch, gm_td_fast, a_ts_peaks, peak_psv, fs_td_fast
    quad      QuadGrid: Gauss-Legendre quadrature of the spectral moments for all oscillator periods at once
    rv        random-vibration method: rv_spectra, gm_rv_fast, motion_batch, peak-factor functions
    drivers   use_fast(): run the programs of python/examples with these functions
    fmt       ffmt_fast, f_fast, es_fast, strtof_fast, ffmt_table: Fortran output editing and reading without the interpreter
    params    read_bt12_fast: the Trms4osc tables of a params file
    looprv    FastRvLoop: the loops of tmrsk_loop_rv_drvr, TSKfromLoop.MRfromFile.rv_drvr and the Sea22 program, batched
    programs  smsimfas_fast, write_fas_block_fast, fs_td_compat, write_avd_series_fast: fas_drvr, fmrsk_loop_fas_drvr, fas_td_drvr
    addnoise  gm_add_noise_td_fast
    reff      compute_distances_fast: the effective distance of the program reff

Programs. Every SMSIM program of python/examples has a fast path through `use_fast(module)` (or `python run_fast.py <program>`):
a_ts_drvr, fas_drvr, fas_td_drvr, gm_td_drvr, gm_add_noise_td, tbl_rv_drvr, gm_rv_drvr, tmrsk_loop_rv_drvr, tmrsk_loop_td_drvr,
fmrsk_loop_fas_drvr, TSKfromLoop_MRfromFile_rv_drvr, tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params, reff (fast
effective distance), ratios_of_loop_program_output (fast text reading and editing) and crustal_amps_interpolate (the exact code
takes 6 to 14 ms, less than the Fortran process start, so only the fast text editing is applied). Each writes the same files as
the exact program. tests/test_fast_programs.py compares them with the gfortran files.

Example: random vibration, PGA, PGV, PGD and the 5 percent damped response spectrum of an M 6 earthquake at 20 km.

    import numpy as np
    from smsim.fast import read_params, rv_spectra
    p = read_params("ena.params", tdflag=False)          # the RV path also reads the Trms4osc tables
    periods = np.logspace(np.log10(0.05), 1.0, 60)
    out = rv_spectra(p, amag=6.0, r=20.0, periods=periods, damp=0.05)
    out.pga, out.pgv, out.pgd                            # cm/s^2, cm/s, cm
    out.psv, out.psa, out.sd                             # arrays over periods (cm/s, cm/s^2, cm)

Example: time domain, 1000 simulations of one magnitude and distance, 5 percent damped pseudo-velocity spectrum.

    from smsim.fast import read_params, setup_run, get_npts_for_td_calcs, new_stream, gm_td_fast
    p = read_params("ena.params", tdflag=True)
    run = setup_run(p, 6.0, 20.0, rrup=0.0)              # a_ts_drvr leaves rrup = 0
    grid = get_npts_for_td_calcs(p, run)
    res = gm_td_fast(p, run, grid, new_stream(p), per=periods, damp=0.05, nsims=1000)
    res.pgasim, res.psvsim                               # means over the simulations

    from smsim.fast import acc_ts_batch                  # the series themselves, float64, shape (nsims, npw2)
    acc = acc_ts_batch(p, run, grid, new_stream(p), 100)

Example: run an existing program script with the fast numerics (output files unchanged)

    from smsim.fast.drivers import use_fast
    import a_ts_drvr
    with use_fast(a_ts_drvr):
        a_ts_drvr.run("a_ts_drvr.ctl")

numba is used if it is installed (random numbers, oscillator response, a float32 sum). Without it the same code runs in
Python, 20 to 100 times slower for those parts. See README_fast.md.
"""

from ..params import read_params  # noqa: F401
from ..rv import RvCommon, get_fup  # noqa: F401
from ..spectrum import setup_run  # noqa: F401
from ..window import get_npts_for_td_calcs  # noqa: F401
from .quad import QuadGrid  # noqa: F401
from .rng import GaussStream  # noqa: F401
from .rv import RvSpectra, gm_rv_fast, motion_batch, rv_spectra  # noqa: F401
from .spectrum import disp_chain, spect_amp_fast  # noqa: F401
from .td import (TdSim, a_ts_peaks, acc_ts_batch, fs_td_fast, gm_td_fast, new_stream, peak_psv,  # noqa: F401
                 peak_rd)
