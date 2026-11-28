"""Python port of D. M. Boore's SMSIM stochastic ground-motion simulation (Fortran 77, version 2026-03-26).

Modules and what they compute (every function names the Fortran routine it ports):

Parameters and run state
    params          read_params: the *.params file, with the Trms4osc tables of the random-vibration method
    paramsio        write_params and banner: the echo of the parameters in a summary file
    constants       pi and 2 pi as Fortran REAL values
Spectrum of ground motion
    source          source moment, stress, corner frequencies (spect_scale) and spectral shape (spect_shape)
    path            finite-fault distance, geometrical spreading, anelastic attenuation Q
    site            crustal amplification, kappa and diminution, Vs30 correction (bjfv1v2f)
    duration        source, path and oscillator durations, Boore-Thompson Drms/Dex and TD/RV factors
    filters         low-cut and high-cut filters in the frequency domain
    response        oscillator, seismometer (poles and zeros, spinsf) and instrument responses
    spectrum        spect_amp, the Fourier amplitude spectrum for one magnitude and distance, and setup_run
    spect32         spect_amp in float32 in the Fortran order with the C-runtime functions (one frequency or an array)
Random-vibration method
    rv              gm_rv, get_motion: peak motion from the spectral moments
    peakfactor      peak factors of Cartwright and Longuet-Higgins and of Davenport / Der Kiureghian
    integrate       Numerical Recipes quadrature (qromb, qmidpnt) and Runge-Kutta (odeint)
Time-domain method
    timedomain      acc_ts, gm_td: simulated acceleration series, peak values, response spectra, SD_sims.out
    window          box and exponential windows, sample counts (get_npts_for_td_calcs)
    fft             four1, realft, avgsq_realft and the Brenner-Claerbout fork
    oscillator      peak response of an oscillator (rdrvaa, rd_calc, icmpmx, rs_calc)
    tdfilter        Butterworth and notch filters, padding and instrument response in the time domain
    rng             ran1 and gasdev with the exact float32 sequence of the Fortran executable
    addnoise        gm_add_noise_td: simulations with added noise and filtering
    fs_td           fs_td: Fourier spectrum of the time series
Input and output
    fortran_io      Fortran Fw.d, ESw.d, Iw, list-directed and FORMAT output, list-directed and internal READ, STOP and PAUSE
    smcio           smc_read and smc_write, the strong-motion record format
    driver_io       helpers of the program drivers: standard periods, loops, file-name text, output files
    util            routines of smsim_util_subs.for: string and field reading, sorting, statistics, distaz, times, locate
    f32math         float32 math that repeats Fortran REAL arithmetic, with the C-runtime powf, expf, logf ... (scalars and arrays)
Programs (the drivers are in the examples folder)
    looprv          core of the random-vibration loop programs (tmrs_loop_rv_drvr_core)
    ratios          ratios_of_loop_program_output
    reff            effective distance program reff and its subprograms (including the ff_subprograms.for versions in ff_subs)
    ff_subs         the versions of dist_3df and zbrent in ff_subprograms.for
    crustal_amps    crustal_amps_interpolate
"""

from .params import Params, Bt12Pars, read_params
from .rng import Rng, iseed_from_seed

__all__ = ["Params", "Bt12Pars", "read_params", "Rng", "iseed_from_seed"]
