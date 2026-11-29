# smsim.fast

Float64 numpy and numba implementation of the SMSIM calculations, with the inputs and outputs of the programs in
`python/examples`. The bit-exact float32 package (`smsim`, the example scripts without `use_fast`) stays as the reference. Both
are in the release. The fast code is the default for users. Use the exact code to check a result against Boore's programs or to
repeat a Fortran run to the last digit.

## Programs

Every SMSIM program of `python/examples` has a fast path. `python examples/run_fast.py <program> <arguments>` runs it, or
`with smsim.fast.drivers.use_fast(module): module.run(...)` from Python. The program reads the same input and writes the same files
as the exact script. `tests/test_fast_programs.py` compares every output file with the gfortran file for the cases of the tests
of the exact program, and `tests/test_fast_cli.py` runs `run_fast.py` as a command.

| Program | What the fast path replaces |
|---|---|
| `a_ts_drvr` | `acc_ts` (batched series), text output |
| `gm_td_drvr`, `tmrsk_loop_td_drvr` | `gm_td` (batched series, response spectra, one-pass measures), text output, saved series |
| `fas_td_drvr` | `fs_td` (`fs_td_compat`: batched series, Fourier spectra by numpy FFT), saved series |
| `gm_add_noise_td` | `gm_add_noise_td_fast`: the series, the noise of ran1(iseed2) in bulk, the response spectra and the Fourier spectrum; the filters are the reference routines |
| `gm_rv_drvr` | `gm_rv` for all periods of one magnitude and distance in one call (`gm_rv_many`) |
| `tbl_rv_drvr` | `gm_cells`: all cells of a table (magnitudes and distances of one period) in one pass over arrays of runs (`tbl.py`, `cells.py`) |
| `tmrsk_loop_rv_drvr`, `TSKfromLoop_MRfromFile_rv_drvr`, `tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params` | `FastRvLoop`: the points of the loop are collected and run in batches (one run with all its periods, or runs with one period each in one pass over arrays of runs, `motion_cells`), the lines of both files are written in order, also when Fortran stops at a point |
| `fas_drvr`, `fmrsk_loop_fas_drvr` | `smsimfas` (float64 spectrum on whole frequency arrays), the column lines of one magnitude and distance as whole columns |
| `reff` | `compute_distances_fast`: the subfault distances as arrays, Brent's method on Python floats |
| `ratios_of_loop_program_output` | text reading (`strtof_fast`) and editing only: it does no numerics |
| `crustal_amps_interpolate` | text editing only. The exact program takes 6 to 14 ms, which is less than the start of the Fortran process (19 ms), so it needs no other path |

All programs also use `smsim.fast.fmt` (output editing without the format interpreter) and `smsim.fast.params` (the Trms4osc
tables of a params file read with numpy).

## What it replaces

| Reference | Fast | What changes |
|---|---|---|
| `Rng.gasdev` per sample | `GaussStream` (`rng.py`) | same ran1 / gasdev sequence, compiled loop, 1 ms for 20000 samples |
| `spect_amp` in float32 with C-runtime calls | `spect_amp_fast`, `disp_chain` | whole frequency arrays in float64, 2 ms for 65536 frequencies |
| `acc_ts` per simulation (four1, realft) | `TdSim`, `acc_ts_batch` | numpy real FFT, batches of simulations, spectrum evaluated once |
| `rs_calc` per period | `peak_rd`, `peak_psv` | the same Nigam-Jennings recurrence for all simulations and periods, numba |
| `acc2vd`, `accsqint`, `locate` per simulation | `_measures_kernel` | one numba pass per series: peaks of acc, vel, dis, Arias integral, 5-75 and 5-95 percent durations |
| `odeint` moments per period | `QuadGrid` | Gauss-Legendre panels, all periods at once, graded mesh at the resonance |
| `setup_run`, `gm_rv` per cell of a table | `cells.gm_cells`, `cells.motion_cells` | the spectrum, the four moments, the durations and the peak factor for arrays of runs (magnitude, distance, kappa, stress and Stafford Q of each run), on one grid. 0.07 to 0.4 ms per cell, including the table lines |
| `pf_dk80eq2pdf`, `cl68_numrcl_int` per period | `pf_dk80eq2pdf_batch`, `cl68_batch` | arrays over periods |
| `ffmt`, `f_`, `es_`, `i_`, `strtof` | `smsim.fast.fmt` | the format is compiled once and applied to a record with one `%` operation; tables are formatted by columns |
| `_read_bt12` (Trms4osc tables) | `read_bt12_fast` | one numpy conversion of the whole file (6 ms against 32 ms); other layouts go to the reference reader |

`use_fast` replaces these names in the module you give it and in the `smsim` modules that call them, and restores them on exit.
The functions of the public API (`TdSim`, `acc_ts_batch`, `a_ts_peaks`, `gm_td_fast`, `fs_td_fast`, `rv_spectra`, `motion_batch`)
work on their own copy of the Params. With gsprd option 1 or 2 the spectrum changes `r1_dmb_gsprd` or `r_ref` of the Params (the Fortran
COMMON values), and the reference routines change the object that they are given. The fast functions leave the Params of the caller
as it was, and they accept a Params that a reference run has already changed, which is the state at which the next Fortran call
starts (`tests/test_fast_audit_api.py`, `test_td_entry_points_use_a_copy_of_params`). The drop-ins that `use_fast` installs change the
Params as the reference does, because the next call of the program needs that state.
Where the fast code meets an input it does not handle (NaN or Infinity in an output field, a field that overflows its width,
periods longer than 50 s, damping at or below 1e-6, periods for which the BT tables are out of range, a clock seed, an `Rng` that was
already used) it calls the reference routine, so the program gives the reference result.

## numba

numba is a dependency (`pyproject.toml`). It compiles the ran1 and gasdev loop, the oscillator recurrence, a float32 sum and the
one-pass measures of `gm_td_fast`. Without numba `import smsim.fast` still works, warns once (RuntimeWarning) and runs the same code in
Python, 20 to 100 times slower for those parts. `tests/test_fast_numba_fallback.py` runs a subprocess in which `import numba` fails
and compares its random numbers, series, peak motions and Fourier spectra with the compiled code: the random numbers are identical,
the series and measures agree to 1e-9 and the oscillator peaks to 1.5e-7 (the fallback calls `smsim.oscillator.rdrvaa`, which
rounds its result to float32). The first call of each compiled function in a new Python process loads the compiled code from
`__pycache__` (3 to 5 s for the whole package) or compiles it (once).

## Differences from Fortran that you can see

* Time domain, same seed: records equal the Fortran record to 3e-7 of the peak in the six reference cases and to 4.7e-7 against the
  exact code in the worst case of the random audit (float32 FFT of Fortran against float64, `c06`: M 7.4 at 24 km, 131072 samples).
  The mean squared amplitude that scales the spectrum is summed in float32 in Fortran, which is low by 1e-5 for 131072
  samples. `TdSim(fortran_rounding=True)` (default) repeats that sum. `False` gives the float64 value, and the records
  are then 1.2e-5 lower than Fortran's (all samples by the same factor).
* Geometric spreading options 1 and 2 change COMMON values when the spectrum is evaluated (`r1_dmb_gsprd`, `r_ref`), so that
  simulation 1 of a run has another spectrum than simulations 2 ... The fast code applies the same change in the same order
  (`tests/test_fast_features.py`, against the Fortran `a_ts_drvr` with 4 simulations: the peak accelerations of all four
  agree to the printed digits).
* Fortran's float32 arithmetic is the cause of several differences that are larger than the 1e-7 of the peak between two series
  (`tests/test_fast_audit_float32.py` shows it for each). The Gaussian noise, the window and the spectrum are the same, so a float32 chain of
  the fast method (single precision FFT) differs from its float64 chain as much as Fortran does.
  * Displacement and PGD act on the lowest bins of the spectrum, where the float32 rounding noise of the transform (1e-7 of the series
    peak) is as large as the signal. The displacement series differs by 4.2e-4 of its peak in `gm_td_drvr` c14 (M 3.9 at 5.2 km, the float32
    chain: 8.4e-5) and the PGD by 3.7e-3 in c23 (M 3.1 at 212 km, PGD 1e-5 cm). The float32 integration of Fortran is not the cause: it
    equals a float64 integration of the same series to 5e-8.
  * The pseudo-velocity of an oscillator whose period is close to the record length differs most: 9.1e-6 for 7.6 s in a record of 10 s
    (`gm_td_fast`, case c15). A float32 chain of the fast method gives 9.8e-6. It is not a fault of the fast code.
  * The standard deviation of Fortran is `sqrt(n/(n-1) (sum(x^2)/n - mean^2))` with a float32 mean. When the spread is small against the
    mean, the difference is a cancellation of two nearly equal numbers. The sem/Arias of 2 simulations is 1.44e-3 in Fortran and 1.48e-3
    in the fast code (`fas_td_drvr` c16). The Fortran formula applied to the fast values gives the Fortran number. The error is about
    6e-8 (mean / sd)^2 of the sd.
  * The zero-frequency row of the Fourier-spectra file of `fas_td_drvr` holds the float32 residue of the sum of the series in Fortran (1e-7
    of the largest spectral value) and a float64 residue (1e-16) here. Its ratio columns are ratios of residues. The audit leaves that row
    out.
  * Fortran stops (`ERROR IN FS_TD: fas_td_cabs <= 0`) when its float32 transform returns a bin that is exactly zero. For a bin whose
    amplitude is near the rounding noise of the series the result is a quantised number that is zero with a probability of about
    (noise / amplitude)^2, which a float64 transform cannot reproduce. `fs_td_compat` computes the sum of that ratio squared over
    the bins from the fast series. When it reaches 1e-3 it runs the exact code (`fs_td`), which stops where Fortran does. In
    the 45 audit cases of `fas_td_drvr` the cases c14, c30, c33 and c44 stop in Fortran and now in the fast program too.
* Random vibration: the fast moments are converged integrals. Against an independent scipy `quad` integral (relative tolerance 1e-13)
  they differ by at most 2e-7 in `tests/test_fast_rv.py` and by 2.9e-6 in the worst of the 27 random audit cases (M 4.5 at 16 km,
  `tests/test_fast_audit_api.py`, the graded mesh at the resonance). Fortran's `odeint` stops at eps_int = 1e-5, but its moments
  are off by up to 7.1e-4 in the audit and by 1.4e-3 for PGD at 3000 km (5e-3 at 12000 km, 1e-2 with eps_int = 1e-3). The fast and Fortran
  values of psv, PGA and the other peaks differ by that error, amplified in deltay, the number of extrema and the peak factor.
  Two tests show per case that the moment error is the whole difference. In `test_rv_fast_vs_exact` the fast code after the moments, fed with
  the moments of the reference, reproduces the reference result to 3.2e-6 in all 31 cases. In `test_fast_with_reference_moments_vs_fortran`
  the programs run with the reference moments and every file of every random case of the four RV programs (the cases c with eps_int = 1e-5 and the cases l with
  eps_int = 1e-3 and 1e-4) is then within one printed unit, apart from the column of the Cartwright and Longuet-Higgins factor below.
* `pk_cl_eq68` (Cartwright and Longuet-Higgins) differs from Fortran by up to 8.9e-4 (6.6e-4 in the loop programs, 6.0e-4 in the earlier
  tests): Fortran evaluates it in float32 with a cancellation. It is the one column that the reference moments do not remove.
  `gmsim`, which uses DK80 eq. 2, does not have it.
* The block that the shipped Fortran switches off (`dur4n_block`, durations of the rms in place of the excitation duration in the
  number of extrema) is computed when `dur4n_block=True` (`gm_rv_fast`, `motion_batch`, `motion_from_moments_fast`). It is ynull otherwise,
  as in the shipped program. The WWSSN short-period branch `iaorins = 5` (h = 17.1 spinsf), which the Fortran source has commented
  out, is computed by `spect_amp_fast(f, run, spinsf_branch=True)`. Both are tested against Fortran runs with the code switched on.
* The effective distance of `reff` is the root of Brent's method on float64. It agrees with the Fortran value to the printed digits in
  all 38 cases.

## Measured against the gfortran reference data (2026-11-29, `tests/test_fast_*.py`)

Relative differences of tokens that differ from the Fortran token by more than 1.001 units of its last printed digit.
Series and Fourier spectra are measured against the largest value of the column.

| Quantity | Max relative difference |
|---|---|
| spectra, 38 params files, M 3.5 to 7.5, R 1 to 400 km, 5 instruments | 4.2e-6 (instruments 1.4e-6) |
| TD records, 6 cases, 3 simulations each, fraction of record peak | 3.0e-7 (velocity 3.4e-7, displacement 2.3e-4). Fast against exact in the random-parameter audit (`tests/test_fast_audit_api.py`): 4.7e-7 for M 7.4 at 24 km, 131072 samples |
| TD PGA, 6 cases | 2.0e-7. `gm_td_fast` against exact in the random audit (30 cases), worst cases: PGA 2.9e-7 (c19), PGV 2.6e-7, PGD 2.0e-4 (c21), psv 9.1e-6 (c15: 7.6 s oscillator in a record of 10 s, float32 rounding of Fortran, see above) |
| TD psv of one record, response spectrum of the 3 simulations | 1.2e-7, 8e-7 |
| RV code after the moments, fed with Fortran moments | gmsim 3.1e-6 |
| RV PGA, PGV, oscillator gmsim, 306 cases (eps_int = 1e-5) | 1.6e-4 (PGD at 3000 km: 6.1e-4). Random audit against the exact code (31 cases), worst cases: psv 2.8e-3 (c24: osc_crrctn 5, M 5.6 at 7 km, damping 0.02), PGA 6.2e-4 (c15), PGD 3.2e-4 (c16), PGV 1.7e-4 (c31). With the reference moments in place of the fast ones: 3.2e-6 in every case |
| RV moments, fast against Fortran | 1.4e-3 (PGD at 3000 km), otherwise 2.5e-4. In the random audit the Fortran moments are off by up to 7.1e-4 |
| RV moments, fast against an independent scipy `quad` integral | 2e-7 (`test_fast_rv.py`), 2.9e-6 in the random audit (27 cases) |
| `fs_td_fast`: frequencies, last spectrum, E(fas), sqrt(E(fas^2)), 10^E(log fas), 3 cases | 1.0e-5, 3.3e-5, 2.9e-5, 2.9e-5, 5.0e-7 |
| `fs_td_compat`: PGA, PGV, PGD, Arias intensity, standard deviations, response spectra, 3 cases | 1.2e-5, response spectra 1.1e-7 |
| `iaorins = 5` (spinsf) and iaorins 1 and 5 as shipped | 2.4e-7, 1.9e-7 |
| `dur4n` block from Fortran moments, 48 runs: ane, anz, pk_rms_dk_2, pk_dk_2, Cartwright and Longuet-Higgins | 1.3e-7, 1.3e-7, 2.0e-7, 2.0e-7, 7.8e-5 |
| `dur4n` whole path (own moments) against the exact `gm_rv(dur4n_block=True)` | 1.4e-5 (ena_osc4), 7.4e-4 (ena_osc1) |
| gsprd options 1 and 2, TD, 4 simulations against Fortran `a_ts_drvr` | peaks equal to the printed digits, series 9.4e-6 and 2.1e-5 of the peak |

| Program (files compared) | Tables | Series and Fourier spectra |
|---|---|---|
| `a_ts_drvr` (9 cases) | every number within 1 printed unit | 6.2e-5 (smc files) |
| `gm_rv_drvr` (5 cases) | column files within 1 printed unit; summaries 9.3e-5, 5.9e-3 for PGD of M 5 at 12000 km | |
| `tbl_rv_drvr` (8 cases) | 9.96e-4 (re-measured with the cells code) | |
| `tmrsk_loop_rv_drvr` (19 cases) | 5.9e-4 | |
| `TSKfromLoop_MRfromFile_rv_drvr` (12 cases) | 3.5e-4 | |
| `tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params` (8 cases) | 4.0e-3 (columns `dk-delta` and `avib_lp99`, which amplify the moment error) | |
| `gm_td_drvr` (8 cases) | 2.1e-6 | 4.4e-5 (saved series) |
| `fas_td_drvr` (8 cases) | every number within 1 printed unit | 4.4e-5 (saved series, Fourier spectra) |
| `tmrsk_loop_td_drvr` (14 cases) | 7.4e-6 | |
| `fas_drvr` (8 cases) | 2.6e-6 | |
| `fmrsk_loop_fas_drvr` (9 cases) | 3.6e-7 | |
| `gm_add_noise_td` (13 cases) | peaks, durations, Arias 3.0e-4, response spectra 1.1e-5 | acc 5.4e-7, vel 8.1e-6, dis 6.9e-4 (of the unfiltered peak), Fourier spectrum 1.2e-6 |
| `reff` (38 cases) | every number within 1 printed unit | |
| `ratios_of_loop_program_output` (35 cases), `crustal_amps_interpolate` (51 cases) | identical text | |

Cases in which Fortran itself stops (a wrong date, a missing file, an invalid option) end with the same stop and message in the fast
program (`STOPS` of the loop programs, `r_badprog`, `r_baddate` ...) and the same files.

## Speed (milliseconds, this machine, 24 cores, 2026-11-29)

`python/benchmarks/bench_fast.py` runs every program on the same input with the gfortran -O2 executable (built from the original
sources), the exact Python and the fast Python, and writes the table. Times are the best of 3 runs.

* Fortran: the time of the whole process. Starting a gfortran process on this machine takes 19.5 ms (an empty program), so the
  column `fast / (Fortran - start)` compares the fast Python with the Fortran time without that start. It is left out where the
  difference is below 3 ms.
* Python: in process after one warm-up call, so the start of Python, the imports and the load of the numba cache are not in the
  time. The reading of the inputs and the writing of the output files are in it. `fast, whole process` is a fresh interpreter, the
  imports and the load of the compiled code included (measured for the first case of each program): it takes 4 to 6 s (one run: numpy 0.4 s, scipy 2.3 s, numba 0.8 s, `smsim.fast` 1.1 s, the first call of the
  compiled functions 0.6 s) and is paid once per process.
* The exact Python is from a separate run (the first of two). The exact a_ts_drvr with 1000 simulations is the time of 10
  simulations times 100. A dash means it was not timed (it takes minutes).
* Other test runs shared the machine during the measurement. The repetitions of one case differ by 10 to 20 percent.

Larger cases (ENA inputs, the numerics take the time):

| Program, case | gfortran -O2 | exact Python | fast Python | fast / Fortran | fast / (Fortran - start) | fast, whole process |
|---|---|---|---|---|---|---|
| `a_ts_drvr` ENA 131072 samples, 1 simulation | 137 | 395 | 37.5 | 0.27 | 0.32 | 6213 |
| `a_ts_drvr` ENA 131072 samples, 100 simulations | 1434 | 18409 | 433 | 0.30 | 0.31 | - |
| `a_ts_drvr` ENA 131072 samples, 1000 simulations | 13137 | 193695 | 3477 | 0.26 | 0.27 | - |
| `gm_rv_drvr` ENA 100 periods, M 6 R 20 | 59.3 | 7677 | 36.2 | 0.61 | 0.91 | 4707 |
| `gm_rv_drvr` ENA 6 periods, 2 M and R | 37.6 | 1184 | 20.4 | 0.54 | 1.13 | - |
| `tmrsk_loop_rv_drvr` 27 T x 3 M x 3 R = 243 points | 104 | 20060 | 93.0 | 0.90 | 1.10 | - |
| `gm_td_drvr` ENA 100 simulations, 91 periods | 343 | - | 81.2 | 0.24 | 0.25 | - |
| `fas_td_drvr` ENA 100 simulations, 91 periods | 350 | - | 105 | 0.30 | 0.32 | - |
| `tmrsk_loop_td_drvr` ENA 100 simulations, 9 T x 3 M x 3 R x 2 k0 x 2 stress | 3907 | - | 1779 | 0.46 | 0.46 | - |
| `tbl_rv_drvr` 3 M x 20 R x (pga, pgv, 4 periods) | 110 | - | 67.5 | 0.62 | 0.76 | - |

Cases of the tests (the control files of `reference/harness`, which the file tests compared with Fortran; a few milliseconds of numerics, so the
process start of Fortran is a large part of its time):

| Program, case | gfortran -O2 | exact Python | fast Python | fast / Fortran | fast / (Fortran - start) | fast, whole process |
|---|---|---|---|---|---|---|
| `fas_drvr` ind_freq_psv | 31.3 | 81.3 | 14.1 | 0.45 | 1.20 | 5370 |
| `fas_drvr` log_freq_psv | 29.3 | 32.5 | 15.7 | 0.54 | 1.61 | - |
| `fas_td_drvr` ind_psv_avd | 129 | 394 | 82.7 | 0.64 | 0.76 | 5178 |
| `fas_td_drvr` std91_pavd | 66.8 | 209 | 31.7 | 0.47 | 0.67 | - |
| `fas_td_drvr` wna_log | 61.9 | 125 | 26.2 | 0.42 | 0.62 | - |
| `gm_td_drvr` ind_psv_avd | 91.9 | 255 | 42.2 | 0.46 | 0.58 | 6344 |
| `gm_td_drvr` std91_pavd | 44.6 | 151 | 17.2 | 0.39 | 0.69 | - |
| `gm_td_drvr` wna_log | 39.4 | 74.8 | 12.1 | 0.31 | 0.61 | - |
| `tbl_rv_drvr` pga_pgv_psa | 56.4 | 5889 | 24.2 | 0.43 | 0.68 | 4741 |
| `tbl_rv_drvr` psa_cgs_src11 | 42.5 | 2447 | 12.1 | 0.28 | 0.56 | - |
| `fmrsk_loop_fas_drvr` fas_freq_ind | 31.7 | 49.2 | 11.0 | 0.35 | 0.90 | 4559 |
| `fmrsk_loop_fas_drvr` fas_period_log | 36.2 | 25.2 | 8.5 | 0.24 | 0.51 | - |
| `tmrsk_loop_td_drvr` td_basic | 537 | 8752 | 241 | 0.45 | 0.47 | 5515 |
| `tmrsk_loop_td_drvr` td_full | 200 | 2159 | 75.1 | 0.38 | 0.42 | - |
| `tmrsk_loop_rv_drvr` sktmr_less | 39.7 | 2283 | 28.6 | 0.72 | 1.42 | 4568 |
| `tmrsk_loop_rv_drvr` perosc_all_full | 32.8 | 424 | 14.8 | 0.45 | 1.12 | - |
| `TSKfromLoop_MRfromFile_rv_drvr` tsk_skt | 38.8 | 1167 | 19.0 | 0.49 | 0.99 | 4538 |
| `TSKfromLoop_MRfromFile_rv_drvr` tsk_perosc | 35.6 | 673 | 20.3 | 0.57 | 1.27 | - |
| `tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params` sea_sktrm | 52.1 | 4145 | 47.4 | 0.91 | 1.52 | 4257 |
| `tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params` sea_skmrt | 38.0 | 1546 | 30.3 | 0.80 | 1.65 | - |
| `reff` wc_s | 24.5 | 65.9 | 4.3 | 0.18 | 0.87 | 4211 |
| `crustal_amps_interpolate` ca_01 | 23.5 | 5.7 | 4.9 | 0.21 | 1.23 | 4343 |
| `crustal_amps_interpolate` ca_07 | 24.2 | 3.1 | 1.7 | 0.07 | 0.38 | - |
| `ratios_of_loop_program_output` r_rv_full | 26.8 | 69.0 | 9.8 | 0.37 | 1.35 | 4012 |
| `ratios_of_loop_program_output` r_td | 30.7 | 45.0 | 7.4 | 0.24 | 0.66 | - |
| `ratios_of_loop_program_output` r_fas_a | 38.6 | 104 | 22.5 | 0.58 | 1.18 | - |

Reading the tables.

* The fast Python is faster than the Fortran program (whole process) in every case listed here. `tbl_rv_drvr` was 1.5 to 8 times slower
  when every cell was a separate run. `cells.py` now computes the cells of one table together, and the Sea22 and loop programs run
  runs with one period each in one pass (`motion_cells`). Sea22 `sea_sktrm` is the closest: 0.91 (a repeat on a loaded machine
  gave 0.69). The other rows of the tables above were measured before this change and not repeated.
* Compared with the Fortran time without its process start, `tbl_rv_drvr` is below 1 (0.56 to 0.76), and `sea_sktrm` is 1.52.
* Without the 19.5 ms that Fortran needs to start, the fast Python is slower than Fortran in 15 of the 36 cases (`fast / (Fortran -
  start)` above 1): the cases where the numerics take a few milliseconds and the fixed work of the Python program (reading the params
  files, the set-up of the run, formatting the files) exceeds them. Fortran does that work too, so this comparison is the harsher one.
* `crustal_amps_interpolate` takes 1.7 to 4.9 ms in Python, less than the start of the Fortran process: the exact code was already fast
  enough and its fast path is only the text editing. The exact `ratios_of_loop_program_output` (45 to 104 ms) and `reff` (66 ms) were
  slower than Fortran and are faster with the fast text reading (ratios) and the vectorised effective distance (reff).

Reproduce with `python/benchmarks/bench_fast.py --cold`. `--quick` skips the 1000-simulation case and `--no-exact` the exact Python.

## Random audit claims (`tests/test_fast_audit.py`, 2026-11-29)

Per program and kind of file, the largest relative difference of tokens beyond 1.001 printed units over the audit cases, with the cause.
The tests use these values (`CLAIM`, `LOOSE`, `XM`). The exact port equals Fortran in these cases, so fast against exact gives the same numbers.

| Program | tables (sum, tbl) | column files | cause |
|---|---|---|---|
| `a_ts_drvr` | 1 unit | smc 3.8e-5 | float32 FFT |
| `gm_rv_drvr` | sum 3.5e-2 | 7.0e-3 | moment error of odeint, amplified; with the reference moments col 0, sum 8.9e-4 (eq. 6.8 column) |
| `tbl_rv_drvr` | tbl 3.6e-3 (cases l: 1.4e-2) | | moment error (3.8e-3 in the worst cell), with the reference moments 0 |
| `tmrsk_loop_rv_drvr`, `TSKfromLoop_..` | 1 unit | 1.3e-2, 8.8e-3 | moment error, 6.6e-4 with the reference moments (eq. 6.8 column) |
| `gm_td_drvr` | sum 3.7e-3 | 4.2e-4, SD_sims 2.0e-5 | float32 noise in the double integral |
| `fas_td_drvr` | sum 2.8e-2 | 7.1e-3 | float32 standard deviation, noise in the tail |
| `tmrsk_loop_td_drvr` | 1 unit | 7.0e-6 | float32 FFT |
| `fas_drvr`, `fmrsk_loop_fas_drvr` | 1 unit | 0, 2.7e-6 | float32 |

Cases with eps_int = 1e-3 and 1e-4 (names l00 ...) are claimed with their own maxima: gm_rv sum 0.82, col 6.1e-2, and integer columns of the
peak-factor rule (na 40 against 80) in the loop programs. With the reference moments they are within 2.8e-4.
