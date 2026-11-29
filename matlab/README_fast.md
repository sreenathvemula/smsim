# Fast double-precision SMSIM in MATLAB

The exact MATLAB port (`matlab/+smsim`, `matlab/examples`) reproduces the gfortran build of Boore's SMSIM in single
precision, operation by operation. The fast code in `matlab/+smsim/+fast` and `matlab/examples/fast` computes the same
quantities in double precision on whole arrays, and is the default for users who need speed. It is the MATLAB counterpart of
`python/smsim/fast` (read its `README_fast.md` for the method). The exact code stays as the reference.

## What the fast code replaces

| Exact | Fast | What changes |
|---|---|---|
| `smsim.Rng` gasdev per sample | `smsim.fast.GaussStream` | same ran1 and gasdev sequence, one loop on local variables, 0.1 microsecond per draw |
| `smsim.spect_amp` (single, C-runtime calls) | `smsim.fast.spect_amp` (`smsim.rv_spect_double`) | whole frequency arrays in double |
| `smsim.acc_ts` per simulation (`four1`, `realft`) | `smsim.fast.TdSim`, `acc_ts_batch`, `AccSource` | MATLAB `fft` on all simulations of a batch, spectrum evaluated once |
| `smsim.gm_td` | `smsim.fast.gm_td` | cumulative trapezoids on the batch, durations from one cumulative sum |
| `rs_calc` per period and simulation | `smsim.fast.peak_rd`, `peak_psv` | the Nigam-Jennings recurrence as a linear filter: one `filter` call per period for all simulations |
| `smsim.fs_td` | `smsim.fast.fs_td` | `fft` of the batch |
| `smsim.gm_add_noise_td` | `smsim.fast.gm_add_noise_td` | series from `TdSim`, noise of `ran1(iseed2)` in bulk |
| `smsim.RvLoop` | `smsim.fast.RvLoop` | `point` calls `smsim.rv_gm_fast` |
| `smsim.gm_rv` | `smsim.rv_gm_fast` (existing) | vectorised moments and peak factors |
| `Records.read_reals` (ratios program) | `smsim.fast.NumberRecords` | `sscanf` when every line is plain numbers |

Programs: `matlab/examples/fast/<name>.m` has the inputs, output files and screen messages of `matlab/examples/<name>.m`
for a_ts_drvr, fas_drvr, fas_td_drvr, gm_td_drvr, gm_add_noise_td, gm_rv_drvr, tbl_rv_drvr, tmrsk_loop_rv_drvr,
TSKfromLoop_MRfromFile_rv_drvr, the Sea22 variant, tmrsk_loop_td_drvr, fmrsk_loop_fas_drvr and
ratios_of_loop_program_output. A fast program has the name of the exact one, so put `matlab/examples/fast` on the path
before `matlab/examples` (or `cd` into it) to use it:

    addpath('matlab'); addpath('matlab/examples'); addpath('matlab/examples/fast')   % the last folder added is searched first
    a_ts_drvr('a_ts_drvr.ctl', pwd)      % the fast program

`reff` and `crustal_amps_interpolate` have no fast version: the exact programs take 5 to 140 ms on the test cases (the cost is
the text input and output), against 30 to 60 ms for the start of a gfortran process (`TestFastMisc`).

Example, 1000 simulations of M 6 at 20 km, response spectrum of 5 percent damped oscillators:

    p = smsim.read_params('ena.params', true);
    run = smsim.setup_run(p, 6.0, 20.0, 'rrup', 0);
    grid = smsim.get_npts_for_td_calcs(p, run);
    per = logspace(log10(0.05), 1, 60);
    res = smsim.fast.gm_td(p, run, grid, smsim.fast.new_stream(p), per, 0.05, true, 1, 1000);
    res.pgasim, res.psvsim                       % means over the simulations

## Differences from the Fortran executable

* Time domain, same seed: the series equal the Fortran series to 3e-7 of the peak (single FFT of Fortran against double `fft`).
  The mean squared amplitude that scales the spectrum is summed in single in Fortran, and `TdSim` repeats that sequential
  single sum (`fortran_rounding`, default true), so the series carry the same factor as Fortran's (high by 1e-5 for
  131072 samples).
* The gasdev logarithm is a double logarithm rounded to single. It differs from the C-runtime `logf` by one unit in the last place
  in about 0.1 percent of the deviates, and the noise sample then differs by up to 2 ulp (`GaussStream` against `Rng`:
  10 to 18 samples of 2000 to 19000).
* Oscillator peaks: the recurrence is exact (the acceleration is a straight line between samples). The oscillator parameters are
  rounded to single, as `rdrvaa` does. Oscillators with omega dt below 1e-4 or damping outside 0 to 1 are run by `smsim.rdrvaa`.
* Random vibration: the moments are converged integrals, and Fortran's `odeint` stops at eps_int = 1e-5, so the quantities built on
  deltay differ from Fortran by that error (see `TestRvFast` and `python/smsim/fast/README_fast.md`).
* The fast RV loop evaluates one point at a time (`smsim.fast.RvLoop`), and the Python code batches the points of a loop.
* Not computed: iaorins = 5 (the Fortran branch is commented out) goes to the exact code.

## Measured against the gfortran reference data (2026-11-29, `matlab/tests/TestFast*.m`)

The tolerance of each test is in the class help text, next to the measured maxima.

| Quantity | Largest difference |
|---|---|
| spectra, 38 params files, M 3.5 to 7.5, R 1 to 400 km, 5 instruments | 4.2e-6 (instruments 1.4e-6) |
| TD series, 6 cases, 3 simulations each, fraction of record peak | 3.0e-7 |
| TD PGA, 6 cases | 2.0e-7 |
| response spectrum of the Fortran series 1 | 8.4e-8 |
| gm_td psvsim, psvsimgm, psvsim_std | 6.8e-7, 8.0e-7, 6.8e-6 |
| gm_td saved acceleration, velocity, displacement (fraction of peak) | 2.5e-7, 3.4e-7, 2.3e-4 |
| RV programs, column and summary files | 9e-5 to 1e-3 (gm_rv_drvr dots 5.9e-3, Sea22 4.0e-3, see `TestFastRvPrograms`) |
| a_ts_drvr summary files | equal text; smc series 6.2e-5 of the file peak |
| fmrsk_loop_fas_drvr, tmrsk_loop_td_drvr | 2.9e-7, 7.4e-6 (SD_sims.out of td_longper) |
| gm_add_noise_td, 13 cases | 1.1e-5 (scalars), notch filters 3.0e-4, saved displacement 7e-4 |
| ratios_of_loop_program_output, 35 cases | identical text |

## Speed (seconds, ENA inputs, this machine, 24 cores, other jobs running)

`matlab/benchmarks/bench_fast.m` runs the cases of `python/benchmarks/bench_programs.py`. Fortran is the gfortran -O2 build of
the original source and its time is that of the whole process (about 0.1 s of it is the start of the process on this machine
under load). The MATLAB times are for one call after a warm-up call, files written. The exact times for the two
100-simulation time-domain programs are scaled from 2 simulations.

| Case | gfortran -O2 | exact MATLAB | fast MATLAB |
|---|---|---|---|
| a_ts_drvr, 1 simulation | 0.26 | 2.1 | 0.33 |
| a_ts_drvr, 100 simulations | 1.73 | 40.5 | 1.16 |
| gm_rv_drvr, 100 periods | 0.10 | 13.3 | 0.073 |
| tmrsk_loop_rv_drvr, 243 points | 0.175 | 39.3 | 0.125 |
| TSKfromLoop_MRfromFile_rv_drvr, 232 points | 0.17 | not measured | 0.12 |
| Sea22 loop, 232 points | 0.19 | not measured | 0.12 |
| tbl_rv_drvr, 90 points | 0.10-0.13 | 0.43 | 0.16-0.18 (0.105 called directly) |
| gm_td_drvr, 100 simulations, 91 periods | 0.62 | 31 (scaled) | 1.45 |
| fas_td_drvr, 100 simulations, 91 periods | 0.60 | 51 (scaled) | 1.25 |
| ratios_of_loop_program_output, 576 records | not measured | 4.6 | 0.48 |

The time-domain programs are as fast as the Fortran program, because MATLAB's `fft` and `filter` do the work. Method for the
random-vibration rows: MATLAB time is in-process, best of 7 calls after a warm-up call, files written, `bench_fast.m` with
`GFORTRAN` set; the Fortran time is the whole gfortran -O2 process (best of 3, of which 0.067 s is the start of an empty program),
so the two are not the same thing and the MATLAB start-up of 20 s is not counted. The machine is shared, so repeated runs differ by
10 to 20 percent. The 232-point Tsk and Sea22 cases are the control files of the tests with 27 log-spaced periods, PGV and PGA;
tbl_rv_drvr is `pga_pgv_psa`. Before the batching the same measurements gave 0.22 s (gm_rv_drvr), 0.63 (tmrsk_loop_rv_drvr), 0.51
(Tsk), 1.19 (Sea22) and 0.43 (tbl_rv_drvr).

What changed: `smsim.rv_base_grid` evaluates the ground-displacement spectrum once per magnitude and distance on a fine and a
coarse grid; `smsim.rv_moments_osc` and `rv_moments_gm` give the moments of all periods from it (fine nodes only in a window round
each oscillator frequency, 8.6e-10 from a converged integral); `smsim.rv_motion_osc` (with `rv_cl68_batch`, `rv_pf_batch`) does
the post-processing of all periods in REAL arithmetic as arrays (bit-equal to `motion_from_moments`); `smsim.ffmt_rows` writes the
column lines of a block with one `sprintf`. gm_rv_drvr, and the loop programs where the period is the innermost loop (SKMRT of
tmrsk and Sea22, SKT and KST of Tsk), compute a run of periods (above 0, -1, 0) at once through `smsim.fast.RvLoop.block`. Any other
order or period, a parameter change between points, a message or an out-of-range table uses the one-point-at-a-time code, which gives
the same files (`SMSIM_NO_BLOCK=1` forces it; `TestFastRvPrograms` compares the two). tbl_rv_drvr has a different distance for
every cell (the table gives each period its own h, and rmod comes from a stale magnitude, see the header of the program), so no two
cells share a spectrum. It computes the 15 cells of a table at once with `smsim.rv_moments_cells` (one set of panels for all cells,
the filters and crustal amplification evaluated once, one matrix product for the moments) and `rv_motion_osc` with one run per row.
It is not faster than Fortran: 0.16 to 0.18 s in `bench_fast.m` against 0.10 to 0.13 s (0.105 s when the program is called
directly; the difference is probably the `cd` into the examples folder that the benchmark makes for each call, not checked). What is left is the reading and
echo of the params file (about 20 ms), the six table files and the per-table work of the peak factors.


## Tests

    matlab -batch "addpath('matlab'); results = runtests('matlab/tests','Name','TestFast*'); disp(table(results)); assert(all([results.Passed]))"

| Class | Covers |
|---|---|
| `TestFastSpect` | `smsim.fast.spect_amp` against 38 Fortran spectra files and the instruments |
| `TestFastTd` | `GaussStream`, `TdSim`, `acc_ts_batch`, `AccSource`, `gm_td`, `fs_td`, `peak_rd`, `peak_psv` against the Fortran stage dumps |
| `TestFastNoise` | `gm_add_noise_td` and its example program, 13 Fortran cases |
| `TestFastPrograms` | a_ts_drvr, fas_drvr, fas_td_drvr, gm_td_drvr, fmrsk_loop_fas_drvr, tmrsk_loop_td_drvr against the Fortran files |
| `TestFastRvPrograms` | gm_rv_drvr, tbl_rv_drvr, the three RV loop programs |
| `TestFastMisc` | ratios_of_loop_program_output (35 cases), `NumberRecords`, reff and crustal_amps_interpolate timing |
| `TestFastExtremeAts` | the 158 extreme a_ts_drvr cases, exact and fast |
| `TestFastCloseout` | `trapezoidal_integration`, SMCWrite and SMCRead cases, ran1 and gasdev for clock-sized seeds |
| `TestFastClockSeed` | seed -999: distribution of log PGA, gfortran against MATLAB |
| `TestFastCore` | the `powf` broadcast, `rdrvaa` with damping of 1 and more, `zup_used` of the fast peak factor |

`matlab/tests/FastRef.m` has the helpers (paths, staging of inputs, token comparison with measured maxima).
`matlab/benchmarks/bench_fast.m` times the gfortran executable, the exact program and the fast program.
