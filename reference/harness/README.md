# Fortran harness

Each `test_<name>.for` is a main program that includes the original SMSIM source, calls a routine on
fixed inputs, and writes the results to `../data/`. `build_all.sh` compiles and runs them.

    bash build_all.sh                 # all drivers
    bash build_all.sh test_rng        # one driver

To add a driver, copy `test_rng.for` (single routine) or `test_get_params.for` (several cases):

1. Put your `program` first. Put `include 'td_subs_from_make_file.for'` and
   `include 'smsim_util_subs.for'` last, as `a_ts_drvr.for` does (add other originals as needed).
   `build_all.sh` puts the SMSIM `source_code` folder on the include path.
2. To read COMMON values, write a subroutine that starts with `include 'bt12osc.fi'` and
   `include 'smsim.fi'`. Declare nothing after the include: it contains executable lines.
3. Write outputs to `../data/<driver>_<case>.txt` (the drivers run with this folder as cwd), as
   `name value ...` lines for scalars and arrays. Use `es17.9e3` for REAL so float32 round-trips.
4. Get SMSIM file locations from the environment variable `SMSIM_FORTRAN_DIR` (EXSIM_DMB: `EXSIM_FORTRAN_DIR`, compiler: `GFORTRAN`), not from hard-coded paths. `env.sh` reads these variables and the scripts source it.
5. COMMON values persist between calls in one run. Reset anything a case might inherit.
6. Add `python/tests/test_<module>.py` that loads the file with `tests/_ref.py` and compares.

Compiler flags are `-O0 -ffixed-line-length-none -std=legacy`. Executables go to `build/`.

File names are relative. No file in the repository names a folder of the machine that made it.

- `env.sh` defines a shell function `gfortran` that replaces the command in every script. gfortran stores the file names it is
  given and prints them in run-time error messages, so the function runs the compiler from the repository folder with
  every path relative to it. It reads the original SMSIM and EXSIM sources from copies in `build/smsim_src` and
  `build/exsim_src`, which it makes from `SMSIM_FORTRAN_DIR` and `EXSIM_FORTRAN_DIR`. A message in a recorded run shows
  `reference/harness/build/smsim_src/a_ts_drvr.for`.
- `vendor_inputs.sh` copies Boore's example inputs (`run_ena/ena.params`, its two Trms4osc pars files and
  `params_and_pars_files/`) to `../data/smsim_inputs/`. Scripts and tests read these copies.
- A driver of this folder runs here (`reference/harness`) and names its files `../data/...`. The params files that
  it reads in random-vibration mode (`../data/ena_abs_pars.params`, `../data/variants/rv_*.params`) name the pars files
  `../data/smsim_inputs/run_ena/<name>.pars`. The tests run with this folder as the working folder (`conftest.py`).
  The file `ena_abs_pars.params` keeps its first name, although it holds no absolute path.
- An original program that runs on control files (a_ts_drvr, gm_rv_drvr, FAS_DRVR, the loop programs, the extreme-input
  cases) runs in a folder that holds copies of every input it names, as bare file names. The two pars files are copied
  there for the run and removed afterwards. The tests copy the same files to a temporary folder
  (`stage` in `python/tests/_drv1cmp.py`, `stage_ena_rv_params` in `python/tests/_ref.py`).

A driver with a `<name>.cases` file next to it (`test_spect.cases`, written by `make_spect_cases.py`)
runs once per line as `<name>.exe label params_file`, so that SAVE state (q) does not carry over.
`make_spect_cases.py` builds ena.params variants in `../data/variants/` that switch on each option branch.

Random-vibration drivers: `make_rv_cases.py` writes the params variants and `test_rv.cases` for `test_rv.for`
(run it before `bash build_all.sh test_rv`). `test_rv_units.for` tests the stand-alone routines. 
`build_gm_rv_drvr.sh` compiles the original `gm_rv_drvr.for` and runs it on the control files in
`gm_rv_drvr_ctl/` (answers read from standard input), writing to `../data/gmrv_fortran/`.

Closing-out drivers (each has a build script that compiles the original source with the include path, runs it and
leaves its output in `../data/`; the original sources are never edited, instrumented copies are made in `build/`):

- `build_write_params.sh` runs `test_write_params.for` (banner and write_params after get_params) on every stock params
  file and every variant, with tdflag true and false (`make_write_params_cases.py` lists the cases).
- `build_a_ts_drvr.sh` runs the original `a_ts_drvr.for` on the control files in `a_ts_drvr_ctl/` (written by
  `make_a_ts_ctl.py`), leaving summary and smc files in `../data/ats_fortran/<case>/`. `build_gm_rv_drvr.sh` does the
  same for `gm_rv_drvr.for` and `gm_rv_drvr_ctl/` (including a params file with several dots and a missing-file retry).
- `build_rv_extra.sh` runs `test_rv_extra.for`: the dur4n block of get_motion (a copy of the source with `iflag = 1`),
  osc_crrctn without a branch, iaorins = 3, out-of-table messages, amom_rv, derivs and the get_fup override prompt
  (a copy of the source with the commented lines active).
- `build_closeout.sh` runs `make_closeout_cases.py` (variants `co_*.params`), `test_closeout.for` (spinsf, BJFV1V2F, cubic,
  mean, trapzd, midpnt, qromb, qmidpnt, rkck, rkqs, sort, sort2, Trapezoidal_Integration, SMSIMFAS, q cache, stress
  without a branch, gsprd_freq side effects, SMCWrite with coordinates, SMCRead, ran1 and gasdev for clock-sized
  seeds, iaorins = 5 with a copy of the source in which the spinsf lines are active), `test_params_msgs.for` (messages
  and stops of get_params) and `test_stops.for` (the STOP statements, one process per case, output in `../data/stops/`).
- `build_get_params_variants.sh` dumps the COMMON values that get_params sets for every params variant.
- `make_rv_trace.py [ctl name]` writes an instrumented copy of the RV Fortran (`build/rv_trace/`, original sources only read), runs it
  on a `gm_rv_drvr_ctl` control file and dumps, for every moment integral, the COMMON values that fix the integrand, every
  integrand value with all factors of spect_amp, and every odeint step (x, h, errmax, hdid, hnext, y) to `rvtrace.txt`. The
  Python run of the same control file, logged the same way, has the same values to the last bit.
- `build_all.sh test_ats_stages` also keeps the `SD_sims.out` file that gm_td writes (`../data/ats_<label>_SD_sims.out`).

Extreme-input parity (`extreme/`):

- `extreme/make_extreme_cases.py` writes params variants (`params/x_<label>.params`, ena.params with a few lines replaced), control files
  (`ctl/<program>/<case>.ctl`) and `manifest.tsv` for a_ts_drvr, gm_rv_drvr, FAS_DRVR and tmrsk_loop_rv_drvr. The inputs are physically
  absurd or degenerate: magnitudes -1 to 10.5, distances 0 to 1e5 km, stress, kappa, fmax, Q, spreading exponents, density, velocity,
  site amplification, filters, window, timing and seed parameters at their limits, oscillator periods 1e-4 s to 1e6 s, damping 0 to 5,
  eps_int, zup, amp_cutoff and every osc_crrctn, and malformed control input.
- `extreme/build_extreme.sh [program ...]` compiles the original program and runs every case in a local scratch folder, then copies
  the screen output (`screen.txt`), the exit status (`exit.txt`) and the files the program wrote to `../data/extreme/<program>/<case>/`.
  A run is limited to 90 s.
- `extreme/extreme_units_td.for` and `extreme/extreme_units_rv.for` call single routines (spect_amp and its factors, acc_ts, ran1 and
  gasdev, gm_rv, PF_DK80eq2PDF, DK80eq2PDF, cl68_numrcl_int, get_fup, drms_dex_f and bt12_td_rv_for_pga_or_pgv_f) on extreme arguments,
  one case per process. `extreme/make_units_cases.py` writes `units_cases.tsv` and `extreme/build_units.sh` runs it (30 s per case) and
  merges the output into `../data/extreme/units.json`.
- `extreme/build_ats_grid.sh` (with `make_ats_grid_dbg.py`) compiles a copy of a_ts_drvr that stops after Get_Npts_for_TD_Calcs and writes
  nstart, nstop, npw2, ntaper, te, the source and path durations, fa, fb, am0 and stress for the four dt = 1e-4 cases to
  `../data/extreme/a_ts_grid/<case>.txt` (`python/tests/test_ats_grid_extreme.py`). It found that the M 10 case has one noise sample fewer in Fortran.
- The tests are `python/tests/test_extreme_a_ts_drvr.py`, `test_extreme_rv_drivers.py` and `test_extreme_units.py`, with the shared
  helpers `_extreme.py` and `_extreme_case.py`. A case that depends on undefined behaviour in the Fortran program (an array accessed
  outside its bounds, an uninitialised value) or that gfortran does not finish is skipped with the reason in the test, and the test
  asserts that the Fortran run really crashed or timed out.
