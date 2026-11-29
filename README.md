# smsim: Python and MATLAB ports of SMSIM and EXSIM_DMB

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24640975.svg)](https://doi.org/10.5281/zenodo.24640975)

This repository holds Python and MATLAB ports of two Fortran programs by David M. Boore. SMSIM (version 2026-03-26) simulates ground motion from a stochastic point source. It gives Fourier amplitude spectra, peak ground motion and response spectra by random-vibration theory, and acceleration time series with their peak values and response spectra. EXSIM_DMB (version 2024-09-25) is Boore's version of EXSIM, a stochastic finite-fault method that sums the records of many subfaults. The ports read the same input files as the Fortran programs and reproduce their output files. Every output file was compared with the file of a gfortran build of the original source.

SMSIM, M 6.0 at 20 km (ENA parameters, fixed seed): the Python acceleration series against the Fortran series. The largest difference is 5.4e-5 of the PGA, the rounding of the 5 printed digits in the .smc file.

![SMSIM: Python against Fortran](figures/compare_td_m6.png)

EXSIM_DMB, Boore's sample run (M 7.0, site 1): the acceleration series and the average PSA of the Python port equal the Fortran output to every printed digit.

![EXSIM_DMB: Python against Fortran](figures/compare_exsim_run_check.png)

## Install

The code needs Python 3.9 or later (`requires-python` in `python/pyproject.toml`), numpy, scipy and numba.

```
git clone https://github.com/sreenathvemula/smsim
cd smsim
pip install numpy scipy numba
pip install ./python
```

With a conda environment, activate it before running the code. A conda numpy built on MKL loads its linear-algebra library from the environment's `Library/bin` folder, which is on PATH only in an activated environment. Without it, `numpy.linalg` stops the process.

The command installs the packages `smsim` (with its subpackage `smsim.fast`) and `exsim`. It does not install the example scripts in `python/examples/`. These add their parent folder to `sys.path` themselves, so they run from a clone without installation.

Fast path: see python/smsim/fast/README_fast.md

The fast code is the default for users. The packages `smsim` and `exsim` hold the exact code (see "Fast code and exact code").

### SMSIM: minimal use

The params file is an SMSIM params file such as `ena.params` from Boore's distribution. The example below computes the Fourier amplitude spectrum at three frequencies and one simulated acceleration series for M 6 at 20 km. It follows the sequence that `examples/a_ts_drvr.py` uses.

```python
import numpy as np
from smsim.params import read_params
from smsim.spectrum import setup_run, spect_amp
from smsim.window import get_npts_for_td_calcs
from smsim.timedomain import acc_ts
from smsim.rng import Rng, iseed_from_seed

p = read_params("ena.params", tdflag=True)      # tdflag=True reads the time-domain lines
run = setup_run(p, 6.0, 20.0, rrup=0.0)         # amag, r (km); the state of one magnitude and distance
fas = spect_amp(np.array([0.1, 1.0, 10.0]), run)    # Fourier amplitude spectrum at these frequencies (Hz)

grid = get_npts_for_td_calcs(p, run)            # sample counts and the length of the series
rng = Rng(iseed_from_seed(p.seed))              # one generator for all simulations of a run
acc = acc_ts(p, run, grid, rng)                 # acceleration series, float32, cm/s^2
```

The program drivers take the same input as the Fortran programs. The control file or the answers to the prompts are the ones that the Fortran program reads. Run them from the folder that holds the control and params files.

```
python python/examples/a_ts_drvr.py a_ts_drvr.ctl --outdir out
python python/examples/gm_rv_drvr.py < gm_rv_drvr_answers.txt
```

`a_ts_drvr.py` takes the control file name as an argument. `gm_rv_drvr.py` reads the answers to the prompts of the Fortran program from standard input, or from a file given as an argument. Random-vibration peak motion for one run is available from `smsim.rv.gm_rv(run, fup, perosc)`, with `fup` from `smsim.rv.get_fup(fm, akappa, amp_cutoff)`.

### EXSIM_DMB: minimal use

```python
from exsim.params import read_params
from exsim.simulate import run_exsim

p = read_params("exsim_dmb.params")             # params file; the amplification files it names are read too
run_exsim(p, outdir="out")                      # writes <stem>_parameters.out, _h_f0.out, _distances_psa.out ...
```

The same run from the command line:

```
python python/examples/exsim_dmb.py exsim_dmb.params --outdir out
```

Without the params file argument, the script asks for the file name on standard input, as the Fortran program does. The names of the files written are listed in the docstring of `exsim.simulate.run_exsim`.

## Fortran programs and Python scripts

Each script is in `python/examples/`. The module list of each package is in the docstring of `python/smsim/__init__.py` and `python/exsim/__init__.py`.

| Fortran program | Python script | What it does |
|---|---|---|
| a_ts_drvr | a_ts_drvr.py | Simulated acceleration time series for one magnitude and distance, with a summary file and `.smc` files |
| gm_rv_drvr | gm_rv_drvr.py | PGD, PGV, PGA and response spectra by random-vibration theory |
| gm_td_drvr | gm_td_drvr.py | PGA, PGV, PGD, Arias intensity, durations and response spectra from time-domain simulations |
| fas_drvr (FAS_DRVR.FOR) | fas_drvr.py | Fourier amplitude spectra of the stochastic model at chosen frequencies |
| fas_td_drvr | fas_td_drvr.py | Fourier spectra, peak values and response spectra from time-domain simulations |
| tbl_rv_drvr | tbl_rv_drvr.py | Tables of random-vibration PGA, PGV or response spectra against distance and magnitude |
| tmrsk_loop_rv_drvr | tmrsk_loop_rv_drvr.py | Random-vibration motion for loops over period, magnitude, distance, kappa_0 and stress |
| tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params | tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params.py | The loop driver for the Sea22 Q model, run for many samples of the Q parameters |
| TSKfromLoop.MRfromFile.rv_drvr | TSKfromLoop_MRfromFile_rv_drvr.py | Random-vibration motion with magnitude and distance pairs read from a file, and loops over period, kappa_0 and stress |
| tmrsk_loop_td_drvr | tmrsk_loop_td_drvr.py | Time-domain PGA, PGV and response spectra for loops over kappa_0, stress, magnitude and distance |
| fmrsk_loop_fas_drvr | fmrsk_loop_fas_drvr.py | Fourier amplitude spectra for loops over kappa_0, stress, magnitude, distance and frequency |
| ratios_of_loop_program_output | ratios_of_loop_program_output.py | Ratios of two column files written by the same loop program |
| reff | reff.py | Effective distance of a finite fault for a list of sites |
| crustal_amps_interpolate | crustal_amps_interpolate.py | Interpolation of a crustal amplification table to chosen frequencies |
| EXSIM_DMB (exsim_dmb.for) | exsim_dmb.py | Finite-fault stochastic simulation with subfaults, hypocentre loops and response spectra |
| none (gm_add_noise_td.for has no main program) | gm_add_noise_td.py | A driver of our own design for the subroutine gm_add_noise_td. It has no Fortran counterpart to match |

## Validation

The reference results come from gfortran builds of the original Fortran sources. The original files are never edited. Where a test needs an instrumented program, it uses a copy. The exact code is bit-exact against these builds: the files, the printed tokens and the float32 values of the units tested are equal. The exceptions are listed under "Precision and platforms", and the tolerances of each comparison are in `python/COVERAGE.md` and `python/COVERAGE_exsim.md`.

- Subprograms. Every subprogram has at least one unit test that calls the Fortran routine and the Python function on the same inputs. This includes every option branch of the params reader. `python/COVERAGE.md` (SMSIM) and `python/COVERAGE_exsim.md` (EXSIM_DMB) list each routine with its Python function and tests. `test_coverage.py` and `test_exsim_coverage.py` check these tables against the Fortran sources.
- Programs. For every program, the output files of the Python run are compared token by token with the output files of the Fortran run. Date, time and elapsed-time values are excluded. Summary files include the echo of the params file.
- Stages. Stage tests compare the time-domain pipeline step by step with an instrumented copy of the Fortran: the random sequence, the Gaussian noise, the windowed noise, its spectrum, the scaled spectrum, the acceleration series and the response spectrum. A trace of the random-vibration moment integrals compares every integrand value and every integration step.
- Extreme input. Parity tests give both programs absurd or degenerate input: magnitudes from -1 to 10.5, distances up to 1e5 km, extreme stress, kappa, Q, spreading exponents, filters, timing and seed parameters, and malformed control files. About 280 such cases exist for EXSIM_DMB. The Python version must give the same screen text, the same files, and NaN, Infinity or a stop in the same places as the Fortran. A case where the Fortran program depends on undefined behaviour (an array index out of bounds, an uninitialised variable) or does not finish is skipped. The test records the reason and checks that the Fortran run really failed.
- Random seeds. A fixed seed reproduces the Fortran sequence exactly, because `ran1` and `gasdev` use the integer state and the float32 operations of the Fortran. A seed of -999 starts the generator from the clock, as in Fortran. The Fortran clock count cannot be reproduced, so these runs are checked statistically.

The suite holds several thousand tests.

## Fast code and exact code

The package holds two implementations. The fast code (`smsim.fast`, see `python/smsim/fast/README_fast.md`) is the default for users. It computes in double precision with vectorised numpy and scipy routines. The exact code (`smsim`, `exsim` and the example scripts) reproduces the Fortran programs bit for bit and is slow. Use it to check a result against Boore's programs or to repeat a Fortran run exactly.

The exact code is slow for these reasons.

- Each REAL operation is rounded to float32 in the order of the Fortran, so the code works on scalars and small arrays and cannot use float64 array routines.
- The C-runtime math functions (`powf`, `expf`, `sinf` and others) are called through ctypes one value at a time.
- The Numerical Recipes FFT and the float32 adaptive integrator run as Python loops instead of numpy routines.
- The random sequence of `ran1` and `gasdev` is generated one value at a time, as the exact sequence requires.

Measured on one Windows machine, with the same inputs for both programs:

| Run | Fortran (gfortran) | Exact Python |
|---|---|---|
| `a_ts_drvr`, 100 simulations | 1.3 s | 29.8 s |
| `gm_rv_drvr`, logsp case | 0.23 s | 2.2 s |

Speed of the fast code, measured on the same machine against gfortran -O2 builds of the original sources (times in milliseconds; Fortran is the whole process, including a process start of 19.5 ms; Python is in process, without the 4 to 6 s that a new Python process needs for its imports and the numba cache). The fast code is faster than the Fortran program in 32 of the 36 cases measured and slower in `tbl_rv_drvr` (1.5 to 8 times) and in one case of the Sea22 program (1.45 times). `python/smsim/fast/README_fast.md` has the table of all 36 cases and the accuracy of every program.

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
| `tbl_rv_drvr` 3 M x 20 R x (pga, pgv, 4 periods) | 118 | - | 944 | 8.03 | 9.63 | - |

Reproduce with `python/benchmarks/bench_fast.py`.

## Precision and platforms

The Fortran executable calls the C runtime for `powf`, `expf`, `logf`, `sinf`, `cosf`, `atan2f` and similar functions. A REAL exponent, including `x**2.`, is a `powf` call, whereas an integer exponent (`x**2`) is a product. The C functions are not always correctly rounded. They differ from the correctly rounded float32 value by one unit in the last place for about one argument in a thousand. In both exact packages (`smsim` and `exsim`) the port calls the same functions through `smsim.f32math`. On Windows it loads `ucrtbase.dll` with ctypes, and the results then equal the gfortran results bit for bit in the tests. On other platforms the port calls `libm`. The values can then differ in the last bit, and the tests that require exact equality can fail by 1 ulp. Setting the environment variable `SMSIM_NO_CRT=1` forces the fallback on any platform. The fallback rounds a float64 result once to float32. The same fallback applies if the C library cannot be loaded.

The reference data were produced with gfortran on Windows. Bit-exact agreement has been checked only there.

Some parts of the exact SMSIM code are not bit-exact. The peak factors computed after the moments (`cl68_numrcl_int` and `pf_dk80eq2pdf`) are in float64 and differ from the Fortran by up to 7e-7 in the peak motions. The exact EXSIM_DMB code is bit-exact: its summed series, Fourier amplitudes, response spectra and every printed token equal the Fortran output (`python/COVERAGE_exsim.md`, "Tolerances and behaviour"). The fast code agrees with the Fortran reference data within the tolerances stated in its own documentation.

## Deliberate differences from the Fortran

- No fixed array sizes. Tables, numbers of sites, spreading segments, frequencies, subfaults, samples and string lengths follow the input. Examples are crustal amplification tables above 2000 points, more than 10 spreading segments, more than 3000 sites in EXSIM_DMB, and series longer than the Fortran buffers. Each limit that was removed has a test that runs an input beyond it and compares the result with an equivalent input inside the Fortran size.
- Strings and file names are not truncated to the Fortran lengths. Leading and trailing blanks are removed as the Fortran `trim_c` does.
- Site numbers above 999 in EXSIM_DMB get their own files. Fortran prints `***` for these and writes all of them to the same file name.
- Fortran undefined behaviour is not reproduced. Where Fortran reads or writes outside an array or uses an uninitialised value, the port raises ValueError or EOFError, or the case is excluded from the parity tests. Fortran `STOP` statements raise an exception after printing the same message and closing the files. A Fortran `PAUSE` prints its message and raises an error.
- The program drivers take the control file name or the answers to the prompts as arguments, and some do not print the prompts or the screen messages written during loops.
- A seed of -999 uses the Python clock.
- The driver for `gm_add_noise_td` is of our own design, because the Fortran source has no main program.

`python/COVERAGE.md` (section "Reproduced Fortran behaviour") and `python/COVERAGE_exsim.md` (sections "Tolerances and behaviour" and "Fortran array limits and buffer lengths") give the full list.

## Running the tests

```
pip install pytest
python -m pytest python/tests -q                       # SMSIM and EXSIM_DMB
python -m pytest python/tests/exsim -q                 # EXSIM_DMB only
```

Run the commands from the repository root. Many tests compare with the stored Fortran output in `reference/data/`, so a fresh clone runs them without the Fortran compiler or the Fortran sources. Tests that read Boore's files (the sources, the `run_ena` and `run_check` folders, his executables) need the variables below. A test whose folder is missing is skipped, and the skip reason names the variable. Set `SMSIM_REQUIRE_FORTRAN=1` to make such a test fail instead of skipping. `python/tests/_paths.py` reads the variables.

| Variable | Meaning | Default |
|---|---|---|
| `SMSIM_FORTRAN_DIR` | Boore's SMSIM folder, which holds `source_code`, `run_ena`, `params_and_pars_files` | `fortran/smsim` in the repository, else `../05_boore_software/smsim` |
| `EXSIM_FORTRAN_DIR` | Boore's EXSIM_DMB folder, which holds `exsim_dmb.for` and `run_check` | `fortran/exsim_dmb` in the repository, else `../05_boore_software/exsim_dmb` |
| `SMSIM_NO_CRT` | set to 1 to use `libm` or float64 rounding instead of the Windows C runtime | not set |
| `GFORTRAN` | path of the gfortran executable, used by the tests that run a Fortran executable and by the scripts in `reference/harness/` | the first `gfortran` on `PATH` |
| `PYTHON` | Python used by the scripts in `reference/harness/` | `python` |
| `SMSIM_REQUIRE_FORTRAN` | set to 1 to fail instead of skip when a folder is missing | not set |

Some generated inputs and recorded Fortran outputs in `reference/` contain the absolute paths of the machine that made them. The scripts in `reference/harness/` write the paths of the current environment when they are run again.

On Windows, if numpy linear algebra fails to start, put the folders of your Python distribution's DLLs on `PATH`.

### Regenerating the Fortran reference data

The Fortran drivers are in `reference/harness/`, and `reference/harness/README.md` describes them. The original Fortran sources are not part of this repository. They must be on disk, and the scripts read their location from `SMSIM_FORTRAN_DIR` and `EXSIM_FORTRAN_DIR` through `reference/harness/env.sh`, which also reads `GFORTRAN` and `PYTHON`. A gfortran compiler is required.

```
export SMSIM_FORTRAN_DIR=/path/to/smsim
export EXSIM_FORTRAN_DIR=/path/to/exsim_dmb
cd reference/harness
bash build_all.sh                  # all unit-test drivers
bash build_all.sh test_rng         # one driver
```

Further scripts in the same folder (`build_a_ts_drvr.sh`, `build_gm_rv_drvr.sh`, `build_closeout.sh`, `extreme/build_extreme.sh`, and the EXSIM_DMB scripts in `exsim/`) rebuild the program-level, close-out, extreme-input and EXSIM_DMB references. The drivers are compiled with `-O0 -ffixed-line-length-none -std=legacy`.

## Credits and acknowledgement

The Fortran programs SMSIM and EXSIM_DMB are by David M. Boore (U.S. Geological Survey, Menlo Park, as printed on the title page of the SMSIM manual). They are distributed on his website, daveboore.com. The versions ported are SMSIM of 2026-03-26 (`smsim.2026-03-26_version.zip`) and EXSIM_DMB of 2024-09-25 (`exsim_dmb_files_for_distribution.2024-09-25.zip`). EXSIM was written by Motazedian and Atkinson (2005) and later modified by others. Boore's version adds the modifications that his 2009 paper describes.

The author thanks David M. Boore for writing and freely distributing SMSIM and EXSIM_DMB and their documentation. These ports are translations of his source code and reproduce its results. Any errors in the ports are the author's. Users should cite Boore's papers and programs, not only this repository.

Transparency: the translation of the Fortran into Python and MATLAB, the unit and comparison tests, and the documentation were produced with AI coding agents (Claude, by Anthropic, through Claude Code), directed by the author. Every routine is checked against gfortran builds of Boore's original source, as described under Validation.

- Boore, D. M. (2003). Simulation of ground motion using the stochastic method. Pure and Applied Geophysics, 160, 635-676.
- Boore, D. M. (2009). Comparing stochastic point-source and finite-source ground-motion simulations: SMSIM and EXSIM. Bulletin of the Seismological Society of America, 99(6), 3202-3216, doi:10.1785/0120090056.
- Motazedian, D., and G. M. Atkinson (2005). Stochastic finite-fault modeling based on a dynamic corner frequency. Bulletin of the Seismological Society of America, 95, 995-1010.
- Boore, D. M., SMSIM -- Fortran programs for simulating ground motions from earthquakes: Version 2.3 -- A revision of OFR 96-80-A. U.S. Geological Survey Open-File Report, a modified version of OFR 00-509, describing the program as of 15 August 2005 (version 2.30).
- Boore, D. M., and E. M. Thompson (2015). Revisions to some parameters used in stochastic-method simulations of ground motion. Bulletin of the Seismological Society of America, 105(2A), 1029-1041, doi:10.1785/0120140281.

## Citing

Cite this repository through its Zenodo DOI, [10.5281/zenodo.24640975](https://doi.org/10.5281/zenodo.24640975). This DOI covers all versions. Version 1.0.0 has its own DOI, [10.5281/zenodo.24640976](https://doi.org/10.5281/zenodo.24640976). The file `CITATION.cff` holds the metadata, and GitHub shows it under "Cite this repository". Cite Boore's papers and programs listed above as well.

## License

MIT (see LICENSE). The ported Fortran programs are by David M. Boore and are not included in this repository; obtain them from daveboore.com.
