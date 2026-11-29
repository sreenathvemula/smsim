# exsim.fast: fast EXSIM_DMB

`exsim.fast` runs the same simulation as `exsim.simulate.run_exsim` with the same params file and the same
output files. It computes in float64 and is vectorised, so it is much faster than the bit-exact port. Its
answer equals the Fortran answer to the last printed digit or one unit more, not digit for digit.
Use `exsim` (the exact port) when the output text must equal the Fortran text token by token.

## Use

```python
from exsim.params import read_params
from exsim.fast import run_exsim_fast

p = read_params("exsim_dmb.params")          # as for run_exsim
run_exsim_fast(p, outdir=".", threads=1)     # writes <stem>_*.out
```

Or from the command line, in the folder of the params file:

```
python examples/exsim_dmb_fast.py exsim_dmb.params [--outdir DIR] [--threads N] [--max-gb G] [--no-numba]
```

Arguments of `run_exsim_fast(p, outdir=".", stages=None, threads=1, max_bytes=768 MB, use_numba=True)`:

- `threads`: workers of the Fourier transforms and numba threads of the response spectra. 0 means all cores.
  The default is 1, which is the fair comparison with the single-threaded Fortran executable.
- `max_bytes`: limit of the working arrays of the subfault transforms. Simulations and subfaults are processed in
  blocks that fit. The result does not depend on it.
- `use_numba`: False computes the response spectra with scipy `lfilter` instead of numba.
- `stages`: optional list that receives `(tag, values)` tuples with the tags of the Fortran stage dumps (for tests).

numba is optional. If it is installed (it is in the `ml` environment), the random-number loop and the response
spectra are compiled and the compiled code is cached in `__pycache__` (the first run compiles for about 20 s).
Without numba the result is the same, but the random-number loop runs in Python at about 3 microseconds per deviate, which
makes a run of the size of `run_check` about 2 minutes slower.

## What is different from the exact port

| step | exact port (`exsim`) | fast path (`exsim.fast`) |
|---|---|---|
| arithmetic | float32 in the Fortran order, C-runtime `powf`, `expf`, ... through ctypes | float64 |
| Fourier transform | `fork` (Singleton), four loops in numpy | `scipy.fft` real transforms, batched over subfaults and simulations |
| random numbers | `Rng`: one Python call per number | the same `ran1` and `gasdev` sequence in a compiled loop, drawn for all subfaults of all simulations of a hypocentre at once |
| subfault spectra | evaluated per subfault and call | frequency-only factors computed once per grid, one `exp` per subfault and frequency |
| delays and sums | per subfault | integer shifts as in Fortran, slice sums |
| averages, response spectra | per simulation and frequency | vectorised over simulations; response spectra in a loop over samples for all frequencies at once |

What stays in float32 (the same code as the exact port, a few hundred values per site) because it decides integers:
the subfault distances, durations, arrival times, corner frequencies, rise times, delays and sample counts
(`ndur`, `nstop`, `nsubsource`, `iFFTsub`, `ishift`, `nhigh`, `npts`, `npw2`). One more or one less noise sample would
shift the whole random sequence, so these integers equal the Fortran ones in every test.
The random numbers equal the Fortran numbers: the uniform deviates, the accepted pairs and their order are the same.
The Gaussian deviates differ from the Fortran ones by at most 1.3e-7 relative, because the logarithm in `gasdev` is a float64
logarithm rounded to float32 instead of the C-runtime `logf`.

The Fortran behaviours that the exact port reproduces are reproduced here too: `NumberOfActiveSubs` with `i0 = j0 = 0`,
`risetime_max = 0`, the last 5 s of the summed series zeroed by `computeResponse` before the Fourier spectrum, `writePSA_FA`
rounding `amag` for later sites, the averages over the frequencies where FA > 0, and the files written before a STOP.

Not reproduced: the exact NaN and Infinity propagation of absurd input, and the Fortran reads outside array bounds.
Of the 258 extreme cases (`reference/data/exsim/extreme_fortran`) whose Fortran result does not depend on undefined behaviour, all 258
write the same files with the same structure and the same integers, 221 agree with Fortran within 2.5 units of the last printed digit
(220 within 1.5), and 37 differ numerically. The 37 are inputs for which the Fortran program itself produces NaN, a zero amplitude or a
motion of 1e-30 (for example a magnitude of -12, a stress of 1e30, a kappa and an fmax of 0 together, a zero density, a pulse of 1e30),
where the float32 and float64 results have no reason to agree. `test_fast_exsim.py` runs 54 of the extreme cases.

## Agreement with the Fortran program

Measured against the gfortran build of the original (`reference/data/exsim`), by `tests/exsim/test_fast_exsim.py`:

| quantity | measured maximum difference from Fortran |
|---|---|
| integers in files and stage dumps (sample counts, `nsubsource`, `iFFTsub`, `ishift`, `nhigh`, `npts`, `npw2`, i0, j0, j05, j75, subfault counts) | 0 (74 variants, run_check, 12 stage runs) |
| reals in summary files (h_f0, times, distances_psa, hypo_info) | 1 unit of the last printed digit (relative 1e-4 to 1e-7) |
| psa_fs files (random audit, 40 cases, `tests/exsim/test_fast_audit_exsim.py`) | 4 units without and 10 units with the analytical pulse (1.2e-4 and 1.8e-4 relative), only in the average Fourier amplitude at the highest frequency, where the spectrum is 3e-3 of its maximum. The other columns stay within 1 unit |
| samples of the acceleration and Husid files | 8.2e-5 of the series peak over 68 variants (the resolution of 5 printed digits), 4e-5 for run_check |
| the same files in the random audit (40 cases) | 3.7e-5 of the series peak |
| subfault series, full precision (stage dumps) | 1.2e-6 of the series peak |
| summed series | 7e-7 of the peak (5e-6 when the analytical pulse is on) |
| FAS and PSA, full precision | 6e-7 of the largest value (2e-6 with the pulse) |
| setup quantities in float32 (f0, distances, durations, arrival times) | 4e-10 (the stage dumps print 10 digits) |

These differences are the float32 rounding of the Fortran program, not an error of the fast path: the fast path is closer to the
exact value than the Fortran result is.

The psa_fs maximum was investigated in the audit tests. With the pulse, MavroPapa in float32 and in float64 on the same input series
differ by 4e-6 to 2e-5 of the peak and by 2.5e-5 to 4e-5 in the amplitude at the highest frequency, while the float64 routine moves by
1.3e-6 or less when its input is perturbed by float32 rounding. The step takes the difference of two nearly equal amplitudes, so the
float32 rounding inside it is the cause. Without the pulse, the exact port with a float64 transform in place of the float32 FORK is
nearer to the fast values (largest relative difference of the amplitudes 2.5e-4 falls to 1.2e-4), and the rest is the float32 storage
and addition of the subfault series. The fast value is the float64 evaluation of the same algorithm.

## Speed

Wall-clock seconds on one machine (24 logical cores, Windows 11, Python 3.11, numpy 2.4, scipy 1.17, numba 0.65, gfortran from the
`fortran` conda environment). `benchmarks/bench_fast_exsim.py` produces the rows. `run_check` is Boore's sample (207 subfaults, series of
65536 samples, 2 sites, 2 random hypocentres, 5 simulations). `large` is the same with 5 sites and 10 simulations (5 times the work).

| program | run_check | large |
|---|---|---|
| gfortran, `-O0` (harness build `exsim_dmb_orig.exe`) | 134 (176 in a second run) | not run |
| gfortran, `-O2` | 105 | 776 |
| Python, exact float32 port (`exsim`) | 538 and 645 (two runs) | not run (about 5 times run_check) |
| Python, fast, 1 thread | 13.7 | 63 |
| Python, fast, 4 threads | 7.2 | 29 |
| Python, fast, 24 threads | 5.1 | 23 |

With one thread the fast path is 7.7 times faster than the `-O2` Fortran program on `run_check` (9.8 times faster than `-O0`) and 12
times faster on `large`, and about 40 times faster than the exact port. Several of these runs shared the machine with other jobs, so the
gfortran and exact-port times vary by 20 to 30 percent between runs. The time of the fast path includes reading the params file and writing
the files. The first run after an installation also compiles the numba functions (about 20 s, cached afterwards).

Where the time goes (cProfile, fast path, `run_check`, one thread, 15.6 s in the profiler): the real FFTs of the subfault series 8.6 s
(4140 forward and 4140 inverse transforms of 65536 samples, 1.05 ms each, 55 percent), the compiled random-number loop 1.0 s, the
response spectra 0.9 s, the subfault amplitude spectra 0.7 s, filling the transform input and summing the delayed series 1.7 s, the
acceleration and Husid files 0.3 s. The transforms dominate, and they scale with the number of threads until the serial parts (the random
numbers, which are sequential by construction, and the file writing) limit the gain.

## Files

- `engine.py`: `run_exsim_fast`.
- `rng.py`: `ran1` and `gasdev` (compiled when numba is present), `FastRng` (continues the state of `smsim.rng.Rng`).
- `response.py`: peak oscillator response for many frequencies (numba loop, scipy fallback).
- `_writers.py`: bulk formatting of the acceleration and Husid files (same text as `exsim.output`).
- `../../examples/exsim_dmb_fast.py`, `../../benchmarks/bench_fast_exsim.py`, `../../tests/exsim/test_fast_exsim*.py`.
