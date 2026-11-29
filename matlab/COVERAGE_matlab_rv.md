# Coverage (MATLAB random-vibration path): Fortran routines, MATLAB functions and the tests that compare them

Scope of this file: the Numerical Recipes integration routines of the random-vibration (RV) path, the peak factors, `gm_rv`
and its helpers, the REAL Boore-Thompson functions that `get_motion` uses, and the programs `gm_rv_drvr`, `tbl_rv_drvr`,
`tmrsk_loop_rv_drvr`, `TSKfromLoop.MRfromFile.rv_drvr`, `tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params` and
`ratios_of_loop_program_output`. The core (Fortran I/O, utilities, math, params, spectrum chain, `Spect32`, durations,
BT12 functions) is in `COVERAGE_matlab.md`. Functions are in `matlab/+smsim/`, programs in `matlab/examples/`, tests in
`matlab/tests/`, written `Class::test`. The Fortran source files are those of `05_boore_software/smsim/source_code/` named in
`python/COVERAGE.md`.

Run: `matlab -batch "addpath('matlab'); results = runtests('matlab/tests'); disp(table(results)); assert(all([results.Passed]))"`
from `06_smsim_port`. The programs are on the path through `addpath('matlab/examples')` (the tests add nothing: add both
folders, or run from a session that has them).

Single-precision values (REAL) are compared bit for bit with the gfortran output wherever the reference file allows it. The
reference files print 10 significant digits, so the unit tests allow `PRINT = 1e-9`; the whole-file tests of the programs
(`TestGmRvDrvr`, `TestTblRvDrvr`, `TestTmrskRv`, `TestTskRv`, `TestSea22Rv`, `TestRatios`) require the same text as Fortran
in every token (0 units of the last printed digit). The Python tests allowed 1.001 units of the last printed digit in the loop
programs (42 tokens used it) and up to 7e-7 in the peak factors: the peak factors (`cl68_numrcl_int` with `qromb`,
`pf_dk80eq2pdf`) and the BT12 oscillator functions are REAL operations in the Fortran order here, with `smsim.powf`, `expf`,
`logf` and `log10f` of the C runtime, and `TestRv`, `TestRvExtra`, `TestRvTrace` and the whole-file tests agree with Fortran
to the printed digits.

| Fortran routine | source file | MATLAB function | test(s) |
|---|---|---|---|
| qromb | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, recipes.for | smsim.qromb | TestRvUnits::qromb, TestRvUnits::cl68_numrcl_int, TestRvUnits::integration_stops |
| trapzd | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, recipes.for | smsim.trapzd | TestRvUnits::trapzd_levels, TestRvUnits::qromb |
| polint | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, recipes.for | smsim.polint | TestRvUnits::polint, TestRvUnits::integration_stops |
| qmidpnt | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, recipes.for | smsim.qmidpnt | TestRvUnits::qmidpnt, TestRvUnits::qmidpnt_closeout, TestRvUnits::integration_stops |
| midpnt | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, recipes.for | smsim.midpnt | TestRvUnits::midpnt_levels, TestRvUnits::qmidpnt |
| odeint | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, recipes.for | smsim.odeint | TestRv::gm_rv, TestRvTrace::steps_equal, TestRvTrace::moments_equal, TestRvUnits::integration_stops |
| rkqs | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, recipes.for | smsim.rkqs | TestRvUnits::rkck_and_rkqs_steps, TestRvTrace::steps_equal, TestRvUnits::integration_stops |
| rkck | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, recipes.for | smsim.rkck | TestRvUnits::rkck_and_rkqs_steps, TestRvTrace::steps_equal |
| cl68_integrand | smsim_subs_for_rv_programs.for, cl68_integrand.for | smsim.cl68_integrand | TestRvUnits::cl68_integrand, TestRvUnits::qmidpnt |
| cl68_numrcl_int | smsim_subs_for_rv_programs.for, cl68_numrcl_int.for | smsim.cl68_numrcl_int | TestRvUnits::cl68_numrcl_int, TestRvUnits::cl68_zup_input, TestExtremeRv::cl68_numrcl_int_extreme |
| PF_DK80eq2PDF | smsim_subs_for_rv_programs.for, PF_DK80eq2PDF.for | smsim.pf_dk80eq2pdf | TestRvUnits::pf_dk80eq2pdf, TestExtremeRv::pf_dk80eq2pdf_extreme |
| DK80eq2PDF | smsim_subs_for_rv_programs.for, DK80eq2PDF.for | smsim.dk80eq2pdf | TestRvUnits::dk80eq2pdf, TestExtremeRv::dk80eq2pdf_extreme |
| get_fup | smsim_subs_for_rv_programs.for, rv_subs.for | smsim.get_fup | TestRvUnits::get_fup, TestRvExtra::get_fup_override_prompt, TestExtremeRv::get_fup_extreme |
| derivs | smsim_subs_for_rv_programs.for, rv_subs.for | smsim.derivs | TestRvExtra::amom_rv_and_derivs_direct, TestRvTrace::derivs_calls_and_sums_equal |
| amom_rv | smsim_subs_for_rv_programs.for, rv_subs.for | smsim.amom_rv | TestRvExtra::amom_rv_and_derivs_direct, TestRvTrace::moments_equal |
| get_motion (moments) | smsim_subs_for_rv_programs.for, rv_subs.for | smsim.get_motion | TestRv::gm_rv, TestRvExtra::dur4n_block |
| get_motion (after the moments) | smsim_subs_for_rv_programs.for, rv_subs.for | smsim.motion_from_moments | TestRv::motion_from_moments, TestRv::setup_values, TestRvExtra::dur4n_block, TestRvExtra::dur4n_off_by_default_is_ynull, TestRvExtra::stale_osc_crrctn_no_branch, TestRvExtra::osc_crrctn_6_as_first_call_is_zero_duration, TestRvExtra::screen_warnings_for_negative_arg1_and_arg2 |
| gm_rv | smsim_subs_for_rv_programs.for, rv_subs.for | smsim.gm_rv | TestRv::gm_rv, TestRvExtra::gm_rv_iaorins3, TestRvExtra::screen_messages_out_of_table, TestExtremeRv::gm_rv_extreme |
| bt12osc_eval_eq (REAL version used by get_motion) | smsim_subs_for_rv_programs.for, bt12osc_eval_eq.for | smsim.rv_bt12osc_eval_eq | TestRvUnits::bt12osc_eval_eq |
| drms_dex_f (REAL version used by get_motion) | smsim_subs_for_rv_programs.for, drms_dex_f.for | smsim.rv_drms_dex_f, smsim.rv_bt12_cell | TestRvUnits::drms_dex_f, TestRvExtra::screen_messages_out_of_table, TestExtremeRv::rv_drms_dex_f_extreme |
| bt12_td_rv_for_pga_or_pgv_f (REAL version used by get_motion) | smsim_subs_for_rv_programs.for, bt12_td_rv_for_pga_or_pgv_f.for | smsim.rv_bt12_td_rv, smsim.rv_bt12_cell | TestRvUnits::bt12_td_rv, TestExtremeRv::rv_bt12_td_rv_extreme |
| gm_rv_drvr | gm_rv_drvr.for | examples/gm_rv_drvr.m | TestGmRvDrvr::whole_files, TestGmRvDrvr::col_header_and_names, TestRvTrace (all), TestExtremeRv::gm_rv_drvr_extreme |
| tbl_rv_drvr | tbl_rv_drvr.for | examples/tbl_rv_drvr.m | TestTblRvDrvr::tbl_rv_drvr |
| construct_fname | tbl_rv_drvr.for | examples/tbl_rv_drvr.m (local function construct_fname) | TestTblRvDrvr::tbl_rv_drvr |
| tmrsk_loop_rv_drvr | tmrsk_loop_rv_drvr.for | examples/tmrsk_loop_rv_drvr.m | TestTmrskRv::test_case, TestTmrskRv::test_stop, TestExtremeRv::tmrsk_loop_rv_extreme |
| tskfromloopmrfromfilerv_drvr | TSKfromLoop.MRfromFile.rv_drvr.for | examples/TSKfromLoop_MRfromFile_rv_drvr.m | TestTskRv::test_case, TestTskRv::test_stop, TestTskRv::test_missing_mr_file |
| tmrsk_loop_rv_drvr_for_cy14_gamma_adjustment | tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params.for | examples/tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params.m | TestSea22Rv::test_case, TestSea22Rv::test_stop |
| tmrs_loop_rv_drvr_core | tmrsk_loop_rv_drvr.for, TSKfromLoop.MRfromFile.rv_drvr.for, tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params.for | smsim.RvLoop (point, prepare), smsim.rv_write_col_header, smsim.rv_get_fup_write | TestTmrskRv::test_case, TestTskRv::test_case, TestSea22Rv::test_case |
| ratios_of_loop_program_output | ratios_of_loop_program_output.for | examples/ratios_of_loop_program_output.m, smsim.ratio_row | TestRatios::test_case, TestRatios::cases_cover_every_branch, TestRatios::listread_matches_fortran, TestRatios::skip_past_end_raises, TestRatios::ratio_row |
| bjfv1v2f, cubic, spinsf (tbl_rv_drvr units) | smsim_util_subs.for, tbl_rv_drvr.for | smsim.bjfv1v2f, smsim.cubic, smsim.spinsf (core) | TestTblRvDrvr::bjfv1v2f, TestTblRvDrvr::cubic, TestTblRvDrvr::spinsf |

## Helpers that have no Fortran routine of their own

| Python helper | MATLAB function | test(s) |
|---|---|---|
| rv.RvResult | smsim.rv_result (struct with every quantity of COMMON /rv/, [] for a value the call did not set) | TestRv, TestRvExtra |
| rv.RvCommon | smsim.RvCommon (handle) | TestRvExtra::stale_osc_crrctn_no_branch, TestRvExtra::osc_crrctn_6_as_first_call_is_zero_duration, TestGmRvDrvr::whole_files (the stale columns of the `dots` case) |
| spect32.powi (libgcc `__powisf2`) | smsim.rv_powi | TestRv::gm_rv, TestRvTrace::derivs_calls_and_sums_equal |
| the trace hook of test_rv_trace.py (monkey-patched functions) | smsim.rv_hook (off by default), tests/RvTraceRecorder.m | TestRvTrace |
| driver_io.Sum | smsim.rv_Files (opens, closes and cleans up the output files) | every driver test |
| looprv.write_col_header, get_fup_write, write_case_h4, stress_from_control, update_stressc | smsim.rv_write_col_header, smsim.rv_get_fup_write, smsim.td_loop_helpers (shared with the time-domain agent) | TestTmrskRv, TestTskRv, TestSea22Rv, TestExactAuditFixes::update_stressc_sources_3_to_10_zero_the_stress |
| driver_io.STANDARD_PERIODS, logspace, linspace_m, text helpers | smsim.td_standard_periods, td_logspace, td_linspace_m, td_driver_text (time-domain agent's files, used unchanged) | the driver tests |
| tests/_cmp.py, _drv1cmp.py, _loopcmp.py, _extreme.py | tests/RvCmp.m, tests/TestExtremeRv.m (helpers inside) | the driver tests |

## Differences from the Python port, and why

- `smsim.gm_rv` returns `[res, run]`. MATLAB structs are values, so the parameters that `gsprd_freq` overwrites in COMMON
  (`r_ref` for gsprd option 2, `r1_dmb_gsprd` for option 1) come back in `run.params`; every driver takes `p = run.params`
  after each call, as Python's shared `Params` object does.
- `smsim.rv_result` marks a value that a call did not reach with `[]` where Python uses a special NaN object. `get_motion`
  and `gm_rv` return NaN for those fields when no `RvCommon` is given, and the stale value of the previous call when one is.
- ynull is the REAL value -9.99 (`double(single(-9.99))`), so results that hold it print as -9.98999977 like Fortran.
- `cl68_numrcl_int` stops with `smsim:cl68_numrcl_int:noEnd` after 100000 steps of the zup loop (xi = 0: the Fortran loop never
  ends) and `pf_dk80eq2pdf` with `smsim:pf_dk80eq2pdf:noConvergence` when na passes 2^22 (the Fortran program aborts past its
  10000-element arrays); the extreme cases that gfortran does not complete are skipped in `TestExtremeRv`.
- The loop programs and `ratios_of_loop_program_output` take (control file name, folder) and `gm_rv_drvr`, `tbl_rv_drvr` take
  (cellstr of the standard-input answers or a file name, folder, echo), as the corresponding Python functions do. A Fortran
  STOP prints its lines and throws `smsim:FortranStop:Value` after the output files are closed; `tbl_rv_drvr` stops on a wrong
  control-file date (Python returned silently). End of file in a Fortran READ throws `smsim:Records:eof`.
- The peak-factor routines (`cl68_numrcl_int`, `pf_dk80eq2pdf`, `dk80eq2pdf`, `cl68_integrand`), `qromb`, `trapzd`, `polint`,
  `midpnt`, `qmidpnt` and the BT12 functions used by `get_motion` are REAL in MATLAB (float64 in Python).
- `RvLoop` computes the Q column with `smsim.Spect32.q` (REAL) where Python used the double `q`.
- `gm_rv_drvr` computes `perosc/durex`, `sqrt(durex/trms)`, the pavd periods and the column products in REAL, and only the
  `real*8 w` products in double, as the Fortran statements do (Python used double for the REAL ones; the printed text is the same).

## Fast double-precision path (added after the bit-exact path)

The exact single-precision functions above stay. The fast versions are separate functions, vectorised double, no per-element
C-runtime calls. Test: `TestRvFast::fast_against_fortran_and_converged` (320 cases of TestRv, same Fortran reference).

| Exact function | Fast function | Notes |
|---|---|---|
| smsim.Spect32 / spect_amp (REAL) | smsim.rv_spect_double | double `components` and `instrument_response` |
| smsim.amom_rv (float32 odeint) | smsim.rv_moments_fast | Gauss-Legendre panels, all four moments from one vectorised evaluation; level 2 is the converged reference |
| smsim.cl68_numrcl_int | smsim.rv_cl68_fast | 400 panels x 16 points |
| smsim.pf_dk80eq2pdf | smsim.rv_pf_fast | same doubling algorithm, vectorised sums |
| smsim.gm_rv | smsim.rv_gm_fast | `motion_from_moments(..., fast=true)` |

Measured maxima over 306 cases (relative to the gfortran reference, ena_eps3 excluded): m0 1.4e-3, m1 2.6e-4, m2 1.2e-4,
m4 1.2e-4, deltay 1.2e-3, pk_rms_dk80_eq2 1.6e-4, gmsim 6.1e-4. Fast against converged quadrature: at most 9e-8, and the
converged quadrature differs from Fortran by the same amounts, so the differences come from Fortran's float32 adaptive odeint.
For ena_eps3 (eps_int = 1e-3) Fortran's moments are off by up to 1.3e-2 and gmsim by 2.1e-2. 9 ms per gm_rv (exact path 100 ms).
The programs (drivers) call the exact path; no fast driver option exists yet.

Known gap: TestRatios case r_same_names (summary and output file given the same name; gfortran overlaps two units in one
file) is skipped by assumption, as the Python port states it is not reproduced.
