# Coverage (MATLAB time-domain path)

Functions in `matlab/+smsim/`, programs in `matlab/examples/`, tests in `matlab/tests/`. Run with
`matlab -batch "addpath('matlab'); addpath('matlab/examples'); runtests('matlab/tests')"` from `06_smsim_port`.
Examples are called as functions (`a_ts_drvr(ctl, outdir)`, `fas_drvr(lines, workdir)`, `gm_td_drvr`, `fas_td_drvr`,
`tmrsk_loop_td_drvr(ctl, workdir)`, `fmrsk_loop_fas_drvr`, `gm_add_noise_td(ctl, outdir)`).
Struct values: `acc_ts`, `gm_td`, `fs_td`, `gm_add_noise_td` return the run struct, whose `params` carry the COMMON change that
spect_amp makes to r_ref (gsprd option 2); drivers take `p = run.params` after each call.

| Fortran routine | MATLAB | test |
|---|---|---|
| four1, realft, avgsq_realft | smsim.four1, realft, avgsq_realft | TestTdFft::fft_matches_fortran, realft_convention, avgsq_realft_matches_single_loop |
| FORK | smsim.fork | TestTdFft::fork_matches_fortran, fork_is_scaled_dft |
| wind_box, wind_exp | smsim.wind_box, wind_exp, wind_exp_coeffs | TestTdMisc::wind_box_values, wind_exp_values |
| get_npts_for_td_calcs | smsim.get_npts_for_td_calcs | TestTdFft::npts, TestTdExtremeUnits::grid_and_source_scaling_equal_fortran_real_values, acc_ts_extreme |
| acc_ts | smsim.acc_ts, white_noise | TestTdStages (all), TestTdExtremeUnits::acc_ts_extreme |
| gm_td | smsim.gm_td, write_sd_sims | TestTdStages::gm_td_results, gm_td_sd_sims_file, TestGmTdDrvr |
| rmvtrend, dcdt, accsqint, acc2vd, Trapezoidal_Integration | smsim.rmvtrend, dcdt, accsqint, acc2vd, trapezoidal_integration | TestTdMisc::mnmax_and_trend_removal, dcdt_mean_prints_debug_lines, acc2vd_values, accsqint_and_locate |
| rdrvaa, rd_calc, icmpmx, rs_calc | smsim.rdrvaa, rd_calc, icmpmx, rs_calc | TestTdMisc::oscillator, icmpmx_direct_peaks, TestTdExtremeUnits::rs_calc_against_fortran |
| locut, hicut, band, notch, filter | smsim.locut, hicut, band, notch, filter | TestTdFilters::butterworth_and_notch, no_op_branches, filter_dispatch, filter_unknown_type_stops |
| smcpadf, get_npw2, acc2seismo_response | smsim.smcpadf, get_npw2, acc2seismo_response | TestTdFilters::smcpadf_cases, get_npw2_values, acc2seismo_response_cases, TestTdExtremeUnits::get_npw2_against_fortran |
| SMCWrite, SMCRead | smsim.smc_write, smc_read, default_heads, td_fortran_es | TestTdMisc::smc_write_identical_to_fortran, smc_read_round_trip, smc_read_unevenly_sampled, fortran_es_formats |
| gm_add_noise_td | smsim.gm_add_noise_td | TestGmAddNoiseTd |
| fs_td | smsim.fs_td | TestFasTd::fs_td_against_fortran_driver |
| a_ts_drvr | examples/a_ts_drvr.m | TestAtsDrvr |
| FAS_DRVR | examples/fas_drvr.m | TestFasDrvr, TestExactAuditFixes::exact_equals_fortran (E1) |
| fas_td_drvr | examples/fas_td_drvr.m | TestFasTd::fas_td_drvr_outputs, TestExactAuditFixes (E1, E2, E5, unclosed series files) |
| gm_td_drvr | examples/gm_td_drvr.m | TestGmTdDrvr, TestExactAuditFixes (E1, unclosed series files) |
| gm_add_noise_td (no program) | examples/gm_add_noise_td.m | TestGmAddNoiseTd::example_program_reproduces_band_a |
| tmrsk_loop_td_drvr, fmrsk_loop_fas_drvr | examples/ of the same name | TestTdLoops, TestExactAuditFixes (E1, E4) |
| (no Fortran routine) the time-series unit that fas_td_drvr and gm_td_drvr never close; python/smsim/unitfiles.py | smsim.FortranUnits | TestExactAuditFixes::unitfiles_buffer_rule, ::unitfiles_second_unit_truncates_and_first_leaves_its_tail, ::unit_numbers_count_down_from_99_and_closed_numbers_are_reused, ::unclosed_time_series_file (9 gfortran runs, one known mismatch of the fitted exit order), ::time_series_file_is_byte_identical |

Helpers without a Fortran routine: td_bitrev, td_section, td_run_sections, td_pad_check, td_cabs, td_driver_text, td_logspace,
td_linspace_m, td_standard_periods, td_loop_helpers, TdFiles, FortranUnits; test helper TdCmp.

## Measured agreement with gfortran

- Exact (0 ulp, every token equal): FFT, fork, noise, window, spectrum, series, velocity, displacement, oscillator peaks, filters,
  smcpadf, all drivers' output files, both loop programs (TestFftTd, TestTdStages, TestTdMisc, TestAtsDrvr, TestFasDrvr, TestFasTd,
  TestGmTdDrvr, TestTdLoops, TestTdFilters except acc2seismo).
- Within tolerance: acc2seismo_response and the Wood-Anderson and WWSSN-SP cases of gm_add_noise_td (double arithmetic):
  tolerance 2e-6 of the response peak, addnoise series 3e-6 of the peak, scalars 1e-4 relative (Python's values; maxima not re-measured).
- Boore's own executable (run_ena): peaks as in Python (6.2e-5 of the series peak).

## Not done

- test_extreme_a_ts_drvr (158 whole-program cases), test_clock_seed (statistical seed -999), the smc coordinate and SMCRead
  window cases of test_smc_rng_extra, test_closeout::trapezoidal_integration. a_ts_drvr, smc_write and smc_read are tested by the
  cases above, but these Python cases have no MATLAB test yet.
