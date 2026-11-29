# Coverage (MATLAB core): Fortran routines, MATLAB functions and the tests that compare them

Scope of this file: the core that every other MATLAB part uses (Fortran format and list-directed I/O, utility
routines, math helpers, params reading and writing, random numbers, and the spectrum chain). Source files are
those of `05_boore_software/smsim/source_code/` named in `python/COVERAGE.md`. Functions are in `matlab/+smsim/`,
tests in `matlab/tests/`, written `Class::test`. Tests that compare with the Fortran load a reference written by a
Fortran driver in `reference/harness/` (see `reference/harness/README.md`).

Run: `matlab -batch "addpath('matlab'); results = runtests('matlab/tests'); disp(table(results)); assert(all([results.Passed]))"`
from `06_smsim_port`.

Single-precision values (REAL) are compared bit for bit (0 ulp) with the gfortran output where Python also did so.
`smsim.powf`, `expf`, `logf`, `log10f`, `cosf`, `sinf`, `atanf`, `tanhf`, `coshf`, `tanf` return the values of the
C runtime `ucrtbase.dll` that the gfortran executables call (through .NET `System.MathF`, see `smsim.crt_available`),
because MATLAB's own single functions differ from it in 3 to 25 percent of the arguments (`TestF32math`).

| Fortran routine | source file | MATLAB function | test(s) |
|---|---|---|---|
| banner | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.banner | TestParamsio::write_params |
| get_params | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.read_params, smsim.read_bt12, smsim.Params | TestParams::read_params_matches_fortran, TestParams::ena_bt12_tables_match_fortran, TestParams::read_params_variants_match_fortran, TestParams::variants_cover_every_get_params_branch, TestParams::c3t_matches_float32_value, TestParams::bt12_table_larger_than_the_fortran_arrays_is_read_and_used, TestParams::stops_with_message, TestParams::missing_pars_file, TestParams::nslope_reset, TestParams::wrong_date_is_rejected |
| write_params | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.write_params | TestParamsio::write_params, TestParamsio::every_option_branch_is_in_the_reference_set |
| spect_amp | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.spect_amp, smsim.setup_run, smsim.components, smsim.gsprd_freq_side_effects, smsim.Spect32, smsim.instrument_response | TestSpect::spect_amp_end_to_end, TestSpect::spect_amp_instruments, TestSpect::spect32_factors_and_amp_exact, TestSpect::spect32_instrument_options_exact, TestSpect::spect32_vec_equals_scalar_and_fortran, TestExtreme::spect_amp_extreme, TestCloseout::iaorins5_wwssn_sp_branch |
| const_am0_gsprd | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.const_am0_gsprd | TestSpect::const_am0_gsprd, TestCloseout::gsprd_freq_overwrites_common |
| gsprd_func | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.gsprd_func | TestSpect::const_am0_gsprd, TestPathMisc::gsprd_variants |
| gsprd_sub | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.gsprd_sub | TestSpect::const_am0_gsprd, TestPathMisc::gsprd_variants |
| gsprd_generalized_stafford | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.gsprd_generalized_stafford | TestSpect::const_am0_gsprd, TestPathMisc::gsprd_variants |
| gsprd_optimal_stafford | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.gsprd_optimal_stafford | TestSpect::const_am0_gsprd, TestCloseout::gsprd_optimal_stafford_pwr_dmb_and_delta_gma_nov2011_direct |
| gsprd_freq | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.gsprd_freq | TestSpect::gsprd_freq, TestSpect::spect32_factors_and_amp_exact, TestCloseout::stop_messages, TestCloseout::gsprd_freq_overwrites_common |
| gsprd_pwr_dmb | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.gsprd_pwr_dmb | TestSpect::gsprd_freq, TestCloseout::gsprd_optimal_stafford_pwr_dmb_and_delta_gma_nov2011_direct |
| delta_gma_nov2011 | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.delta_gma_nov2011 | TestSpect::gsprd_freq, TestCloseout::gsprd_optimal_stafford_pwr_dmb_and_delta_gma_nov2011_direct |
| spect_shape | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.spect_shape | TestSpect::spect_shape, TestCloseout::stop_messages |
| spect_scale | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.spect_scale | TestSpect::spect_scale, TestCloseout::stress_without_branch_keeps_previous_value, TestCloseout::stop_messages |
| crustal_amp_factor | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.crustal_amp_factor | TestSpect::crustal_amp_factor |
| dimin | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.dimin | TestSpect::q_kappa_dimin |
| kappa_f | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.kappa_f | TestSpect::q_kappa_dimin |
| q | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.q, smsim.QCache | TestSpect::q_kappa_dimin, TestCloseout::q_save_cache_across_params_files, TestCloseout::q_first_call_with_only_f_zero_does_not_set_the_cache |
| dursource | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.dursource | TestSpect::durations |
| durpath | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.durpath, smsim.durex | TestSpect::durations |
| spinsf | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.spinsf | TestCloseout::spinsf, TestCloseout::iaorins5_wwssn_sp_branch |
| buttrlcf | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.buttrlcf | TestSpect::buttrlcf_and_high_cut |
| high_cut_filter | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.high_cut_filter | TestSpect::buttrlcf_and_high_cut, TestCloseout::stop_messages |
| smsimfas | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.smsimfas | TestCloseout::smsimfas |
| bjfv1v2f | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.bjfv1v2f | TestCloseout::bjfv1v2f |
| cubic | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.cubic | TestCloseout::cubic |
| rmod_calc | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.rmod_calc | TestSpect::rmod_calc, TestCloseout::stop_messages |
| h4rjb2rrup_f | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for | smsim.h4rjb2rrup_f | TestPathMisc::h4rjb2rrup_f, TestPathMisc::h4rjb2rrup_f_bad_case, TestCloseout::stop_messages |
| error | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, recipes.for | smsim.error | TestCloseout::error_prints_and_stops, TestCloseout::stop_messages |
| locate | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, recipes.for, reff_included_subprograms.for | smsim.locate | TestPathMisc::locate, TestExtreme::locate_against_fortran |
| gasdev | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, recipes.for | smsim.Rng (gasdev, gasdev_array) | TestRng::gasdev_within_2_ulp, TestRng::gasdev_then_ran1_share_state, TestExtreme::rng_extreme |
| ran1 | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, recipes.for | smsim.Rng (ran1, ran1_array), smsim.iseed_from_seed | TestRng::ran1_exact, TestRng::iseed_from_seed, TestRng::clock_seed_is_negative, TestExtreme::rng_extreme |
| sort | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, recipes.for | smsim.sort | TestCloseout::sort_and_sort2_with_equal_keys |
| mean | td_subs_from_make_file.for | smsim.mean | TestCloseout::mean_ |
| bt12osc_eval_eq | smsim_subs_for_rv_programs.for, bt12osc_eval_eq.for | smsim.bt12osc_eval_eq (REAL, calls smsim.rv_bt12osc_eval_eq) | TestBt12::bt12osc_eval_eq |
| drms_dex_f | smsim_subs_for_rv_programs.for, drms_dex_f.for | smsim.drms_dex_f (REAL, calls smsim.rv_drms_dex_f) | TestBt12::drms_dex_f, TestBt12::out_of_range_messages, TestExtreme::drms_dex_f_extreme |
| bt12_td_rv_for_pga_or_pgv_f | smsim_subs_for_rv_programs.for, bt12_td_rv_for_pga_or_pgv_f.for | smsim.bt12_td_rv_for_pga_or_pgv_f (REAL, calls smsim.rv_bt12_td_rv) | TestBt12::bt12_td_rv, TestExtreme::bt12_td_rv_extreme |
| rcc | smsim_util_subs.for | smsim.rcc | TestStandaloneUtil::rcc_rcf_rci_all_cases, TestStandaloneUtil::rc_long_strings_are_read |
| rcf | smsim_util_subs.for | smsim.rcf | TestStandaloneUtil::rcc_rcf_rci_all_cases |
| rci | smsim_util_subs.for | smsim.rci | TestStandaloneUtil::rcc_rcf_rci_all_cases |
| tabs_rmv | smsim_util_subs.for | smsim.tabs_rmv | TestStandaloneUtil::trim_upstr_tabs_rmv |
| sort2 | smsim_util_subs.for | smsim.sort2 | TestCloseout::sort_and_sort2_with_equal_keys, TestUtilStats::avg_std_and_sort2, TestStandaloneUtil::sort2_matches_fortran_quicksort_including_ties, TestSort2Nstack::nstack_branch_and_results_match_fortran |
| skip | smsim_util_subs.for, reff_included_subprograms.for | smsim.skip | TestStandaloneUtil::skip |
| upstr | smsim_util_subs.for, reff_included_subprograms.for | smsim.upstr | TestStandaloneUtil::trim_upstr_tabs_rmv |
| trim_c | smsim_util_subs.for, reff_included_subprograms.for | smsim.trim_c | TestStandaloneUtil::trim_upstr_tabs_rmv, TestStandaloneUtil::trim_c_tab_only_string_is_undefined |
| get_lun | smsim_util_subs.for | smsim.get_lun | TestStandaloneUtil::get_lun |
| skipcmnt | smsim_util_subs.for, reff_included_subprograms.for | smsim.skipcmnt (smsim.Records.skipcmnt) | TestStandaloneUtil::skipcmnt_and_records |
| harmoscf | smsim_util_subs.for | smsim.harmoscf | TestPathMisc::harmoscf, TestSpect::spect32_instrument_options_exact |
| mnmax | smsim_util_subs.for | smsim.mnmax | TestUtilStats::mnmax_and_mnmaxidx |
| mnmaxidx | smsim_util_subs.for | smsim.mnmaxidx | TestUtilStats::mnmax_and_mnmaxidx |
| avg_std | smsim_util_subs.for | smsim.avg_std | TestUtilStats::avg_std_and_sort2 |
| distaz | smsim_util_subs.for | smsim.distaz | TestStandaloneUtil::distaz_grid |
| time_diff | smsim_util_subs.for | smsim.time_diff | TestStandaloneUtil::time_diff |
| poles_zeros_response | smsim_util_subs.for | smsim.poles_zeros_response | TestPathMisc::poles_zeros_response, TestSpect::spect32_instrument_options_exact |
| poles_zeros_values | smsim_util_subs.for | smsim.poles_zeros_values | TestStandaloneUtil::poles_zeros_values, TestStandaloneUtil::poles_zeros_values_unknown_type_message |
| get_avg | smsim_util_subs.for | smsim.get_avg | TestStandaloneUtil::get_avg, TestStandaloneUtil::get_avg_zero_start_is_undefined |
| get_date | DATETIME.FOR | smsim.get_date | TestStandaloneUtil::microsoft_date_and_time_layout, TestStandaloneUtil::date_and_time_format_matches_fortran_intrinsic |
| get_time | DATETIME.FOR | smsim.get_time | TestStandaloneUtil::microsoft_date_and_time_layout, TestStandaloneUtil::date_and_time_format_matches_fortran_intrinsic |

## Helpers that have no Fortran routine of their own

The MATLAB port of the Python `fortran_io.py`, `f32math.py` and `spect32.py` helpers. Their expected values are
gfortran output (the numbers and strings in the Python tests, copied from gfortran runs), the C runtime
`ucrtbase.dll` (`tests/data/crt_ref.bin`, written by `tests/data/make_crt_ref.py`), or the gfortran-built reference
files that use them (every `write_params` line uses `f_`, `es_`, `i_`, `ld_line`).

| Python helper | MATLAB function | test(s) |
|---|---|---|
| fortran_io.fstop, fpause, error | smsim.fstop, smsim.fpause, smsim.error | TestFortranIO::stops_and_pause, TestCloseout::stop_messages |
| fortran_io.f_, es_, es_d, e_, i_, sp, at_col | smsim.f_, es_, es_d, e_, i_, sp, at_col | TestFortranIO::format_helpers, e_format_and_format_engine, fortran_io_formats, es_d_and_non_finite_fields, TestParamsio::write_params |
| fortran_io.ld_int, ld_real, ld_str, ld_line | smsim.ld_int, ld_real, ld_str, ld_line | TestFortranIO::list_directed_write_matches_gfortran, ld_real_nonfinite_width, TestExtreme::ldreal_non_finite_and_special_values, TestParamsio::write_params |
| fortran_io.ffmt, D | smsim.ffmt, smsim.D | TestFortranIO::e_format_and_format_engine |
| fortran_io.strtof, read_f, read_i | smsim.strtof, read_f, read_i | TestFortranIO::strtof_is_the_nearest_single, read_f_rules, fortran_io_formats, TestStandaloneUtil::rcc_rcf_rci_all_cases |
| fortran_io.Records, Console | smsim.Records, smsim.Console | TestFortranIO::records_list_directed_reads, records_skipcmnt, console_reads_like_standard_input, TestStandaloneUtil::skipcmnt_and_records, TestParams::read_params_matches_fortran |
| util.trim_text | smsim.trim_text | TestParams::read_params_matches_fortran (file names, date) |
| util.fmax, fmin | smsim.fmax, smsim.fmin | TestSpect::spect_scale, TestCloseout::stress_without_branch_keeps_previous_value |
| util.date_and_time | smsim.date_and_time | TestStandaloneUtil::date_and_time_format_matches_fortran_intrinsic |
| f32math.powf, expf, logf, log10f, cosf, sinf, atanf, tanhf, coshf, tanf and the v* array forms | smsim.powf, expf, logf, log10f, cosf, sinf, atanf, tanhf, coshf, tanf (arrays accepted) | TestF32math::c_function_equals_c_runtime |
| f32math.sqrtf | smsim.sqrtf | TestF32math::sqrtf_is_correctly_rounded_and_nan_for_negative |
| f32math.sin, cos, tan, atan, acos, atan2, sqrt, exp, log10, power, pi | smsim.f32_sin, f32_cos, f32_tan, f32_atan, f32_acos, f32_atan2, f32_sqrt, f32_exp, f32_log10, f32_power, f32_pi | TestF32math::ieee_results_for_arguments_outside_the_domain, TestF32math::f32_pi_is_four_atan_one, TestStandaloneUtil::distaz_grid |
| f32math.ifix, wrap32, real_range, real_range_vec, pick_real, choose32 | smsim.ifix, wrap32, real_range, real_range_vec, pick_real, choose32 | TestF32math::ieee_results_for_arguments_outside_the_domain, TestF32math::real_range_and_pick_real, TestRng::out_of_range_seed_gives_int_min |
| f32math CRT loader (CRT_AVAILABLE) | smsim.crt_available, smsim.crt_call | TestF32math::c_runtime_is_available |
| constants.PI, TWOPI, PIDIV2 | smsim.constants | TestSpect (every spectrum test uses them) |
| spect32.Spect32 (scalar and vec) | smsim.Spect32 | TestSpect::spect32_factors_and_amp_exact, spect32_instrument_options_exact, spect32_vec_equals_scalar_and_fortran |
| rng.Rng, iseed_from_seed | smsim.Rng, smsim.iseed_from_seed | TestRng |
| response.poles_zeros_values, instrument_response | smsim.poles_zeros_values, smsim.instrument_response | TestStandaloneUtil::poles_zeros_values, TestSpect::spect_amp_instruments |
