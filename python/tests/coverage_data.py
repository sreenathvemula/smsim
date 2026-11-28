"""The table of COVERAGE.md: every Fortran program and subprogram reachable from a_ts_drvr.for and gm_rv_drvr.for
(the routines of td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, smsim_util_subs.for, icmpmx.for and
rdrvaa.for), the Python function that ports it and the tests that compare it with the Fortran.

Run `python tests/coverage_data.py` from the python folder to rewrite COVERAGE.md. test_coverage.py checks that the
file is current, that every routine of the source files has a row, that every Python function can be imported and
that every test named exists.
"""

from pathlib import Path

TD = "td_subs_from_make_file.for"
RV = "smsim_subs_for_rv_programs.for"
UT = "smsim_util_subs.for"
BOTH = TD + ", " + RV
REFF = "reff_included_subprograms.for"
FF = "ff_subprograms.for"

# (Fortran routine, source file, Python function, tests)
ROWS = [
    ("a_ts_drvr", "a_ts_drvr.for", "examples/a_ts_drvr.py: run",
     "test_a_ts_drvr.py::test_summary_file_whole, test_a_ts_drvr.py::test_smc_files_whole, test_a_ts_drvr.py::test_summary_numbers"),
    ("gm_rv_drvr", "gm_rv_drvr.for", "examples/gm_rv_drvr.py: run_driver",
     "test_gm_rv_drvr.py::test_gm_rv_drvr_whole_files, test_gm_rv_drvr.py::test_col_header_and_names"),
    ("gm_td", TD, "smsim.timedomain.gm_td",
     "test_td_stages.py::test_gm_td, test_td_stages.py::test_gm_td_sd_sims_file"),
    ("acc_ts", TD, "smsim.timedomain.acc_ts",
     "test_td_stages.py::test_noise_and_window, test_td_stages.py::test_spectrum_stages, test_td_stages.py::test_acceleration_series_and_pga"),
    ("banner", BOTH, "smsim.paramsio.banner", "test_paramsio.py::test_write_params"),
    ("get_params", BOTH, "smsim.params.read_params",
     "test_params.py::test_read_params_matches_fortran, test_params.py::test_read_params_variants_match_fortran, "
     "test_params.py::test_variants_cover_every_get_params_branch, test_params.py::test_ena_bt12_tables_match_fortran, "
     "test_params.py::test_c3t_matches_float32_value, test_params_msgs.py::test_stops_with_message, "
     "test_params_msgs.py::test_missing_pars_file, test_params_msgs.py::test_nslope_reset"),
    ("write_params", BOTH, "smsim.paramsio.write_params",
     "test_paramsio.py::test_write_params, test_paramsio.py::test_every_option_branch_is_in_the_reference_set"),
    ("spect_amp", BOTH, "smsim.spectrum.spect_amp",
     "test_spect.py::test_spect_amp_end_to_end, test_spect.py::test_spect_amp_instruments, "
     "test_f32_exact.py::test_spect32_factors_and_amp_exact, test_f32_exact.py::test_spect32_vec_equals_scalar_and_fortran, "
     "test_closeout.py::test_iaorins5_wwssn_sp_branch, test_closeout.py::test_gsprd_freq_overwrites_common"),
    ("const_am0_gsprd", BOTH, "smsim.path.const_am0_gsprd",
     "test_spect.py::test_const_am0_gsprd, test_f32_exact.py::test_const_am0_gsprd_exact, "
     "test_closeout.py::test_gsprd_freq_overwrites_common"),
    ("gsprd_func", BOTH, "smsim.path.gsprd_func", "test_spect.py::test_const_am0_gsprd, test_f32_exact.py::test_const_am0_gsprd_exact, test_path_misc.py::test_gsprd_variants"),
    ("gsprd_sub", BOTH, "smsim.path.gsprd_sub", "test_spect.py::test_const_am0_gsprd, test_f32_exact.py::test_const_am0_gsprd_exact, test_path_misc.py::test_gsprd_variants"),
    ("gsprd_generalized_stafford", BOTH, "smsim.path.gsprd_generalized_stafford",
     "test_spect.py::test_const_am0_gsprd, test_f32_exact.py::test_const_am0_gsprd_exact, test_path_misc.py::test_gsprd_variants"),
    ("gsprd_optimal_stafford", BOTH, "smsim.path.gsprd_optimal_stafford",
     "test_spect.py::test_const_am0_gsprd, test_f32_exact.py::test_const_am0_gsprd_exact, "
     "test_closeout.py::test_gsprd_optimal_stafford_pwr_dmb_and_delta_gma_nov2011_direct"),
    ("gsprd_freq", BOTH, "smsim.path.gsprd_freq",
     "test_spect.py::test_gsprd_freq, test_stops.py::test_gsprd_freq_no_case, test_closeout.py::test_gsprd_freq_overwrites_common"),
    ("gsprd_pwr_dmb", BOTH, "smsim.path.gsprd_pwr_dmb",
     "test_spect.py::test_gsprd_freq, test_closeout.py::test_gsprd_optimal_stafford_pwr_dmb_and_delta_gma_nov2011_direct"),
    ("delta_gma_nov2011", BOTH, "smsim.path.delta_gma_nov2011",
     "test_spect.py::test_gsprd_freq, test_closeout.py::test_gsprd_optimal_stafford_pwr_dmb_and_delta_gma_nov2011_direct"),
    ("spect_shape", BOTH, "smsim.source.spect_shape",
     "test_spect.py::test_spect_shape, test_stops.py::test_spect_shape_illegal_numsource"),
    ("spect_scale", BOTH, "smsim.source.spect_scale",
     "test_spect.py::test_spect_scale, test_f32_exact.py::test_spect_scale_exact, "
     "test_closeout.py::test_stress_without_branch_keeps_previous_value, "
     "test_stops.py::test_spect_scale_illegal_numsource, test_stops.py::test_spect_scale_source12_stress_below_minimum"),
    ("crustal_amp_factor", BOTH, "smsim.site.crustal_amp_factor", "test_spect.py::test_crustal_amp_factor"),
    ("dimin", BOTH, "smsim.site.dimin", "test_spect.py::test_q_kappa_dimin"),
    ("kappa_f", BOTH, "smsim.site.kappa_f", "test_spect.py::test_q_kappa_dimin"),
    ("q", BOTH, "smsim.path.q",
     "test_spect.py::test_q_kappa_dimin, test_closeout.py::test_q_save_cache_across_params_files, "
     "test_closeout.py::test_q_first_call_with_only_f_zero_does_not_set_the_cache"),
    ("dursource", BOTH, "smsim.duration.dursource", "test_spect.py::test_durations"),
    ("durpath", BOTH, "smsim.duration.durpath", "test_spect.py::test_durations"),
    ("spinsf", BOTH, "smsim.response.spinsf", "test_closeout.py::test_spinsf, test_closeout.py::test_iaorins5_wwssn_sp_branch"),
    ("buttrlcf", BOTH, "smsim.filters.buttrlcf", "test_spect.py::test_buttrlcf_and_high_cut"),
    ("high_cut_filter", BOTH, "smsim.filters.high_cut_filter",
     "test_spect.py::test_buttrlcf_and_high_cut, test_stops.py::test_high_cut_filter_bad_type"),
    ("smsimfas", BOTH, "smsim.spectrum.smsimfas", "test_closeout.py::test_smsimfas"),
    ("bjfv1v2f", BOTH, "smsim.site.bjfv1v2f", "test_closeout.py::test_bjfv1v2f"),
    ("cubic", BOTH, "smsim.site.cubic", "test_closeout.py::test_cubic"),
    ("rmod_calc", BOTH, "smsim.path.rmod_calc",
     "test_spect.py::test_rmod_calc, test_f32_exact.py::test_rmod_calc_exact, test_stops.py::test_rmod_calc_bad_nlines, test_stops.py::test_rmod_calc_bad_iflag"),
    ("qromb", BOTH, "smsim.integrate.qromb",
     "test_closeout.py::test_qromb, test_rv_units.py::test_cl68_numrcl_int, test_stops.py::test_qromb_too_many_steps"),
    ("trapzd", BOTH, "smsim.integrate.trapzd", "test_closeout.py::test_trapzd_levels"),
    ("polint", BOTH, "smsim.integrate.polint", "test_rv_units.py::test_polint, test_stops.py::test_polint_zero_denominator"),
    ("error", BOTH, "smsim.fortran_io.error", "test_closeout.py::test_error_prints_and_stops, test_stops.py::test_error_subroutine"),
    ("qmidpnt", BOTH, "smsim.integrate.qmidpnt",
     "test_closeout.py::test_qmidpnt, test_rv_units.py::test_qmidpnt, test_stops.py::test_qmidpnt_too_many_steps"),
    ("midpnt", BOTH, "smsim.integrate.midpnt", "test_closeout.py::test_midpnt_levels"),
    ("locate", BOTH, "smsim.util.locate", "test_path_misc.py::test_locate, test_td_misc.py::test_accsqint_and_locate"),
    ("odeint", BOTH, "smsim.integrate.odeint",
     "test_rv.py::test_gm_rv, test_rv_trace.py::test_steps_equal, test_stops.py::test_odeint_stepsize_underflow_in_rkqs, test_stops.py::test_odeint_stepsize_below_minimum"),
    ("rkqs", BOTH, "smsim.integrate.rkqs", "test_closeout.py::test_rkck_and_rkqs_steps, test_rv_trace.py::test_steps_equal"),
    ("rkck", BOTH, "smsim.integrate.rkck", "test_closeout.py::test_rkck_and_rkqs_steps, test_rv_trace.py::test_steps_equal"),
    ("gasdev", BOTH, "smsim.rng.Rng.gasdev",
     "test_rng.py::test_gasdev_within_2_ulp, test_rng.py::test_gasdev_then_ran1_share_state, "
     "test_smc_rng_extra.py::test_generators_for_clock_sized_seeds"),
    ("ran1", BOTH, "smsim.rng.Rng.ran1",
     "test_rng.py::test_ran1_exact, test_smc_rng_extra.py::test_generators_for_clock_sized_seeds"),
    ("realft", BOTH, "smsim.fft.realft", "test_td_fft.py::test_fft_matches_fortran, test_td_fft.py::test_realft_convention"),
    ("four1", BOTH, "smsim.fft.four1", "test_td_fft.py::test_fft_matches_fortran"),
    ("sort", BOTH, "smsim.util.sort", "test_closeout.py::test_sort_and_sort2_with_equal_keys"),
    ("h4rjb2rrup_f", BOTH, "smsim.path.h4rjb2rrup_f",
     "test_path_misc.py::test_h4rjb2rrup_f, test_path_misc.py::test_h4rjb2rrup_f_bad_case, test_stops.py::test_h4rjb2rrup_bad_case"),
    ("get_npts_for_td_calcs", TD, "smsim.window.get_npts_for_td_calcs",
     "test_td_npts.py::test_npts, test_stops.py::test_get_npts_for_td_calcs_stops"),
    ("wind_box", TD, "smsim.window.wind_box", "test_td_misc.py::test_wind_box"),
    ("wind_exp", TD, "smsim.window.wind_exp", "test_td_misc.py::test_wind_exp"),
    ("fork", TD, "smsim.fft.fork", "test_fas_td_fork.py::test_fork_matches_fortran, test_fas_td_fork.py::test_fork_is_scaled_dft"),
    ("mean", TD, "smsim.util.mean", "test_closeout.py::test_mean"),
    ("dcdt", TD, "smsim.timedomain.dcdt", "test_td_misc.py::test_mnmax_and_trend_removal"),
    ("rmvtrend", TD, "smsim.timedomain.rmvtrend", "test_td_misc.py::test_mnmax_and_trend_removal"),
    ("accsqint", TD, "smsim.timedomain.accsqint", "test_td_misc.py::test_accsqint_and_locate"),
    ("avgsq_realft", TD, "smsim.fft.avgsq_realft", "test_td_fft.py::test_avgsq_realft_matches_float32_loop"),
    ("acc2vd", TD, "smsim.timedomain.acc2vd", "test_td_misc.py::test_acc2vd"),
    ("trapezoidal_integration", TD, "smsim.timedomain.trapezoidal_integration", "test_closeout.py::test_trapezoidal_integration"),
    ("rd_calc", TD, "smsim.oscillator.rd_calc", "test_td_misc.py::test_oscillator"),
    ("rs_calc", TD, "smsim.oscillator.rs_calc", "test_td_misc.py::test_oscillator, test_td_stages.py::test_response_spectrum"),
    ("smcread", TD, "smsim.smcio.smc_read", "test_smc_rng_extra.py::test_smc_read"),
    ("smcwrite", TD, "smsim.smcio.smc_write",
     "test_td_misc.py::test_smc_write_identical_to_fortran, test_smc_rng_extra.py::test_smc_write_with_coordinates_identical_to_fortran"),
    ("acc2seismo_response", TD, "smsim.tdfilter.acc2seismo_response", "test_gm_add_noise_td_units.py::test_acc2seismo_response"),
    ("get_npw2", TD, "smsim.tdfilter.get_npw2", "test_gm_add_noise_td_units.py::test_get_npw2"),
    ("smcpadf", TD, "smsim.tdfilter.smcpadf", "test_gm_add_noise_td_units.py::test_smcpadf"),
    ("filter", TD, "smsim.tdfilter.filter",
     "test_gm_add_noise_td_units.py::test_filter_dispatch, test_gm_add_noise_td_units.py::test_filter_unknown_type"),
    ("band", TD, "smsim.tdfilter.band", "test_gm_add_noise_td_units.py::test_butterworth_and_notch"),
    ("notch", TD, "smsim.tdfilter.notch", "test_gm_add_noise_td_units.py::test_butterworth_and_notch"),
    ("locut", TD, "smsim.tdfilter.locut", "test_gm_add_noise_td_units.py::test_butterworth_and_notch"),
    ("hicut", TD, "smsim.tdfilter.hicut", "test_gm_add_noise_td_units.py::test_butterworth_and_notch"),
    ("icmpmx", "icmpmx.for", "smsim.oscillator.icmpmx", "test_td_misc.py::test_oscillator"),
    ("rdrvaa", "rdrvaa.for", "smsim.oscillator.rdrvaa", "test_td_misc.py::test_oscillator"),
    # random-vibration routines (smsim_subs_for_rv_programs.for only)
    ("gm_rv", RV, "smsim.rv.gm_rv",
     "test_rv.py::test_gm_rv, test_rv_extra.py::test_gm_rv_iaorins3, test_rv_extra.py::test_stale_osc_crrctn_no_branch, "
     "test_rv_extra.py::test_screen_messages_out_of_table"),
    ("get_motion", RV, "smsim.rv.get_motion",
     "test_rv.py::test_motion_from_moments, test_rv.py::test_setup_values, test_rv_extra.py::test_dur4n_block, "
     "test_rv_extra.py::test_dur4n_off_by_default_is_ynull, test_rv_extra.py::test_osc_crrctn_6_as_first_call_is_zero_duration"),
    ("amom_rv", RV, "smsim.rv.amom_rv", "test_rv_extra.py::test_amom_rv_and_derivs_direct, test_rv_trace.py::test_moments_equal"),
    ("derivs", RV, "smsim.rv.derivs", "test_rv_extra.py::test_amom_rv_and_derivs_direct, test_rv_trace.py::test_derivs_calls_and_sums_equal"),
    ("get_fup", RV, "smsim.rv.get_fup", "test_rv_units.py::test_get_fup"),
    ("cl68_numrcl_int", RV, "smsim.peakfactor.cl68_numrcl_int", "test_rv_units.py::test_cl68_numrcl_int, test_rv_units.py::test_cl68_zup_input"),
    ("cl68_integrand", RV, "smsim.peakfactor.cl68_integrand", "test_rv_units.py::test_cl68_integrand"),
    ("pf_dk80eq2pdf", RV, "smsim.peakfactor.pf_dk80eq2pdf", "test_rv_units.py::test_pf_dk80eq2pdf"),
    ("dk80eq2pdf", RV, "smsim.peakfactor.dk80eq2pdf", "test_rv_units.py::test_dk80eq2pdf"),
    ("bt12osc_eval_eq", RV, "smsim.duration.bt12osc_eval_eq", "test_rv_units.py::test_bt12osc_eval_eq"),
    ("drms_dex_f", RV, "smsim.duration.drms_dex_f",
     "test_rv_units.py::test_drms_dex_f, test_rv_extra.py::test_screen_messages_out_of_table"),
    ("bt12_td_rv_for_pga_or_pgv_f", RV, "smsim.duration.bt12_td_rv_for_pga_or_pgv_f", "test_rv_units.py::test_bt12_td_rv"),
    # utility routines (smsim_util_subs.for)
    ("rcc", UT, "smsim.util.rcc", "test_standalone_util.py::test_rcc_rcf_rci_all_cases, test_standalone_util.py::test_rc_long_strings_are_read"),
    ("rcf", UT, "smsim.util.rcf", "test_standalone_util.py::test_rcc_rcf_rci_all_cases"),
    ("rci", UT, "smsim.util.rci", "test_standalone_util.py::test_rcc_rcf_rci_all_cases"),
    ("tabs_rmv", UT, "smsim.util.tabs_rmv", "test_standalone_util.py::test_trim_upstr_tabs_rmv"),
    ("sort2", UT, "smsim.util.sort2",
     "test_closeout.py::test_sort_and_sort2_with_equal_keys, test_td_misc.py::test_avg_std_and_sort2, "
     "test_standalone_util.py::test_sort2_matches_fortran_quicksort_including_ties"),
    ("skip", UT, "smsim.util.skip", "test_standalone_util.py::test_skip"),
    ("upstr", UT, "smsim.util.upstr", "test_standalone_util.py::test_trim_upstr_tabs_rmv"),
    ("trim_c", UT, "smsim.util.trim_c", "test_standalone_util.py::test_trim_upstr_tabs_rmv, test_standalone_util.py::test_trim_c_tab_only_string_is_undefined"),
    ("get_lun", UT, "smsim.util.get_lun", "test_standalone_util.py::test_get_lun"),
    ("skipcmnt", UT, "smsim.util.skipcmnt", "test_standalone_util.py::test_skipcmnt_and_records"),
    ("harmoscf", UT, "smsim.response.harmoscf", "test_path_misc.py::test_harmoscf, test_f32_exact.py::test_spect32_instrument_options_exact"),
    ("mnmax", UT, "smsim.util.mnmax", "test_td_misc.py::test_mnmax_and_trend_removal"),
    ("mnmaxidx", UT, "smsim.util.mnmaxidx", "test_td_misc.py::test_mnmax_and_trend_removal"),
    ("avg_std", UT, "smsim.util.avg_std", "test_td_misc.py::test_avg_std_and_sort2"),
    ("distaz", UT, "smsim.util.distaz",
     "test_standalone_util.py::test_distaz_grid, test_smc_rng_extra.py::test_smc_write_with_coordinates_identical_to_fortran"),
    ("time_diff", UT, "smsim.util.time_diff", "test_standalone_util.py::test_time_diff"),
    ("poles_zeros_response", UT, "smsim.response.poles_zeros_response", "test_path_misc.py::test_poles_zeros_response, test_f32_exact.py::test_spect32_instrument_options_exact"),
    ("poles_zeros_values", UT, "smsim.response.poles_zeros_values", "test_standalone_util.py::test_poles_zeros_values"),
    ("get_avg", UT, "smsim.util.get_avg", "test_standalone_util.py::test_get_avg"),
    # standalone programs and subprograms of other source files
    ("gm_td_drvr", "gm_td_drvr.for", "examples/gm_td_drvr.py: run_driver",
     "test_gm_td_drvr.py::test_gm_td_drvr, test_gm_td_drvr.py::test_gm_td_keeps_psv_of_every_simulation"),
    ("fas_drvr", "FAS_DRVR.FOR", "examples/fas_drvr.py: run_driver", "test_fas_drvr.py::test_fas_drvr"),
    ("fas_td_drvr", "fas_td_drvr.for", "examples/fas_td_drvr.py: run_driver", "test_fas_td_drvr.py::test_fas_td_drvr"),
    ("tbl_rv_drvr", "tbl_rv_drvr.for", "examples/tbl_rv_drvr.py: run_driver", "test_tbl_rv_drvr.py::test_tbl_rv_drvr"),
    ("construct_fname", "tbl_rv_drvr.for", "examples/tbl_rv_drvr.py: construct_fname", "test_tbl_rv_drvr.py::test_tbl_rv_drvr"),
    ("fs_td", "fs_td.for", "smsim.fs_td.fs_td", "test_fas_td_fs_td.py::test_fs_td, test_fas_td_drvr.py::test_fas_td_drvr"),
    ("gm_add_noise_td", "gm_add_noise_td.for", "smsim.addnoise.gm_add_noise_td",
     "test_gm_add_noise_td.py::test_scalars, test_gm_add_noise_td.py::test_response_spectra, "
     "test_gm_add_noise_td.py::test_saved_series, test_gm_add_noise_td.py::test_fourier_spectrum, "
     "test_gm_add_noise_td.py::test_invalid_itype_mean_raises, test_gm_add_noise_td.py::test_example_script"),
    ("ratios_of_loop_program_output", "ratios_of_loop_program_output.for", "smsim.ratios.run",
     "test_ratios.py::test_case, test_ratios.py::test_cases_cover_every_branch, test_ratios.py::test_listread_matches_fortran, "
     "test_ratios.py::test_skip_past_end_raises, test_ratios.py::test_ratio_row"),
    ("fmrsk_loop_fas_drvr", "fmrsk_loop_fas_drvr.for", "examples/fmrsk_loop_fas_drvr.py: run",
     "test_fmrsk_fas.py::test_case, test_fmrsk_fas.py::test_stop"),
    ("compute_write_fas", "fmrsk_loop_fas_drvr.for", "examples/fmrsk_loop_fas_drvr.py: compute_write_fas",
     "test_fmrsk_fas.py::test_case"),
    ("tmrsk_loop_rv_drvr", "tmrsk_loop_rv_drvr.for", "examples/tmrsk_loop_rv_drvr.py: run",
     "test_tmrsk_rv.py::test_case, test_tmrsk_rv.py::test_stop"),
    ("tskfromloopmrfromfilerv_drvr", "TSKfromLoop.MRfromFile.rv_drvr.for",
     "examples/TSKfromLoop_MRfromFile_rv_drvr.py: run",
     "test_tsk_rv.py::test_case, test_tsk_rv.py::test_stop, test_tsk_rv.py::test_missing_mr_file"),
    ("tmrsk_loop_rv_drvr_for_cy14_gamma_adjustment", "tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params.for",
     "examples/tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params.py: run",
     "test_sea22_rv.py::test_case, test_sea22_rv.py::test_stop"),
    ("tmrs_loop_rv_drvr_core", "tmrsk_loop_rv_drvr.for, TSKfromLoop.MRfromFile.rv_drvr.for, "
     "tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params.for", "smsim.looprv.RvLoop.point",
     "test_tmrsk_rv.py::test_case, test_tsk_rv.py::test_case, test_sea22_rv.py::test_case"),
    ("tmrsk_loop_td_drvr", "tmrsk_loop_td_drvr.for", "examples/tmrsk_loop_td_drvr.py: run",
     "test_tmrsk_td.py::test_case, test_tmrsk_td.py::test_stop"),
    ("crustal_amps_interpolate", "crustal_amps_interpolate.for", "smsim.crustal_amps.run_crustal_amps_interpolate",
     "test_crustal_amps.py::test_program_output_matches_fortran, test_crustal_amps.py::test_program_requires_valid_frequency_line, "
     "test_crustal_amps.py::test_example_script_writes_the_same_file, "
     "test_crustal_amps.py::test_tables_larger_than_the_fortran_arrays_are_read_and_used"),
    ("crustal_amps_interpolate_function", "crustal_amps_interpolate_function.for",
     "smsim.crustal_amps.crustal_amps_interpolate_function",
     "test_crustal_amps.py::test_function_all_types_and_tables, test_crustal_amps.py::test_function_ends_and_bad_type"),
    ("get_date", "DATETIME.FOR", "smsim.util.get_date",
     "test_standalone_util.py::test_microsoft_date_and_time_layout, test_datetime_lahey.py::test_get_date_and_get_time_lahey_style"),
    ("get_time", "DATETIME.FOR", "smsim.util.get_time",
     "test_standalone_util.py::test_microsoft_date_and_time_layout, test_datetime_lahey.py::test_get_date_and_get_time_lahey_style"),
    # reff.for
    ("compute_reff", "reff.for", "smsim.reff.run_reff",
     "test_reff_program.py::test_reff_outputs_match_fortran, test_reff_program.py::test_all_options_are_covered_by_the_cases, "
     "test_reff_program.py::test_example_script_writes_the_same_files, "
     "test_reff_program.py::test_inputs_larger_than_the_fortran_arrays_are_accepted"),
    ("finddistanceandazimuth", "reff.for", "smsim.reff.find_distance_and_azimuth", "test_reff_subs.py::test_find_distance_and_azimuth"),
    ("findsubfaultdistance", "reff.for", "smsim.reff.find_subfault_distance", "test_reff_subs.py::test_find_subfault_distance"),
    ("getinputparameters", "reff.for", "smsim.reff.get_input_parameters",
     "test_reff_subs.py::test_get_input_parameters_all_cases, test_reff_subs.py::test_get_input_parameters_stops"),
    ("site_coords_in_degrees", "reff.for", "smsim.reff.site_coords_in_degrees", "test_reff_subs.py::test_site_coords_in_degrees"),
    ("writepar", "reff.for", "smsim.reff.write_par", "test_reff_program.py::test_reff_outputs_match_fortran"),
    ("compute_distances", "reff.for", "smsim.reff.compute_distances", "test_reff_program.py::test_reff_outputs_match_fortran"),
    # reff_included_subprograms.for and ff_subprograms.for (same code in both unless a separate row says otherwise)
    ("zbrent", REFF, "smsim.reff.zbrent",
     "test_reff_subs.py::test_zbrent_on_polynomials_and_rational_functions, test_reff_subs.py::test_zbrent_on_gsprd_q_avg_f, "
     "test_reff_subs.py::test_zbrent_unbracketed_root_raises, test_reff_subs.py::test_zbrent_iteration_limit_raises"),
    ("zbrent", FF, "smsim.ff_subs.zbrent",
     "test_ff_subs.py::test_zbrent_converges_like_the_ff_version, test_ff_subs.py::test_zbrent_unbracketed_root_prints_and_stops, "
     "test_ff_subs.py::test_zbrent_iteration_limit_prints_and_returns_b, "
     "test_ff_subs.py::test_gsprd_functions_and_zbrent_on_gsprd_q_avg_f_match_ff_build"),
    ("dist_3df", REFF, "smsim.reff.dist_3df",
     "test_reff_subs.py::test_dist_3df_grid, test_reff_subs.py::test_dist_3df_stops_when_no_region_matches"),
    ("dist_3df", FF, "smsim.ff_subs.dist_3df", "test_ff_subs.py::test_dist_3df_geographic_and_cartesian_grids_and_debug_lines"),
    ("find_h", REFF + ", " + FF, "smsim.reff.find_h",
     "test_reff_subs.py::test_find_h_all_cases_and_nan, test_ff_subs.py::test_find_h_all_cases_and_nan"),
    ("km2deg_f", REFF + ", " + FF, "smsim.reff.km2deg_f",
     "test_reff_subs.py::test_km2deg_f_grid, test_reff_subs.py::test_km2deg_f_outside_table_raises, test_ff_subs.py::test_km2deg_f_matches_ff_build"),
    ("deg2km_f", REFF + ", " + FF, "smsim.reff.deg2km_f",
     "test_reff_subs.py::test_deg2km_f_grid, test_reff_subs.py::test_deg2km_f_beyond_70_raises, test_ff_subs.py::test_deg2km_f_matches_ff_build"),
    ("yintrf", REFF + ", " + FF, "smsim.reff.yintrf", "test_reff_subs.py::test_yintrf, test_ff_subs.py::test_yintrf_matches_ff_build"),
    ("locate_d", REFF + ", " + FF, "smsim.reff.locate_d",
     "test_reff_subs.py::test_locate_nr_and_locate_d, test_ff_subs.py::test_locate_d_matches_ff_build"),
    ("gsprd_f", REFF + ", " + FF, "smsim.reff.gsprd_f_setup",
     "test_reff_subs.py::test_gsprd_f_gsprd_q_f_gsprd_q_avg_f, test_reff_subs.py::test_gsprd_f_reference_distance_not_one, "
     "test_reff_subs.py::test_gsprd_setup_accepts_more_than_ten_segments, "
     "test_ff_subs.py::test_gsprd_functions_and_zbrent_on_gsprd_q_avg_f_match_ff_build"),
    ("gsprd_q_f", REFF + ", " + FF, "smsim.reff.gsprd_q_f_setup",
     "test_reff_subs.py::test_gsprd_f_gsprd_q_f_gsprd_q_avg_f, test_ff_subs.py::test_gsprd_functions_and_zbrent_on_gsprd_q_avg_f_match_ff_build"),
    ("gsprd_q_avg_f", REFF + ", " + FF, "smsim.reff.gsprd_q_avg_f_setup",
     "test_reff_subs.py::test_gsprd_f_gsprd_q_f_gsprd_q_avg_f, test_reff_subs.py::test_zbrent_on_gsprd_q_avg_f, "
     "test_ff_subs.py::test_gsprd_functions_and_zbrent_on_gsprd_q_avg_f_match_ff_build"),
    ("q_f", REFF + ", " + FF, "smsim.reff.q_f_setup",
     "test_reff_subs.py::test_q_f, test_ff_subs.py::test_q_f_matches_ff_build, "
     "test_ff_rv_identity.py::test_q_f_differs_only_in_the_end_of_file_character"),
]


REFF = "reff_included_subprograms.for"
FF = "ff_subprograms.for"
RVTD = "rv_td_subs.for"
RECIPES = "recipes.for"
RVS = "rv_subs.for"

# Copies of a routine in other source files whose code is identical after comments, blanks and case are removed
# (test_source_copies.py for rv_td_subs.for, rv_subs.for and recipes.for, test_ff_rv_identity.py for the others,
# `reference/harness/diff_subprograms.py` for the standalone files): one port and one test serve every copy.
COPIES = {
    "acc_ts": ["acc_ts.for"], "gm_td": ["gm_td.for"], "get_npts_for_td_calcs": ["get_npts_for_td_calcs.for"],
    "wind_box": ["wind_box.for"], "wind_exp": ["wind_exp.for"],
    "bt12osc_eval_eq": ["bt12osc_eval_eq.for"], "drms_dex_f": ["drms_dex_f.for"],
    "bt12_td_rv_for_pga_or_pgv_f": ["bt12_td_rv_for_pga_or_pgv_f.for"],
    "cl68_integrand": ["cl68_integrand.for"], "cl68_numrcl_int": ["cl68_numrcl_int.for"],
    "dk80eq2pdf": ["DK80eq2PDF.for"], "pf_dk80eq2pdf": ["PF_DK80eq2PDF.for"],
    "gm_rv": [RVS], "get_motion": [RVS], "amom_rv": [RVS], "derivs": [RVS], "get_fup": [RVS],
    "trim_c": [REFF], "upstr": [REFF], "skip": [REFF], "skipcmnt": [REFF],
}
for _n in ("qromb", "trapzd", "polint", "error", "qmidpnt", "midpnt", "locate", "odeint", "rkqs", "rkck", "gasdev",
           "ran1", "realft", "four1", "sort"):
    COPIES.setdefault(_n, []).append(RECIPES)
COPIES["locate"].append(REFF)
for _n in ("banner", "get_params", "write_params", "spect_amp", "const_am0_gsprd", "gsprd_func", "gsprd_sub",
           "gsprd_generalized_stafford", "gsprd_optimal_stafford", "gsprd_freq", "gsprd_pwr_dmb", "delta_gma_nov2011",
           "spect_shape", "spect_scale", "crustal_amp_factor", "dimin", "kappa_f", "q", "dursource", "durpath", "spinsf",
           "buttrlcf", "high_cut_filter", "smsimfas", "bjfv1v2f", "cubic", "rmod_calc"):
    COPIES.setdefault(_n, []).append(RVTD)
ROWS = [(n, s + "".join(", " + c for c in COPIES.get(n, []) if c not in s), p, t) for n, s, p, t in ROWS]


# Option branches of get_params (one Fortran routine, many branches): (branch, tests)
GET_PARAMS_BRANCHES = [
    ("outdated params file date (message, stop)", "test_params_msgs.py::test_stops_with_message"),
    ("title, rho, beta, prtitn, rtp, fs", "test_params.py::test_read_params_matches_fortran"),
    ("numsource 1 to 13; pf_a, pd_a, pf_b, pd_b", "test_params.py::test_read_params_variants_match_fortran"),
    ("istress_model 1 (stressc, dlsdm, amagc, fbdfa), 2, 3, 4 and 5 (no model)", "test_params.py::test_read_params_variants_match_fortran"),
    ("numsource 12: mag4eps1 = -c1_eps/c2_eps, or -9.9 for c2_eps = 0", "test_params.py::test_read_params_variants_match_fortran"),
    ("numsource 3 to 10: stressc = dlsdm = 0", "test_params.py::test_read_params_variants_match_fortran"),
    ("nlines_f_ff 0, 1, 2, 3 (transition coefficients in float32), 999, 1000", "test_params.py::test_variants_cover_every_get_params_branch, test_params.py::test_c3t_matches_float32_value"),
    ("nlines_f_ff invalid (message, stop)", "test_params_msgs.py::test_stops_with_message"),
    ("i_gsprd_option 0 to 5 (segment table), 6 (xi_gsprd), 7", "test_params.py::test_read_params_variants_match_fortran"),
    ("fr1 < 0 and fr1 >= 0 (Q parameters)", "test_params.py::test_read_params_variants_match_fortran"),
    ("path duration, site amplification and diminution tables", "test_params.py::test_read_params_matches_fortran"),
    ("nslope < 4, not a multiple of 4, multiple of 4", "test_params_msgs.py::test_nslope_reset"),
    ("itype_hcfilt 0, 1, 2; invalid (message, stop)", "test_params.py::test_read_params_variants_match_fortran, test_params_msgs.py::test_stops_with_message"),
    ("osc_crrctn 0 to 5 and the Trms4osc pars file names", "test_params.py::test_read_params_variants_match_fortran"),
    ("tdflag false with osc_crrctn 3 to 5: pars files read (WNA, ENA)", "test_params.py::test_ena_bt12_tables_match_fortran"),
    ("tdflag false with osc_crrctn 3 to 5: pars file missing (message, stop)", "test_params_msgs.py::test_missing_pars_file"),
    ("tdflag true: window (indxwind 0, 1) and timing lines (iran_type 0, 1)", "test_params.py::test_read_params_variants_match_fortran"),
]


def render():
    out = ["# Coverage: Fortran routines, Python functions and the tests that compare them", "",
           "Every program and subprogram of every `.for` and `.FOR` file in `05_boore_software/smsim/source_code/`. Tests are",
           "in `python/tests/`, written `file::test`. A test that compares with the Fortran loads a reference written by a",
           "Fortran driver in `reference/harness/` (see `reference/harness/README.md`); program tests compare whole output files",
           "token by token. A routine that exists in several source files with the same code (after comments, blanks and case",
           "are removed) has one row that names all the files: one port and one test serve every copy (`test_source_copies.py`,",
           "`test_ff_rv_identity.py`, `reference/harness/diff_subprograms.py`). Where the copies differ, each has its own row.",
           "This file is written by `python tests/coverage_data.py`; `test_coverage.py` checks it against the source files.", "",
           "| Fortran routine | source file | Python function | test(s) |", "|---|---|---|---|"]
    for name, src, py, tests in ROWS:
        out.append(f"| {name} | {src} | {py} | {tests.replace(', ', '<br>')} |")
    out += ["", "## Option branches of get_params", "", "| branch | test(s) |", "|---|---|"]
    for br, tests in GET_PARAMS_BRANCHES:
        out.append(f"| {br} | {tests.replace(', ', '<br>')} |")
    out += ["", "## Reproduced Fortran behaviour", "",
            "- `gsprd_freq` overwrites its arguments `r_ref` (option 2) and `r1_dmb_gsprd` (option 1), which are COMMON",
            "  variables in `spect_amp`: `spectrum.gsprd_freq_side_effects`, called by `gm_rv` and `acc_ts`.",
            "  `acc_ts` calls `const_am0_gsprd` for every series, so a params file with option 2 and `r_ref /= 1` gives",
            "  different constants for the first and later series, as in Fortran. Test: `test_closeout.py::test_gsprd_freq_overwrites_common`.",
            "- `q` keeps `qt1`, `qt2`, `st` from its first call (SAVE): `path.QCache`. The two drivers read one params file per",
            "  process, so the cache does not change their output. Test: `test_closeout.py::test_q_save_cache_across_params_files`.",
            "- `istress_model` with no branch leaves `stress` as it was: `spect_scale(..., prev_stress)`.",
            "  Test: `test_closeout.py::test_stress_without_branch_keeps_previous_value`.",
            "- `osc_crrctn` outside 0 to 5 leaves `trms` and `avib` as the previous call left them, 0 before any call: `rv.RvCommon`.",
            "  Fields that an early ynull return leaves unset keep the previous values as well. Test: `test_rv_extra.py`.",
            "- `get_motion` dur4n block (`iflag = 0` switches it off): `motion_from_moments(..., dur4n_block=True)`, tested against a copy of",
            "  the Fortran source with `iflag = 1` (`reference/harness/build_rv_extra.sh`).",
            "- `spect_amp` branch `iaorins = 5` (WWSSN-SP with `spinsf`) is commented out in the Fortran: as shipped `h = 1`;",
            "  `spinsf_branch=True` runs the commented code, tested against a copy of the source with the lines uncommented.",
            "- `get_fup` override prompt is commented out in the Fortran: `get_fup(..., ask=callable)` ports it; test",
            "  `test_rv_extra.py::test_get_fup_override_prompt` compares with a copy of the source with the lines uncommented.",
            "- `sort` and `sort2` repeat the Numerical Recipes quicksort, so equal keys come out in the Fortran order.",
            "- `SMCWrite` prints the file name line to the screen and sets `real_head(17)` with `distaz` when both coordinate pairs are set.",
            "- `gm_td` writes `SD_sims.out` (`sd_sims=` argument; every row is divided by the omega of the last period, as in Fortran).",
            "- `get_params` computes the finite-fault transition coefficients (`c0t` to `c3t`) in float32 in the Fortran order,",
            "  because `c3t_f_ff` is a difference of nearly equal terms (5.59e-9) that `write_params` prints.",
            "- Fortran `stop` after a message raises `FortranStop` (a `ValueError` or `RuntimeError`). Fortran `pause` prints",
            "  `PAUSE <message>` to stderr and raises `FortranRuntimeError`: the pause of `sort2` and of `zbrent` in reff ends the",
            "  Fortran program at the end of standard input, after the parameters file and the header of the distances file are",
            "  written, and Python writes the same two files before raising. `sort` in the RV and TD copies stops with",
            "  ` NSTACK too small in sort; QUIT!!!` instead of pausing, and so does the port.",
            "- Undefined Fortran behaviour raises ValueError: an all-blank string given to RCC, RCF or RCI (CSTR(0:0) is read),",
            "  a string of only tabs given to trim_c (nchar1 and nchar2 unset), a latitude outside 0 to 70 degrees in km2deg_f, an",
            "  absolute latitude above 70 in deg2km_f, `get_avg` with n_start = 0.",
            "- Fixed array dimensions of Fortran are not copied: the Python arrays follow the input (BT12 tables larger than 13 by 15,",
            "  crustal amplification tables above 2000 points, more than 10000 output frequencies, more than 10 spreading segments,",
            "  300 sites or 200 subfaults in reff, RCC/RCF/RCI strings above 1000 and 500 characters, more than 60 columns in the",
            "  ratios program, `pf_dk80eq2pdf` beyond 10000 grid points). The stack of the quicksort (NSTACK = 50, about 3e8 keys) is kept",
            "  because the pause branch is tested with a smaller NSTACK (`test_sort2_nstack.py`).",
            "- `DATETIME.FOR` calls the Lahey routines DATE and TIME, which gfortran does not have. `get_date` and `get_time` reproduce the",
            "  Microsoft layout from the commented-out code in the same file (mm/dd/yyyy and hh:mm:ss.cc), which the driver",
            "  `test_standalone_util.for` runs with the same statements. The style `lahey` (mm/dd/yy and hh:mm:ss) is an assumption, tested",
            "  against the file's own code with stand-in DATE and TIME routines (`test_datetime_lahey.py`), not against the real Lahey routines.",
            "- `reff.for` does not compile with gfortran because the prompt uses the Microsoft edit descriptor `(a\\)`. `build_standalone.sh`",
            "  compiles a copy in which only that format is `(a)`. The original `crustal_amps_interpolate.for` needs a `locate` that none of the",
            "  files it includes provide, so the build links the one of `reff_included_subprograms.for`.",
            "- `x**2.` and `x**slope` with a real exponent are powf calls of the C runtime (an integer exponent is a product). `smsim.reff` and `smsim.ff_subs` call the same powf, sinf, cosf, acosf and atan2f through `smsim.f32math`, so `find_subfault_distance`, `find_distance_and_azimuth` and the `dist_3df` azimuth are tested for exact equality. `exsim.geometry` imports these functions from `smsim.reff`.",
            "- `gm_add_noise_td.for` is not linked by any program and is out of date with the other source files (nine-argument `filter`, undefined",
            "  `rscalc_interp_acc`). It is tested against a patched copy (`build_gm_add_noise_td.sh`); `examples/gm_add_noise_td.py` is a driver of our own design.",
            "- Not reproduced (undefined behaviour or a gfortran artefact): equal names for the summary and output file of the ratios program",
            "  (gfortran writes both units into one file at overlapping positions); screen messages written during the loops of the loop programs",
            "  (elapsed times are Python clock values and are skipped in the comparison).",
            ""]
    return "\n".join(out)


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1] / "COVERAGE.md"
    path.write_text(render(), encoding="utf-8")
    print("wrote", path)
