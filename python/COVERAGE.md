# Coverage: Fortran routines, Python functions and the tests that compare them

Every program and subprogram of every `.for` and `.FOR` file in `05_boore_software/smsim/source_code/`. Tests are
in `python/tests/`, written `file::test`. A test that compares with the Fortran loads a reference written by a
Fortran driver in `reference/harness/` (see `reference/harness/README.md`); program tests compare whole output files
token by token. A routine that exists in several source files with the same code (after comments, blanks and case
are removed) has one row that names all the files: one port and one test serve every copy (`test_source_copies.py`,
`test_ff_rv_identity.py`, `reference/harness/diff_subprograms.py`). Where the copies differ, each has its own row.
This file is written by `python tests/coverage_data.py`; `test_coverage.py` checks it against the source files.

| Fortran routine | source file | Python function | test(s) |
|---|---|---|---|
| a_ts_drvr | a_ts_drvr.for | examples/a_ts_drvr.py: run | test_a_ts_drvr.py::test_summary_file_whole<br>test_a_ts_drvr.py::test_smc_files_whole<br>test_a_ts_drvr.py::test_summary_numbers |
| gm_rv_drvr | gm_rv_drvr.for | examples/gm_rv_drvr.py: run_driver | test_gm_rv_drvr.py::test_gm_rv_drvr_whole_files<br>test_gm_rv_drvr.py::test_col_header_and_names |
| gm_td | td_subs_from_make_file.for, gm_td.for | smsim.timedomain.gm_td | test_td_stages.py::test_gm_td<br>test_td_stages.py::test_gm_td_sd_sims_file |
| acc_ts | td_subs_from_make_file.for, acc_ts.for | smsim.timedomain.acc_ts | test_td_stages.py::test_noise_and_window<br>test_td_stages.py::test_spectrum_stages<br>test_td_stages.py::test_acceleration_series_and_pga |
| banner | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.paramsio.banner | test_paramsio.py::test_write_params |
| get_params | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.params.read_params | test_params.py::test_read_params_matches_fortran<br>test_params.py::test_read_params_variants_match_fortran<br>test_params.py::test_variants_cover_every_get_params_branch<br>test_params.py::test_ena_bt12_tables_match_fortran<br>test_params.py::test_c3t_matches_float32_value<br>test_params_msgs.py::test_stops_with_message<br>test_params_msgs.py::test_missing_pars_file<br>test_params_msgs.py::test_nslope_reset |
| write_params | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.paramsio.write_params | test_paramsio.py::test_write_params<br>test_paramsio.py::test_every_option_branch_is_in_the_reference_set |
| spect_amp | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.spectrum.spect_amp | test_spect.py::test_spect_amp_end_to_end<br>test_spect.py::test_spect_amp_instruments<br>test_f32_exact.py::test_spect32_factors_and_amp_exact<br>test_f32_exact.py::test_spect32_vec_equals_scalar_and_fortran<br>test_closeout.py::test_iaorins5_wwssn_sp_branch<br>test_closeout.py::test_gsprd_freq_overwrites_common |
| const_am0_gsprd | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.path.const_am0_gsprd | test_spect.py::test_const_am0_gsprd<br>test_f32_exact.py::test_const_am0_gsprd_exact<br>test_closeout.py::test_gsprd_freq_overwrites_common |
| gsprd_func | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.path.gsprd_func | test_spect.py::test_const_am0_gsprd<br>test_f32_exact.py::test_const_am0_gsprd_exact<br>test_path_misc.py::test_gsprd_variants |
| gsprd_sub | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.path.gsprd_sub | test_spect.py::test_const_am0_gsprd<br>test_f32_exact.py::test_const_am0_gsprd_exact<br>test_path_misc.py::test_gsprd_variants |
| gsprd_generalized_stafford | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.path.gsprd_generalized_stafford | test_spect.py::test_const_am0_gsprd<br>test_f32_exact.py::test_const_am0_gsprd_exact<br>test_path_misc.py::test_gsprd_variants |
| gsprd_optimal_stafford | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.path.gsprd_optimal_stafford | test_spect.py::test_const_am0_gsprd<br>test_f32_exact.py::test_const_am0_gsprd_exact<br>test_closeout.py::test_gsprd_optimal_stafford_pwr_dmb_and_delta_gma_nov2011_direct |
| gsprd_freq | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.path.gsprd_freq | test_spect.py::test_gsprd_freq<br>test_stops.py::test_gsprd_freq_no_case<br>test_closeout.py::test_gsprd_freq_overwrites_common |
| gsprd_pwr_dmb | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.path.gsprd_pwr_dmb | test_spect.py::test_gsprd_freq<br>test_closeout.py::test_gsprd_optimal_stafford_pwr_dmb_and_delta_gma_nov2011_direct |
| delta_gma_nov2011 | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.path.delta_gma_nov2011 | test_spect.py::test_gsprd_freq<br>test_closeout.py::test_gsprd_optimal_stafford_pwr_dmb_and_delta_gma_nov2011_direct |
| spect_shape | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.source.spect_shape | test_spect.py::test_spect_shape<br>test_stops.py::test_spect_shape_illegal_numsource |
| spect_scale | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.source.spect_scale | test_spect.py::test_spect_scale<br>test_f32_exact.py::test_spect_scale_exact<br>test_closeout.py::test_stress_without_branch_keeps_previous_value<br>test_stops.py::test_spect_scale_illegal_numsource<br>test_stops.py::test_spect_scale_source12_stress_below_minimum |
| crustal_amp_factor | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.site.crustal_amp_factor | test_spect.py::test_crustal_amp_factor |
| dimin | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.site.dimin | test_spect.py::test_q_kappa_dimin |
| kappa_f | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.site.kappa_f | test_spect.py::test_q_kappa_dimin |
| q | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.path.q | test_spect.py::test_q_kappa_dimin<br>test_closeout.py::test_q_save_cache_across_params_files<br>test_closeout.py::test_q_first_call_with_only_f_zero_does_not_set_the_cache |
| dursource | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.duration.dursource | test_spect.py::test_durations |
| durpath | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.duration.durpath | test_spect.py::test_durations |
| spinsf | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.response.spinsf | test_closeout.py::test_spinsf<br>test_closeout.py::test_iaorins5_wwssn_sp_branch |
| buttrlcf | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.filters.buttrlcf | test_spect.py::test_buttrlcf_and_high_cut |
| high_cut_filter | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.filters.high_cut_filter | test_spect.py::test_buttrlcf_and_high_cut<br>test_stops.py::test_high_cut_filter_bad_type |
| smsimfas | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.spectrum.smsimfas | test_closeout.py::test_smsimfas |
| bjfv1v2f | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.site.bjfv1v2f | test_closeout.py::test_bjfv1v2f |
| cubic | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.site.cubic | test_closeout.py::test_cubic |
| rmod_calc | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, rv_td_subs.for | smsim.path.rmod_calc | test_spect.py::test_rmod_calc<br>test_f32_exact.py::test_rmod_calc_exact<br>test_stops.py::test_rmod_calc_bad_nlines<br>test_stops.py::test_rmod_calc_bad_iflag |
| qromb | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, recipes.for | smsim.integrate.qromb | test_closeout.py::test_qromb<br>test_rv_units.py::test_cl68_numrcl_int<br>test_stops.py::test_qromb_too_many_steps |
| trapzd | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, recipes.for | smsim.integrate.trapzd | test_closeout.py::test_trapzd_levels |
| polint | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, recipes.for | smsim.integrate.polint | test_rv_units.py::test_polint<br>test_stops.py::test_polint_zero_denominator |
| error | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, recipes.for | smsim.fortran_io.error | test_closeout.py::test_error_prints_and_stops<br>test_stops.py::test_error_subroutine |
| qmidpnt | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, recipes.for | smsim.integrate.qmidpnt | test_closeout.py::test_qmidpnt<br>test_rv_units.py::test_qmidpnt<br>test_stops.py::test_qmidpnt_too_many_steps |
| midpnt | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, recipes.for | smsim.integrate.midpnt | test_closeout.py::test_midpnt_levels |
| locate | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, recipes.for, reff_included_subprograms.for | smsim.util.locate | test_path_misc.py::test_locate<br>test_td_misc.py::test_accsqint_and_locate |
| odeint | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, recipes.for | smsim.integrate.odeint | test_rv.py::test_gm_rv<br>test_rv_trace.py::test_steps_equal<br>test_stops.py::test_odeint_stepsize_underflow_in_rkqs<br>test_stops.py::test_odeint_stepsize_below_minimum |
| rkqs | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, recipes.for | smsim.integrate.rkqs | test_closeout.py::test_rkck_and_rkqs_steps<br>test_rv_trace.py::test_steps_equal |
| rkck | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, recipes.for | smsim.integrate.rkck | test_closeout.py::test_rkck_and_rkqs_steps<br>test_rv_trace.py::test_steps_equal |
| gasdev | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, recipes.for | smsim.rng.Rng.gasdev | test_rng.py::test_gasdev_within_2_ulp<br>test_rng.py::test_gasdev_then_ran1_share_state<br>test_smc_rng_extra.py::test_generators_for_clock_sized_seeds |
| ran1 | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, recipes.for | smsim.rng.Rng.ran1 | test_rng.py::test_ran1_exact<br>test_smc_rng_extra.py::test_generators_for_clock_sized_seeds |
| realft | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, recipes.for | smsim.fft.realft | test_td_fft.py::test_fft_matches_fortran<br>test_td_fft.py::test_realft_convention |
| four1 | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, recipes.for | smsim.fft.four1 | test_td_fft.py::test_fft_matches_fortran |
| sort | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for, recipes.for | smsim.util.sort | test_closeout.py::test_sort_and_sort2_with_equal_keys |
| h4rjb2rrup_f | td_subs_from_make_file.for, smsim_subs_for_rv_programs.for | smsim.path.h4rjb2rrup_f | test_path_misc.py::test_h4rjb2rrup_f<br>test_path_misc.py::test_h4rjb2rrup_f_bad_case<br>test_stops.py::test_h4rjb2rrup_bad_case |
| get_npts_for_td_calcs | td_subs_from_make_file.for, get_npts_for_td_calcs.for | smsim.window.get_npts_for_td_calcs | test_td_npts.py::test_npts<br>test_stops.py::test_get_npts_for_td_calcs_stops |
| wind_box | td_subs_from_make_file.for, wind_box.for | smsim.window.wind_box | test_td_misc.py::test_wind_box |
| wind_exp | td_subs_from_make_file.for, wind_exp.for | smsim.window.wind_exp | test_td_misc.py::test_wind_exp |
| fork | td_subs_from_make_file.for | smsim.fft.fork | test_fas_td_fork.py::test_fork_matches_fortran<br>test_fas_td_fork.py::test_fork_is_scaled_dft |
| mean | td_subs_from_make_file.for | smsim.util.mean | test_closeout.py::test_mean |
| dcdt | td_subs_from_make_file.for | smsim.timedomain.dcdt | test_td_misc.py::test_mnmax_and_trend_removal |
| rmvtrend | td_subs_from_make_file.for | smsim.timedomain.rmvtrend | test_td_misc.py::test_mnmax_and_trend_removal |
| accsqint | td_subs_from_make_file.for | smsim.timedomain.accsqint | test_td_misc.py::test_accsqint_and_locate |
| avgsq_realft | td_subs_from_make_file.for | smsim.fft.avgsq_realft | test_td_fft.py::test_avgsq_realft_matches_float32_loop |
| acc2vd | td_subs_from_make_file.for | smsim.timedomain.acc2vd | test_td_misc.py::test_acc2vd |
| trapezoidal_integration | td_subs_from_make_file.for | smsim.timedomain.trapezoidal_integration | test_closeout.py::test_trapezoidal_integration |
| rd_calc | td_subs_from_make_file.for | smsim.oscillator.rd_calc | test_td_misc.py::test_oscillator |
| rs_calc | td_subs_from_make_file.for | smsim.oscillator.rs_calc | test_td_misc.py::test_oscillator<br>test_td_stages.py::test_response_spectrum |
| smcread | td_subs_from_make_file.for | smsim.smcio.smc_read | test_smc_rng_extra.py::test_smc_read |
| smcwrite | td_subs_from_make_file.for | smsim.smcio.smc_write | test_td_misc.py::test_smc_write_identical_to_fortran<br>test_smc_rng_extra.py::test_smc_write_with_coordinates_identical_to_fortran |
| acc2seismo_response | td_subs_from_make_file.for | smsim.tdfilter.acc2seismo_response | test_gm_add_noise_td_units.py::test_acc2seismo_response |
| get_npw2 | td_subs_from_make_file.for | smsim.tdfilter.get_npw2 | test_gm_add_noise_td_units.py::test_get_npw2 |
| smcpadf | td_subs_from_make_file.for | smsim.tdfilter.smcpadf | test_gm_add_noise_td_units.py::test_smcpadf |
| filter | td_subs_from_make_file.for | smsim.tdfilter.filter | test_gm_add_noise_td_units.py::test_filter_dispatch<br>test_gm_add_noise_td_units.py::test_filter_unknown_type |
| band | td_subs_from_make_file.for | smsim.tdfilter.band | test_gm_add_noise_td_units.py::test_butterworth_and_notch |
| notch | td_subs_from_make_file.for | smsim.tdfilter.notch | test_gm_add_noise_td_units.py::test_butterworth_and_notch |
| locut | td_subs_from_make_file.for | smsim.tdfilter.locut | test_gm_add_noise_td_units.py::test_butterworth_and_notch |
| hicut | td_subs_from_make_file.for | smsim.tdfilter.hicut | test_gm_add_noise_td_units.py::test_butterworth_and_notch |
| icmpmx | icmpmx.for | smsim.oscillator.icmpmx | test_td_misc.py::test_oscillator |
| rdrvaa | rdrvaa.for | smsim.oscillator.rdrvaa | test_td_misc.py::test_oscillator |
| gm_rv | smsim_subs_for_rv_programs.for, rv_subs.for | smsim.rv.gm_rv | test_rv.py::test_gm_rv<br>test_rv_extra.py::test_gm_rv_iaorins3<br>test_rv_extra.py::test_stale_osc_crrctn_no_branch<br>test_rv_extra.py::test_screen_messages_out_of_table |
| get_motion | smsim_subs_for_rv_programs.for, rv_subs.for | smsim.rv.get_motion | test_rv.py::test_motion_from_moments<br>test_rv.py::test_setup_values<br>test_rv_extra.py::test_dur4n_block<br>test_rv_extra.py::test_dur4n_off_by_default_is_ynull<br>test_rv_extra.py::test_osc_crrctn_6_as_first_call_is_zero_duration |
| amom_rv | smsim_subs_for_rv_programs.for, rv_subs.for | smsim.rv.amom_rv | test_rv_extra.py::test_amom_rv_and_derivs_direct<br>test_rv_trace.py::test_moments_equal |
| derivs | smsim_subs_for_rv_programs.for, rv_subs.for | smsim.rv.derivs | test_rv_extra.py::test_amom_rv_and_derivs_direct<br>test_rv_trace.py::test_derivs_calls_and_sums_equal |
| get_fup | smsim_subs_for_rv_programs.for, rv_subs.for | smsim.rv.get_fup | test_rv_units.py::test_get_fup |
| cl68_numrcl_int | smsim_subs_for_rv_programs.for, cl68_numrcl_int.for | smsim.peakfactor.cl68_numrcl_int | test_rv_units.py::test_cl68_numrcl_int<br>test_rv_units.py::test_cl68_zup_input |
| cl68_integrand | smsim_subs_for_rv_programs.for, cl68_integrand.for | smsim.peakfactor.cl68_integrand | test_rv_units.py::test_cl68_integrand |
| pf_dk80eq2pdf | smsim_subs_for_rv_programs.for, PF_DK80eq2PDF.for | smsim.peakfactor.pf_dk80eq2pdf | test_rv_units.py::test_pf_dk80eq2pdf |
| dk80eq2pdf | smsim_subs_for_rv_programs.for, DK80eq2PDF.for | smsim.peakfactor.dk80eq2pdf | test_rv_units.py::test_dk80eq2pdf |
| bt12osc_eval_eq | smsim_subs_for_rv_programs.for, bt12osc_eval_eq.for | smsim.duration.bt12osc_eval_eq | test_rv_units.py::test_bt12osc_eval_eq |
| drms_dex_f | smsim_subs_for_rv_programs.for, drms_dex_f.for | smsim.duration.drms_dex_f | test_rv_units.py::test_drms_dex_f<br>test_rv_extra.py::test_screen_messages_out_of_table |
| bt12_td_rv_for_pga_or_pgv_f | smsim_subs_for_rv_programs.for, bt12_td_rv_for_pga_or_pgv_f.for | smsim.duration.bt12_td_rv_for_pga_or_pgv_f | test_rv_units.py::test_bt12_td_rv |
| rcc | smsim_util_subs.for | smsim.util.rcc | test_standalone_util.py::test_rcc_rcf_rci_all_cases<br>test_standalone_util.py::test_rc_long_strings_are_read |
| rcf | smsim_util_subs.for | smsim.util.rcf | test_standalone_util.py::test_rcc_rcf_rci_all_cases |
| rci | smsim_util_subs.for | smsim.util.rci | test_standalone_util.py::test_rcc_rcf_rci_all_cases |
| tabs_rmv | smsim_util_subs.for | smsim.util.tabs_rmv | test_standalone_util.py::test_trim_upstr_tabs_rmv |
| sort2 | smsim_util_subs.for | smsim.util.sort2 | test_closeout.py::test_sort_and_sort2_with_equal_keys<br>test_td_misc.py::test_avg_std_and_sort2<br>test_standalone_util.py::test_sort2_matches_fortran_quicksort_including_ties |
| skip | smsim_util_subs.for, reff_included_subprograms.for | smsim.util.skip | test_standalone_util.py::test_skip |
| upstr | smsim_util_subs.for, reff_included_subprograms.for | smsim.util.upstr | test_standalone_util.py::test_trim_upstr_tabs_rmv |
| trim_c | smsim_util_subs.for, reff_included_subprograms.for | smsim.util.trim_c | test_standalone_util.py::test_trim_upstr_tabs_rmv<br>test_standalone_util.py::test_trim_c_tab_only_string_is_undefined |
| get_lun | smsim_util_subs.for | smsim.util.get_lun | test_standalone_util.py::test_get_lun |
| skipcmnt | smsim_util_subs.for, reff_included_subprograms.for | smsim.util.skipcmnt | test_standalone_util.py::test_skipcmnt_and_records |
| harmoscf | smsim_util_subs.for | smsim.response.harmoscf | test_path_misc.py::test_harmoscf<br>test_f32_exact.py::test_spect32_instrument_options_exact |
| mnmax | smsim_util_subs.for | smsim.util.mnmax | test_td_misc.py::test_mnmax_and_trend_removal |
| mnmaxidx | smsim_util_subs.for | smsim.util.mnmaxidx | test_td_misc.py::test_mnmax_and_trend_removal |
| avg_std | smsim_util_subs.for | smsim.util.avg_std | test_td_misc.py::test_avg_std_and_sort2 |
| distaz | smsim_util_subs.for | smsim.util.distaz | test_standalone_util.py::test_distaz_grid<br>test_smc_rng_extra.py::test_smc_write_with_coordinates_identical_to_fortran |
| time_diff | smsim_util_subs.for | smsim.util.time_diff | test_standalone_util.py::test_time_diff |
| poles_zeros_response | smsim_util_subs.for | smsim.response.poles_zeros_response | test_path_misc.py::test_poles_zeros_response<br>test_f32_exact.py::test_spect32_instrument_options_exact |
| poles_zeros_values | smsim_util_subs.for | smsim.response.poles_zeros_values | test_standalone_util.py::test_poles_zeros_values |
| get_avg | smsim_util_subs.for | smsim.util.get_avg | test_standalone_util.py::test_get_avg |
| gm_td_drvr | gm_td_drvr.for | examples/gm_td_drvr.py: run_driver | test_gm_td_drvr.py::test_gm_td_drvr<br>test_gm_td_drvr.py::test_gm_td_keeps_psv_of_every_simulation |
| fas_drvr | FAS_DRVR.FOR | examples/fas_drvr.py: run_driver | test_fas_drvr.py::test_fas_drvr |
| fas_td_drvr | fas_td_drvr.for | examples/fas_td_drvr.py: run_driver | test_fas_td_drvr.py::test_fas_td_drvr |
| tbl_rv_drvr | tbl_rv_drvr.for | examples/tbl_rv_drvr.py: run_driver | test_tbl_rv_drvr.py::test_tbl_rv_drvr |
| construct_fname | tbl_rv_drvr.for | examples/tbl_rv_drvr.py: construct_fname | test_tbl_rv_drvr.py::test_tbl_rv_drvr |
| fs_td | fs_td.for | smsim.fs_td.fs_td | test_fas_td_fs_td.py::test_fs_td<br>test_fas_td_drvr.py::test_fas_td_drvr |
| gm_add_noise_td | gm_add_noise_td.for | smsim.addnoise.gm_add_noise_td | test_gm_add_noise_td.py::test_scalars<br>test_gm_add_noise_td.py::test_response_spectra<br>test_gm_add_noise_td.py::test_saved_series<br>test_gm_add_noise_td.py::test_fourier_spectrum<br>test_gm_add_noise_td.py::test_invalid_itype_mean_raises<br>test_gm_add_noise_td.py::test_example_script |
| ratios_of_loop_program_output | ratios_of_loop_program_output.for | smsim.ratios.run | test_ratios.py::test_case<br>test_ratios.py::test_cases_cover_every_branch<br>test_ratios.py::test_listread_matches_fortran<br>test_ratios.py::test_skip_past_end_raises<br>test_ratios.py::test_ratio_row |
| fmrsk_loop_fas_drvr | fmrsk_loop_fas_drvr.for | examples/fmrsk_loop_fas_drvr.py: run | test_fmrsk_fas.py::test_case<br>test_fmrsk_fas.py::test_stop |
| compute_write_fas | fmrsk_loop_fas_drvr.for | examples/fmrsk_loop_fas_drvr.py: compute_write_fas | test_fmrsk_fas.py::test_case |
| tmrsk_loop_rv_drvr | tmrsk_loop_rv_drvr.for | examples/tmrsk_loop_rv_drvr.py: run | test_tmrsk_rv.py::test_case<br>test_tmrsk_rv.py::test_stop |
| tskfromloopmrfromfilerv_drvr | TSKfromLoop.MRfromFile.rv_drvr.for | examples/TSKfromLoop_MRfromFile_rv_drvr.py: run | test_tsk_rv.py::test_case<br>test_tsk_rv.py::test_stop<br>test_tsk_rv.py::test_missing_mr_file |
| tmrsk_loop_rv_drvr_for_cy14_gamma_adjustment | tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params.for | examples/tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params.py: run | test_sea22_rv.py::test_case<br>test_sea22_rv.py::test_stop |
| tmrs_loop_rv_drvr_core | tmrsk_loop_rv_drvr.for, TSKfromLoop.MRfromFile.rv_drvr.for, tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params.for | smsim.looprv.RvLoop.point | test_tmrsk_rv.py::test_case<br>test_tsk_rv.py::test_case<br>test_sea22_rv.py::test_case |
| tmrsk_loop_td_drvr | tmrsk_loop_td_drvr.for | examples/tmrsk_loop_td_drvr.py: run | test_tmrsk_td.py::test_case<br>test_tmrsk_td.py::test_stop |
| crustal_amps_interpolate | crustal_amps_interpolate.for | smsim.crustal_amps.run_crustal_amps_interpolate | test_crustal_amps.py::test_program_output_matches_fortran<br>test_crustal_amps.py::test_program_requires_valid_frequency_line<br>test_crustal_amps.py::test_example_script_writes_the_same_file<br>test_crustal_amps.py::test_tables_larger_than_the_fortran_arrays_are_read_and_used |
| crustal_amps_interpolate_function | crustal_amps_interpolate_function.for | smsim.crustal_amps.crustal_amps_interpolate_function | test_crustal_amps.py::test_function_all_types_and_tables<br>test_crustal_amps.py::test_function_ends_and_bad_type |
| get_date | DATETIME.FOR | smsim.util.get_date | test_standalone_util.py::test_microsoft_date_and_time_layout<br>test_datetime_lahey.py::test_get_date_and_get_time_lahey_style |
| get_time | DATETIME.FOR | smsim.util.get_time | test_standalone_util.py::test_microsoft_date_and_time_layout<br>test_datetime_lahey.py::test_get_date_and_get_time_lahey_style |
| compute_reff | reff.for | smsim.reff.run_reff | test_reff_program.py::test_reff_outputs_match_fortran<br>test_reff_program.py::test_all_options_are_covered_by_the_cases<br>test_reff_program.py::test_example_script_writes_the_same_files<br>test_reff_program.py::test_inputs_larger_than_the_fortran_arrays_are_accepted |
| finddistanceandazimuth | reff.for | smsim.reff.find_distance_and_azimuth | test_reff_subs.py::test_find_distance_and_azimuth |
| findsubfaultdistance | reff.for | smsim.reff.find_subfault_distance | test_reff_subs.py::test_find_subfault_distance |
| getinputparameters | reff.for | smsim.reff.get_input_parameters | test_reff_subs.py::test_get_input_parameters_all_cases<br>test_reff_subs.py::test_get_input_parameters_stops |
| site_coords_in_degrees | reff.for | smsim.reff.site_coords_in_degrees | test_reff_subs.py::test_site_coords_in_degrees |
| writepar | reff.for | smsim.reff.write_par | test_reff_program.py::test_reff_outputs_match_fortran |
| compute_distances | reff.for | smsim.reff.compute_distances | test_reff_program.py::test_reff_outputs_match_fortran |
| zbrent | reff_included_subprograms.for | smsim.reff.zbrent | test_reff_subs.py::test_zbrent_on_polynomials_and_rational_functions<br>test_reff_subs.py::test_zbrent_on_gsprd_q_avg_f<br>test_reff_subs.py::test_zbrent_unbracketed_root_raises<br>test_reff_subs.py::test_zbrent_iteration_limit_raises |
| zbrent | ff_subprograms.for | smsim.ff_subs.zbrent | test_ff_subs.py::test_zbrent_converges_like_the_ff_version<br>test_ff_subs.py::test_zbrent_unbracketed_root_prints_and_stops<br>test_ff_subs.py::test_zbrent_iteration_limit_prints_and_returns_b<br>test_ff_subs.py::test_gsprd_functions_and_zbrent_on_gsprd_q_avg_f_match_ff_build |
| dist_3df | reff_included_subprograms.for | smsim.reff.dist_3df | test_reff_subs.py::test_dist_3df_grid<br>test_reff_subs.py::test_dist_3df_stops_when_no_region_matches |
| dist_3df | ff_subprograms.for | smsim.ff_subs.dist_3df | test_ff_subs.py::test_dist_3df_geographic_and_cartesian_grids_and_debug_lines |
| find_h | reff_included_subprograms.for, ff_subprograms.for | smsim.reff.find_h | test_reff_subs.py::test_find_h_all_cases_and_nan<br>test_ff_subs.py::test_find_h_all_cases_and_nan |
| km2deg_f | reff_included_subprograms.for, ff_subprograms.for | smsim.reff.km2deg_f | test_reff_subs.py::test_km2deg_f_grid<br>test_reff_subs.py::test_km2deg_f_outside_table_raises<br>test_ff_subs.py::test_km2deg_f_matches_ff_build |
| deg2km_f | reff_included_subprograms.for, ff_subprograms.for | smsim.reff.deg2km_f | test_reff_subs.py::test_deg2km_f_grid<br>test_reff_subs.py::test_deg2km_f_beyond_70_raises<br>test_ff_subs.py::test_deg2km_f_matches_ff_build |
| yintrf | reff_included_subprograms.for, ff_subprograms.for | smsim.reff.yintrf | test_reff_subs.py::test_yintrf<br>test_ff_subs.py::test_yintrf_matches_ff_build |
| locate_d | reff_included_subprograms.for, ff_subprograms.for | smsim.reff.locate_d | test_reff_subs.py::test_locate_nr_and_locate_d<br>test_ff_subs.py::test_locate_d_matches_ff_build |
| gsprd_f | reff_included_subprograms.for, ff_subprograms.for | smsim.reff.gsprd_f_setup | test_reff_subs.py::test_gsprd_f_gsprd_q_f_gsprd_q_avg_f<br>test_reff_subs.py::test_gsprd_f_reference_distance_not_one<br>test_reff_subs.py::test_gsprd_setup_accepts_more_than_ten_segments<br>test_ff_subs.py::test_gsprd_functions_and_zbrent_on_gsprd_q_avg_f_match_ff_build |
| gsprd_q_f | reff_included_subprograms.for, ff_subprograms.for | smsim.reff.gsprd_q_f_setup | test_reff_subs.py::test_gsprd_f_gsprd_q_f_gsprd_q_avg_f<br>test_ff_subs.py::test_gsprd_functions_and_zbrent_on_gsprd_q_avg_f_match_ff_build |
| gsprd_q_avg_f | reff_included_subprograms.for, ff_subprograms.for | smsim.reff.gsprd_q_avg_f_setup | test_reff_subs.py::test_gsprd_f_gsprd_q_f_gsprd_q_avg_f<br>test_reff_subs.py::test_zbrent_on_gsprd_q_avg_f<br>test_ff_subs.py::test_gsprd_functions_and_zbrent_on_gsprd_q_avg_f_match_ff_build |
| q_f | reff_included_subprograms.for, ff_subprograms.for | smsim.reff.q_f_setup | test_reff_subs.py::test_q_f<br>test_ff_subs.py::test_q_f_matches_ff_build<br>test_ff_rv_identity.py::test_q_f_differs_only_in_the_end_of_file_character |

## Option branches of get_params

| branch | test(s) |
|---|---|
| outdated params file date (message, stop) | test_params_msgs.py::test_stops_with_message |
| title, rho, beta, prtitn, rtp, fs | test_params.py::test_read_params_matches_fortran |
| numsource 1 to 13; pf_a, pd_a, pf_b, pd_b | test_params.py::test_read_params_variants_match_fortran |
| istress_model 1 (stressc, dlsdm, amagc, fbdfa), 2, 3, 4 and 5 (no model) | test_params.py::test_read_params_variants_match_fortran |
| numsource 12: mag4eps1 = -c1_eps/c2_eps, or -9.9 for c2_eps = 0 | test_params.py::test_read_params_variants_match_fortran |
| numsource 3 to 10: stressc = dlsdm = 0 | test_params.py::test_read_params_variants_match_fortran |
| nlines_f_ff 0, 1, 2, 3 (transition coefficients in float32), 999, 1000 | test_params.py::test_variants_cover_every_get_params_branch<br>test_params.py::test_c3t_matches_float32_value |
| nlines_f_ff invalid (message, stop) | test_params_msgs.py::test_stops_with_message |
| i_gsprd_option 0 to 5 (segment table), 6 (xi_gsprd), 7 | test_params.py::test_read_params_variants_match_fortran |
| fr1 < 0 and fr1 >= 0 (Q parameters) | test_params.py::test_read_params_variants_match_fortran |
| path duration, site amplification and diminution tables | test_params.py::test_read_params_matches_fortran |
| nslope < 4, not a multiple of 4, multiple of 4 | test_params_msgs.py::test_nslope_reset |
| itype_hcfilt 0, 1, 2; invalid (message, stop) | test_params.py::test_read_params_variants_match_fortran<br>test_params_msgs.py::test_stops_with_message |
| osc_crrctn 0 to 5 and the Trms4osc pars file names | test_params.py::test_read_params_variants_match_fortran |
| tdflag false with osc_crrctn 3 to 5: pars files read (WNA, ENA) | test_params.py::test_ena_bt12_tables_match_fortran |
| tdflag false with osc_crrctn 3 to 5: pars file missing (message, stop) | test_params_msgs.py::test_missing_pars_file |
| tdflag true: window (indxwind 0, 1) and timing lines (iran_type 0, 1) | test_params.py::test_read_params_variants_match_fortran |

## Reproduced Fortran behaviour

- `gsprd_freq` overwrites its arguments `r_ref` (option 2) and `r1_dmb_gsprd` (option 1), which are COMMON
  variables in `spect_amp`: `spectrum.gsprd_freq_side_effects`, called by `gm_rv` and `acc_ts`.
  `acc_ts` calls `const_am0_gsprd` for every series, so a params file with option 2 and `r_ref /= 1` gives
  different constants for the first and later series, as in Fortran. Test: `test_closeout.py::test_gsprd_freq_overwrites_common`.
- `q` keeps `qt1`, `qt2`, `st` from its first call (SAVE): `path.QCache`. The two drivers read one params file per
  process, so the cache does not change their output. Test: `test_closeout.py::test_q_save_cache_across_params_files`.
- `istress_model` with no branch leaves `stress` as it was: `spect_scale(..., prev_stress)`.
  Test: `test_closeout.py::test_stress_without_branch_keeps_previous_value`.
- `osc_crrctn` outside 0 to 5 leaves `trms` and `avib` as the previous call left them, 0 before any call: `rv.RvCommon`.
  Fields that an early ynull return leaves unset keep the previous values as well. Test: `test_rv_extra.py`.
- `get_motion` dur4n block (`iflag = 0` switches it off): `motion_from_moments(..., dur4n_block=True)`, tested against a copy of
  the Fortran source with `iflag = 1` (`reference/harness/build_rv_extra.sh`).
- `spect_amp` branch `iaorins = 5` (WWSSN-SP with `spinsf`) is commented out in the Fortran: as shipped `h = 1`;
  `spinsf_branch=True` runs the commented code, tested against a copy of the source with the lines uncommented.
- `get_fup` override prompt is commented out in the Fortran: `get_fup(..., ask=callable)` ports it; test
  `test_rv_extra.py::test_get_fup_override_prompt` compares with a copy of the source with the lines uncommented.
- `sort` and `sort2` repeat the Numerical Recipes quicksort, so equal keys come out in the Fortran order.
- `SMCWrite` prints the file name line to the screen and sets `real_head(17)` with `distaz` when both coordinate pairs are set.
- `gm_td` writes `SD_sims.out` (`sd_sims=` argument; every row is divided by the omega of the last period, as in Fortran).
- `get_params` computes the finite-fault transition coefficients (`c0t` to `c3t`) in float32 in the Fortran order,
  because `c3t_f_ff` is a difference of nearly equal terms (5.59e-9) that `write_params` prints.
- Fortran `stop` after a message raises `FortranStop` (a `ValueError` or `RuntimeError`). Fortran `pause` prints
  `PAUSE <message>` to stderr and raises `FortranRuntimeError`: the pause of `sort2` and of `zbrent` in reff ends the
  Fortran program at the end of standard input, after the parameters file and the header of the distances file are
  written, and Python writes the same two files before raising. `sort` in the RV and TD copies stops with
  ` NSTACK too small in sort; QUIT!!!` instead of pausing, and so does the port.
- Undefined Fortran behaviour raises ValueError: an all-blank string given to RCC, RCF or RCI (CSTR(0:0) is read),
  a string of only tabs given to trim_c (nchar1 and nchar2 unset), a latitude outside 0 to 70 degrees in km2deg_f, an
  absolute latitude above 70 in deg2km_f, `get_avg` with n_start = 0.
- Fixed array dimensions of Fortran are not copied: the Python arrays follow the input (BT12 tables larger than 13 by 15,
  crustal amplification tables above 2000 points, more than 10000 output frequencies, more than 10 spreading segments,
  300 sites or 200 subfaults in reff, RCC/RCF/RCI strings above 1000 and 500 characters, more than 60 columns in the
  ratios program, `pf_dk80eq2pdf` beyond 10000 grid points). The stack of the quicksort (NSTACK = 50, about 3e8 keys) is kept
  because the pause branch is tested with a smaller NSTACK (`test_sort2_nstack.py`).
- `DATETIME.FOR` calls the Lahey routines DATE and TIME, which gfortran does not have. `get_date` and `get_time` reproduce the
  Microsoft layout from the commented-out code in the same file (mm/dd/yyyy and hh:mm:ss.cc), which the driver
  `test_standalone_util.for` runs with the same statements. The style `lahey` (mm/dd/yy and hh:mm:ss) is an assumption, tested
  against the file's own code with stand-in DATE and TIME routines (`test_datetime_lahey.py`), not against the real Lahey routines.
- `reff.for` does not compile with gfortran because the prompt uses the Microsoft edit descriptor `(a\)`. `build_standalone.sh`
  compiles a copy in which only that format is `(a)`. The original `crustal_amps_interpolate.for` needs a `locate` that none of the
  files it includes provide, so the build links the one of `reff_included_subprograms.for`.
- `x**2.` and `x**slope` with a real exponent are powf calls of the C runtime (an integer exponent is a product). `smsim.reff` and `smsim.ff_subs` call the same powf, sinf, cosf, acosf and atan2f through `smsim.f32math`, so `find_subfault_distance`, `find_distance_and_azimuth` and the `dist_3df` azimuth are tested for exact equality. `exsim.geometry` imports these functions from `smsim.reff`.
- `gm_add_noise_td.for` is not linked by any program and is out of date with the other source files (nine-argument `filter`, undefined
  `rscalc_interp_acc`). It is tested against a patched copy (`build_gm_add_noise_td.sh`); `examples/gm_add_noise_td.py` is a driver of our own design.
- Not reproduced (undefined behaviour or a gfortran artefact): equal names for the summary and output file of the ratios program
  (gfortran writes both units into one file at overlapping positions); screen messages written during the loops of the loop programs
  (elapsed times are Python clock values and are skipped in the comparison).
