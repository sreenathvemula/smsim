# Coverage of EXSIM_DMB in MATLAB

Every program and subprogram of `05_boore_software/exsim_dmb/exsim_dmb.for` and `exsim_dmb_included_subprograms.for` has one row in
the first table below. The two files `icmpmx.for` and `rdrvaa.for`, which the second one includes from the SMSIM source folder, have rows
that point to the SMSIM MATLAB core. MATLAB code is in `matlab/+exsim/` (EXSIM routines), `matlab/+smsim/` (the SMSIM core that EXSIM
shares) and `matlab/examples/exsim_dmb.m` (the program). Tests are in `matlab/tests/`, written `Class::method`.
`TestExsimCoverage::list_is_complete_and_current` checks this file against the Fortran sources: every routine has a row, every row
names a routine of its file, a MATLAB function that exists and tests that exist.

The command for EXSIM is, from `06_smsim_port`:

```
matlab -batch "addpath('matlab'); results = runtests('matlab/tests','Name','TestExsim*'); disp(table(results)); assert(all([results.Passed]))"
```

Reference data are those of `reference/data/exsim/` (written by the gfortran builds of `reference/harness/exsim/`, the same data as the
Python tests). A routine whose code is the same in the EXSIM file and in an SMSIM source file (`python/COVERAGE_exsim.md`, comparison
table) is not ported again. Its SMSIM MATLAB function is used, and `TestExsimSame` runs it against a Fortran driver that includes the
EXSIM file.

## Routines

| Fortran routine | Fortran file | MATLAB function | tests |
|---|---|---|---|
| EXSIM_DMB | exsim_dmb.for | exsim.run_exsim, examples/exsim_dmb.m | TestExsimRuns::variants_match_fortran<br>TestExsimRuns::stages_match_fortran_bit_for_bit<br>TestExsimRuns::run_check_matches_gfortran_build<br>TestExsimRuns::run_check_agrees_with_boore_numerically<br>TestExsimRuns::extreme_cases_match_fortran<br>TestExsimLimits::more_than_3000_sites<br>TestExsimLimits::more_than_500_response_frequencies<br>TestExsimLimits::more_than_ten_output_frequencies<br>TestExsimLimits::more_than_999_sites_get_their_own_files<br>TestExsimLimits::site_field_width<br>TestExsimRuns::program_prompts_for_the_params_file |
| avg | exsim_dmb.for | exsim.avg | TestExsimTsUnits::makeitcomplex_avg_peak |
| sum4AverageFA | exsim_dmb.for | exsim.sum4averagefa | TestExsimTsUnits::sum4averagefa_cases<br>TestExsimTsUnits::average_bad_flags |
| sum4AverageY | exsim_dmb.for | exsim.sum4averagey | TestExsimTsUnits::average_y_cases<br>TestExsimTsUnits::average_bad_flags |
| computeAverageY | exsim_dmb.for | exsim.computeaveragey | TestExsimTsUnits::average_y_cases<br>TestExsimTsUnits::average_bad_flags |
| computeFACCN | exsim_dmb.for | exsim.computefaccn | TestExsimTsUnits::computefaccn_cases |
| computeResponse | exsim_dmb.for | exsim.computeresponse, exsim.rdrvaa_peak | TestExsimTsUnits::computeresponse_cases<br>TestExsimSame::computeresponse_peak_displacement_for_degenerate_input<br>TestExsimSame::computeresponse_damping_above_100_percent_gives_zero<br>TestExsimRuns::extreme_cases_match_fortran |
| computeStochasticWave | exsim_dmb.for | exsim.computestochasticwave, exsim.source_const, exsim.high_cut | TestExsimTsUnits::computestochasticwave_cases<br>TestExsimRuns::stages_match_fortran_bit_for_bit<br>TestExsimSource::const_and_gsprd |
| createRandomWeight | exsim_dmb.for | exsim.create_random_weight | TestExsimGeometry::create_random_weight_values_and_state<br>TestExsimGeometry::create_random_weight_zero_draw_becomes_0_001<br>TestExsimParams::rng_state_follows_the_random_weights |
| dur_path_cmp | exsim_dmb.for | exsim.dur_path_cmp | TestExsimGeometry::dur_path_cmp<br>TestExsimLimits::more_than_six_path_duration_hinges |
| findDistanceAndAzimuth | exsim_dmb.for | exsim.find_distance_and_azimuth | TestExsimGeometry::site_coords_and_distance_azimuth |
| findSubFaultMoment | exsim_dmb.for | exsim.find_subfault_moment | TestExsimGeometry::find_subfault_moment |
| getAmps | exsim_dmb.for | exsim.get_amps | TestExsimParams::read_amps_false_and_get_amps<br>TestExsimParams::read_params_matches_fortran<br>TestExsimLimits::more_than_500_amplification_points |
| getInputParameters | exsim_dmb.for | exsim.read_params | TestExsimParams::read_params_matches_fortran<br>TestExsimParams::every_branch_has_a_variant<br>TestExsimParams::working_folder_is_the_default<br>TestExsimParams::title_is_kept_at_full_length<br>TestExsimParams::rng_state_follows_the_random_weights<br>TestExsimLimits::more_than_ten_spreading_segments<br>TestExsimLimits::more_than_six_path_duration_hinges<br>TestExsimLimits::more_than_3000_sites<br>TestExsimRuns::extreme_cases_match_fortran |
| LocateHypocentreRandomly | exsim_dmb.for | exsim.locate_hypocentre_randomly | TestExsimGeometry::locate_hypocentre_randomly_values_and_state |
| makeItComplex | exsim_dmb.for | exsim.makeitcomplex | TestExsimGeometry::padding_and_make_it_complex<br>TestExsimTsUnits::makeitcomplex_avg_peak |
| MavroPapa | exsim_dmb.for | exsim.mavropapa, exsim.pulse_series | TestExsimGeometry::mavropapa<br>TestExsimGeometry::mavropapa_beyond_the_fortran_array_size<br>TestExsimTsUnits::mavropapa_cases |
| padding | exsim_dmb.for | exsim.padding | TestExsimGeometry::padding_and_make_it_complex<br>TestExsimTsUnits::padding_cases<br>TestExsimLimits::padding_above_fortran_limit |
| sample | exsim_dmb.for | exsim.sample | TestExsimGeometry::sample<br>TestExsimGeometry::sample_exact_on_given_spectrum<br>TestExsimTsUnits::computefaccn_cases |
| site_coords_in_degrees | exsim_dmb.for | exsim.site_coords_in_degrees | TestExsimGeometry::site_coords_and_distance_azimuth |
| window | exsim_dmb.for | exsim.window | TestExsimTsUnits::window_cases<br>TestExsimTsUnits::wind2_scalar |
| wind2 | exsim_dmb.for | exsim.wind2 | TestExsimTsUnits::wind2_cases<br>TestExsimTsUnits::wind2_scalar |
| writeAcc | exsim_dmb.for | exsim.writeacc, exsim.site_w | TestExsimRuns::variants_match_fortran |
| writeHUS | exsim_dmb.for | exsim.writehus | TestExsimRuns::variants_match_fortran |
| writePar | exsim_dmb.for | exsim.write_params | TestExsimParams::write_params_matches_fortran<br>TestExsimParams::write_params_iseed_argument<br>TestExsimParams::sample_run_check_files_agree_up_to_list_directed_spacing<br>TestExsimLimits::more_than_999_sites_get_their_own_files |
| writePSA_FA | exsim_dmb.for | exsim.writepsa_fa | TestExsimRuns::variants_match_fortran |
| q_func | exsim_dmb.for | exsim.q_func, exsim.q_func_params | TestExsimGeometry::q_func<br>TestExsimSource::amplification_q_and_filter_pieces |
| findSubfaultDistance | exsim_dmb.for | exsim.find_subfault_distance, exsim.subfault_distances | TestExsimGeometry::subfault_distance_scalar_and_grid |
| findSubFaultDepth | exsim_dmb.for | exsim.find_subfault_depth | TestExsimGeometry::find_subfault_depth |
| amplf | exsim_dmb.for | exsim.amplf | TestExsimGeometry::amplf<br>TestExsimGeometry::amplf_table_not_ascending<br>TestExsimSource::amplification_q_and_filter_pieces<br>TestExsimLimits::more_than_500_amplification_points |
| findPeakValue | exsim_dmb.for | exsim.findpeakvalue | TestExsimTsUnits::makeitcomplex_avg_peak<br>TestExsimSame::findpeakvalue_ignores_nan_and_keeps_infinity<br>TestExsimRuns::extreme_cases_match_fortran |
| ggnqf | exsim_dmb.for | exsim.ggnqf | TestExsimGeometry::ggnqf_values_and_state |
| NumberOfPulsingSubs | exsim_dmb.for | exsim.number_of_pulsing_subs, exsim.no_of_effective_subfaults | TestExsimGeometry::number_of_pulsing_subs_and_effective_count |
| sourceSpectra | exsim_dmb.for | exsim.source_spectra | TestExsimSource::source_spectra<br>TestExsimSource::defaults_come_from_params |
| trim_c | exsim_dmb_included_subprograms.for | smsim.trim_c | TestExsimSame::trim_c_and_upstr |
| UPSTR | exsim_dmb_included_subprograms.for | smsim.upstr | TestExsimSame::trim_c_and_upstr |
| SKIP | exsim_dmb_included_subprograms.for | smsim.skip | TestExsimSame::skip_and_skipcmnt |
| skipcmnt | exsim_dmb_included_subprograms.for | smsim.skipcmnt, smsim.Records | TestExsimSame::skip_and_skipcmnt<br>TestExsimParams::read_params_matches_fortran |
| get_lun | exsim_dmb_included_subprograms.for | smsim.get_lun | TestExsimSame::get_lun_matches_fortran |
| accsqint | exsim_dmb_included_subprograms.for | smsim.accsqint | TestExsimTsUnits::acc2v_and_accsqint |
| dcdt | exsim_dmb_included_subprograms.for | smsim.dcdt | TestExsimTsUnits::rmvtrend_dcdt_avgstd<br>TestExsimTsUnits::dcdt_prints_two_debug_lines |
| locate | exsim_dmb_included_subprograms.for | smsim.locate | TestExsimSame::locate_and_locate_d<br>TestExsimGeometry::dur_path_cmp<br>TestExsimRuns::stages_match_fortran_bit_for_bit<br>TestExsimSame::locate_follows_the_fortran_bisection_for_nan_unsorted_and_equal_tables<br>TestExsimRuns::extreme_cases_match_fortran |
| locate_d | exsim_dmb_included_subprograms.for | smsim.locate_d | TestExsimSame::locate_and_locate_d |
| avg_std | exsim_dmb_included_subprograms.for | smsim.avg_std | TestExsimSame::avg_std_matches_fortran<br>TestExsimTsUnits::rmvtrend_dcdt_avgstd |
| zbrent | exsim_dmb_included_subprograms.for | smsim.ff_zbrent | TestExsimSame::zbrent_converges_like_the_exsim_version<br>TestExsimSame::zbrent_unbracketed_root_prints_and_stops<br>TestExsimSame::zbrent_iteration_limit_prints_and_returns_b |
| dist_3df | exsim_dmb_included_subprograms.for | smsim.ff_dist_3df | TestExsimSame::dist_3df_geographic_and_cartesian_grids_and_debug_lines |
| find_h | exsim_dmb_included_subprograms.for | smsim.ff_find_h | TestExsimSame::find_h_all_cases_and_nan |
| km2deg_f | exsim_dmb_included_subprograms.for | smsim.km2deg_f | TestExsimSame::km2deg_f_matches_fortran |
| deg2km_f | exsim_dmb_included_subprograms.for | smsim.deg2km_f | TestExsimSame::deg2km_f_matches_fortran |
| yintrf | exsim_dmb_included_subprograms.for | smsim.yintrf, exsim.yintrf | TestExsimSame::yintrf_matches_fortran<br>TestExsimSame::yintrf_pads_with_zeros_where_smsim_cannot<br>TestExsimRuns::extreme_cases_match_fortran |
| FORK | exsim_dmb_included_subprograms.for | smsim.fork | TestExsimTsUnits::fork_cases |
| get_npw2 | exsim_dmb_included_subprograms.for | exsim.get_npw2 | TestExsimTsUnits::get_npw2_cases<br>TestExsimSame::get_npw2_gives_powers_of_two_and_zero_below_one |
| rs_calc | exsim_dmb_included_subprograms.for | smsim.rs_calc | TestExsimTsUnits::rs_calc_cases |
| time_diff | exsim_dmb_included_subprograms.for | smsim.time_diff | TestExsimSame::time_diff_matches_fortran |
| buttrlcf | exsim_dmb_included_subprograms.for | smsim.buttrlcf, exsim.buttrlcf | TestExsimSame::buttrlcf_float64_and_float32_versions<br>TestExsimSource::amplification_q_and_filter_pieces |
| acc2v | exsim_dmb_included_subprograms.for | exsim.acc2v | TestExsimTsUnits::acc2v_and_accsqint |
| rmvtrend | exsim_dmb_included_subprograms.for | smsim.rmvtrend | TestExsimTsUnits::rmvtrend_dcdt_avgstd |
| ran1 | exsim_dmb_included_subprograms.for | smsim.Rng | TestExsimSame::ran1_exact_and_state<br>TestExsimTsUnits::ran1_gasdev_sequences |
| gasdev | exsim_dmb_included_subprograms.for | smsim.Rng | TestExsimSame::gasdev_exact_and_state<br>TestExsimTsUnits::ran1_gasdev_sequences |
| gsprd_f | exsim_dmb_included_subprograms.for | smsim.gsprd_f_setup, smsim.gsprd_f, exsim.gsprd_f_params, exsim.gsprd | TestExsimSame::gsprd_f_with_entry_setup<br>TestExsimSource::const_and_gsprd<br>TestExsimLimits::more_than_ten_spreading_segments |
| icmpmx | icmpmx.for | smsim.icmpmx | TestExsimTsUnits::rs_calc_cases |
| rdrvaa | rdrvaa.for | smsim.rdrvaa | TestExsimTsUnits::rs_calc_cases |

## Notes on the rows

- The entries `gsprd_f_setup` and `gsprd_f_deallocate` of `gsprd_f` are not separate routines. `smsim.gsprd_f_setup` returns the setup
  struct that replaces the SAVE variables, `smsim.gsprd_f(s, r)` evaluates it, and `exsim.gsprd_f_params(p)` and `exsim.gsprd(g, r)` are
  the same with the values of the parameter struct and a single result.
- `icmpmx` and `rdrvaa` are included at the end of `rs_calc` in `exsim_dmb_included_subprograms.for`. Their source is in the SMSIM source
  folder and their port is the SMSIM core (`smsim.icmpmx`, `smsim.rdrvaa`, `smsim.rs_calc`). `computeResponse` does not call
  `smsim.rdrvaa`: it calls `exsim.rdrvaa_peak`, which is the `rd` of `rdrvaa` with the square root of a negative number as NaN
  (MATLAB's `sqrt` gives a complex number, so `smsim.rdrvaa` returns a wrong value for a damping above 100 percent, found by
  `TestExsimSame::computeresponse_damping_above_100_percent_gives_zero`).
- Functions that the SMSIM MATLAB core does not have and that were written in `+exsim/`: `exsim.get_npw2` (`get_npw2` of the time-domain
  path is only inside `smsim.get_npts_for_td_calcs`), `exsim.nint` (NINT), `exsim.cabs` (hypotf modulus of a complex number, Infinity
  also when the other part is NaN), `exsim.rdrvaa_peak`, `exsim.fmt_` (a Fortran format with its blanks removed), `exsim.FileList`
  (output files closed at the end of the run), `exsim.Stages` (collector of the stage values) and `exsim.TestExsimZeroDraw` is a
  test stub in `matlab/tests/`.
- The EXSIM `yintrf` is kept in `exsim.yintrf`: it differs from `smsim.yintrf` for a NaN table or point and for a table that is not
  ascending, where the EXSIM main program (tables of 500 values, n used) reads zeros beyond n.
- `buttrlcf` has two ports because the EXSIM copy has no REAL declaration: `exsim.buttrlcf` computes in single precision, `smsim.buttrlcf`
  in double precision (the SMSIM copies).
- `computeStochasticWave` is split in three: `exsim.source_const` is the spectral constant, `exsim.high_cut` the high-frequency factor
  that it shares with `sourceSpectra`, and `exsim.computestochasticwave` the rest. `exsim.pulse_series` is the time-domain part of
  `MavroPapa`. `exsim.number_of_pulsing_subs` and `exsim.no_of_effective_subfaults` together port `NumberOfPulsingSubs` and the three
  statements of the main program that give the INTEGER `NoOfEffectiveSubfaults` (implicit typing: each assignment truncates).
- The main program is `exsim.run_exsim` (the loops, the files and the screen text) and `examples/exsim_dmb.m` (the prompt for the params
  file name). The output writers `exsim.write_h_f0_header`, `write_h_f0_row`, `write_dur_header`, `write_dur_row`,
  `write_times_header`, `write_times_row`, `write_dist_psa_header`, `write_dist_psa_row`, `write_site_elapsed`, `f4head_for`, `anint10`
  and `fpar_` are parts of the main program.

## Precision and tolerances

- Single-precision values (REAL) are `single` in MATLAB and the operations follow the order of the Fortran statements. `smsim.powf`,
  `expf`, `logf`, `log10f`, `sinf`, `cosf`, `atanf` and `sqrtf` return the values of the C runtime that the gfortran executables
  call (`smsim.crt_available`), so the MATLAB program equals the Fortran text.
- Every test of a Fortran value is exact: no tolerance. The only numeric tolerances are those of the Python tests that compare two
  MATLAB computations with each other (the limit tests: relative 1e-4 for the printed rows of a run with more table points than Fortran
  can hold against the equivalent short table, 2e-6 for the function itself) and the float64 `smsim.buttrlcf` (relative 1e-5, as in
  Python). The comparison with Boore's own `run_check` files uses a relative 1.3e-2 and 5e-5 of the series peak, because Boore's
  executable was built by another compiler (`TestExsimRuns::run_check_agrees_with_boore_numerically`).
- The whole-program tests compare every token of every output file with the gfortran file, apart from the lines that start with
  `For site` (elapsed times) in the parameters file.

## Fortran array limits and buffer lengths

No Fortran array limit is kept (3000 sites, 10 spreading segments, 6 path-duration hinges, 10 output frequencies, 500 response
frequencies, 500 amplification-table points, 70000 samples in `padding` and `MavroPapa`, the stop for `nfreq` above 500, character
strings cut to 60, 10, 30, 80, 120 and 200 characters). Strings keep their full length with leading and trailing blanks removed as
`trim_c` does. Each limit has a test in `TestExsimLimits` and `TestExsimParams`. The format widths of the Fortran output are
kept, with one exception that the Python port also has: a site number that does not fit in `i3`, `i2`, `i4`, `i5` or `i3.3` gets as
many digits as it needs (`exsim.site_w`), because Fortran would print `***` and write the files of all sites from 1000 on under one name.

## Fast double-precision versions (`matlab/+exsim/+fast/`)

The exact single-precision functions above are kept as the reference. `exsim.fast.*` are separate, vectorised double-precision versions
of the routines that dominate the run time. They compute the window, source spectrum, spreading and Q factors, the FFTs (MATLAB `fft`
through `exsim.fast.fork_fast`, not FORK), the pulse, the summed series, the husid, the response spectrum and the Fourier amplitudes in
double precision, with no per-element C-runtime call. They keep in single precision, as scalars or subfault-count arrays, only what fixes
an INTEGER: the params reading, the geometry and arrival times, the moments and corner frequencies, `ifix(dur/dt)`, `ifix(freq/df)`.
The random sequence is the exact one (`smsim.Rng`). Tests: `TestExsimFast` (reference: the same gfortran data).

| Routine | Fast function | Test |
|---|---|---|
| EXSIM_DMB | exsim.fast.run_exsim | TestExsimFast::variants_within_tolerance, TestExsimFast::extreme_cases_same_text_and_end_of_run, TestExsimFast::more_than_999_sites_fast |
| computeStochasticWave, window, wind2, buttrlcf, sourceSpectra, q_func, amplf | exsim.fast.computestochasticwave, window, wind2, buttrlcf, source_spectra, source_const, high_cut, q_func, q_func_params, amplf | TestExsimFast::source_spectra_and_pieces_within_tolerance, TestExsimFast::windows_pulse_and_series_within_tolerance, TestExsimFast::stochastic_wave_within_tolerance |
| MavroPapa, computeFACCN, sample, computeResponse, acc2v, accsqint, avg, padding, makeItComplex, findPeakValue | exsim.fast.mavropapa, pulse_series, computefaccn, sample, computeresponse, rdrvaa_peak, acc2v, accsqint, avg, padding, makeitcomplex, findpeakvalue, cabs | TestExsimFast::windows_pulse_and_series_within_tolerance |

Measured maxima against the gfortran data (the tolerances in `TestExsimFast` are set above them):

- 74 variants, every file: integer tokens and all non-numeric tokens identical; `h_f0`, `times` and `parameters` files identical (0);
  acceleration series within 8.2e-5 of the series peak, husid within 1.0e-5 of the peak (these equal the print rounding of `e11.4`);
  `distances_psa` 8.4e-5, `psa_fs` 7.0e-5 and `hypo_info_dur_75_05` 1.94e-4 relative. Screen text identical.
- Functions on the reference grids: source spectrum 6.4e-7 relative, amplf, q_func and buttrlcf 3.5e-7, window and wind2 2.2e-7
  (absolute, values up to 1), MavroPapa 5.2e-6 of the series peak, computeFACCN 3.4e-7 relative, computeResponse 1.4e-7 relative,
  acc2v 5.3e-8 of the peak, computeStochasticWave 3.6e-7 of the series peak.
- 258 extreme cases: same screen text, files written and end of the run in all; same lines and token counts in all files; NaN, Infinity and
  `***` in the same places of `h_f0`, `hypo_info_dur_75_05`, `times` and `parameters` except in three cases (`rho_huge`,
  `partition_huge`, `papa_gama_zero`) where single precision overflows to NaN and double precision gives a finite number.
