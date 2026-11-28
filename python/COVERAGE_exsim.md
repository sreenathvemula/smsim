# Coverage of EXSIM_DMB

Every program and subprogram of `05_boore_software/exsim_dmb/exsim_dmb.for` and `exsim_dmb_included_subprograms.for`
has one row in the first table below. The two files `icmpmx.for` and `rdrvaa.for`, which the second one includes from the
SMSIM source folder, have rows that point to the SMSIM port. Python code is in `python/exsim/` (the package list is in
`exsim/__init__.py`), `python/smsim/` and `python/examples/exsim_dmb.py`. Tests are in `python/tests/exsim/`, written
`file::test`. `test_exsim_coverage.py` checks this file against the Fortran sources: every routine has a row, every row
names a routine of its file, a Python function that exists and tests that exist.

Reference data come from the Fortran drivers in `reference/harness/exsim/`:
`run_exsim_params.sh`, `run_exsim_source.sh`, `run_exsim_same.sh`, `build_exsim.sh` (then `build/test_exsim_geom.exe`),
`build_exsim_ts.sh` (writes `reference/data/exsim/ts_units.txt`) and `build_exsim_dmb.sh`. The last compiles the original
`exsim_dmb.for` and an instrumented copy (`make_exsim_stage_src.py`) with gfortran and runs both on the params files of
`make_exsim_dmb_cases.py` (`reference/data/exsim/run_fortran/<label>/`).

A routine whose code is the same in the EXSIM file and in an SMSIM source file (after comments, blanks and case are
removed, `.eq.` and `==` treated as the same; `diff_exsim.py`, `test_exsim_diff.py`) is not ported again. Its SMSIM port is
used and is tested through a driver that includes the EXSIM file.

## Routines

| Fortran routine | Fortran file | Python function | tests |
|---|---|---|---|
| EXSIM_DMB | exsim_dmb.for | exsim.simulate.run_exsim, examples/exsim_dmb.py::main | test_exsim_dmb_runs.py::test_output_files<br>test_exsim_dmb_runs.py::test_screen_output<br>test_exsim_dmb_runs.py::test_stop_cases<br>test_exsim_dmb_stages.py::test_stages<br>test_exsim_runcheck.py::test_against_gfortran_build<br>test_exsim_runcheck.py::test_against_boore_numerically<br>test_exsim_limits.py::test_more_than_3000_sites<br>test_exsim_limits.py::test_more_than_500_response_frequencies<br>test_exsim_limits.py::test_more_than_ten_output_frequencies<br>test_exsim_extreme.py::test_extreme_case<br>test_exsim_extreme_sites.py::test_more_than_999_sites_get_their_own_files<br>test_exsim_extreme_sites.py::test_site_field_width |
| avg | exsim_dmb.for | exsim.timeseries.avg | test_ts_units.py::test_makeitcomplex_avg_peak |
| sum4AverageFA | exsim_dmb.for | exsim.average.sum4averagefa | test_ts_units.py::test_sum4averagefa<br>test_ts_units.py::test_average_bad_flags |
| sum4AverageY | exsim_dmb.for | exsim.average.sum4averagey | test_ts_units.py::test_average_y<br>test_ts_units.py::test_average_bad_flags |
| computeAverageY | exsim_dmb.for | exsim.average.computeaveragey | test_ts_units.py::test_average_y<br>test_ts_units.py::test_average_bad_flags |
| computeFACCN | exsim_dmb.for | exsim.timeseries.computefaccn | test_ts_units.py::test_computefaccn |
| computeResponse | exsim_dmb.for | exsim.response.computeresponse | test_ts_units.py::test_computeresponse<br>test_exsim_extreme_units.py::test_peak_displacement_equals_rdrvaa_and_the_sample_loop<br>test_exsim_extreme_units.py::test_peak_displacement_gives_the_compiled_fortran_value_for_degenerate_input<br>test_exsim_extreme.py::test_extreme_case |
| computeStochasticWave | exsim_dmb.for | exsim.timeseries.computestochasticwave, exsim.source.source_const, exsim.source.high_cut | test_ts_units.py::test_computestochasticwave<br>test_exsim_dmb_stages.py::test_stages<br>test_exsim_source.py::test_const_and_gsprd |
| createRandomWeight | exsim_dmb.for | exsim.params.create_random_weight | test_exsim_geometry.py::test_create_random_weight_values_and_state<br>test_exsim_geometry.py::test_create_random_weight_zero_draw_becomes_0_001<br>test_exsim_params.py::test_rng_state_follows_the_random_weights |
| dur_path_cmp | exsim_dmb.for | exsim.path.dur_path_cmp | test_exsim_geometry.py::test_dur_path_cmp<br>test_exsim_limits.py::test_more_than_six_path_duration_hinges |
| findDistanceAndAzimuth | exsim_dmb.for | smsim.reff.find_distance_and_azimuth, exsim.geometry.find_distance_and_azimuth | test_exsim_geometry.py::test_site_coords_and_distance_azimuth |
| findSubFaultMoment | exsim_dmb.for | exsim.geometry.find_subfault_moment | test_exsim_geometry.py::test_find_subfault_moment |
| getAmps | exsim_dmb.for | exsim.params.get_amps | test_exsim_params.py::test_read_amps_false_and_get_amps<br>test_exsim_params.py::test_read_params_matches_fortran<br>test_exsim_limits.py::test_more_than_500_amplification_points |
| getInputParameters | exsim_dmb.for | exsim.params.read_params | test_exsim_params.py::test_read_params_matches_fortran<br>test_exsim_params.py::test_every_branch_has_a_variant<br>test_exsim_params.py::test_working_folder_is_the_default<br>test_exsim_params.py::test_title_is_kept_at_full_length<br>test_exsim_params.py::test_rng_state_follows_the_random_weights<br>test_exsim_limits.py::test_more_than_ten_spreading_segments<br>test_exsim_limits.py::test_more_than_six_path_duration_hinges<br>test_exsim_limits.py::test_more_than_3000_sites<br>test_exsim_extreme.py::test_extreme_case |
| LocateHypocentreRandomly | exsim_dmb.for | exsim.geometry.locate_hypocentre_randomly | test_exsim_geometry.py::test_locate_hypocentre_randomly_values_and_state |
| makeItComplex | exsim_dmb.for | exsim.timeseries.makeitcomplex | test_exsim_geometry.py::test_padding_and_make_it_complex<br>test_ts_units.py::test_makeitcomplex_avg_peak |
| MavroPapa | exsim_dmb.for | exsim.pulse.mavropapa | test_exsim_geometry.py::test_mavropapa<br>test_exsim_geometry.py::test_mavropapa_beyond_the_fortran_array_size<br>test_ts_units.py::test_mavropapa |
| padding | exsim_dmb.for | exsim.timeseries.padding | test_exsim_geometry.py::test_padding_and_make_it_complex<br>test_ts_units.py::test_padding<br>test_exsim_limits.py::test_padding_above_fortran_limit |
| sample | exsim_dmb.for | exsim.spectrum.sample | test_exsim_geometry.py::test_sample<br>test_exsim_geometry.py::test_sample_exact_on_given_spectrum<br>test_ts_units.py::test_computefaccn |
| site_coords_in_degrees | exsim_dmb.for | smsim.reff.site_coords_in_degrees, exsim.geometry.site_coords_in_degrees | test_exsim_geometry.py::test_site_coords_and_distance_azimuth |
| window | exsim_dmb.for | exsim.timeseries.window | test_ts_units.py::test_window<br>test_ts_units.py::test_wind2_scalar |
| wind2 | exsim_dmb.for | exsim.timeseries.wind2 | test_ts_units.py::test_wind2<br>test_ts_units.py::test_wind2_scalar |
| writeAcc | exsim_dmb.for | exsim.output.writeacc, exsim.output.site_w | test_exsim_dmb_runs.py::test_output_files |
| writeHUS | exsim_dmb.for | exsim.output.writehus | test_exsim_dmb_runs.py::test_output_files |
| writePar | exsim_dmb.for | exsim.params.write_params | test_exsim_params.py::test_write_params_matches_fortran<br>test_exsim_params.py::test_write_params_iseed_argument<br>test_exsim_params.py::test_sample_run_check_files_agree_in_everything_but_list_directed_spacing<br>test_exsim_extreme_sites.py::test_more_than_999_sites_get_their_own_files |
| writePSA_FA | exsim_dmb.for | exsim.output.writepsa_fa | test_exsim_dmb_runs.py::test_output_files |
| q_func | exsim_dmb.for | exsim.path.q_func, exsim.path.q_func_params | test_exsim_geometry.py::test_q_func<br>test_exsim_source.py::test_amplification_q_and_filter_pieces |
| findSubfaultDistance | exsim_dmb.for | smsim.reff.find_subfault_distance, exsim.geometry.find_subfault_distance, exsim.geometry.subfault_distances | test_exsim_geometry.py::test_subfault_distance_scalar_and_grid |
| findSubFaultDepth | exsim_dmb.for | exsim.geometry.find_subfault_depth | test_exsim_geometry.py::test_find_subfault_depth |
| amplf | exsim_dmb.for | exsim.site.amplf | test_exsim_geometry.py::test_amplf<br>test_exsim_geometry.py::test_amplf_table_not_ascending<br>test_exsim_source.py::test_amplification_q_and_filter_pieces<br>test_exsim_limits.py::test_more_than_500_amplification_points |
| findPeakValue | exsim_dmb.for | exsim.timeseries.findpeakvalue | test_ts_units.py::test_makeitcomplex_avg_peak<br>test_exsim_extreme_units.py::test_findpeakvalue_ignores_nan_and_keeps_infinity<br>test_exsim_extreme.py::test_extreme_case |
| ggnqf | exsim_dmb.for | exsim.geometry.ggnqf | test_exsim_geometry.py::test_ggnqf_values_and_state |
| NumberOfPulsingSubs | exsim_dmb.for | exsim.geometry.number_of_pulsing_subs, exsim.geometry.no_of_effective_subfaults | test_exsim_geometry.py::test_number_of_pulsing_subs_and_effective_count |
| sourceSpectra | exsim_dmb.for | exsim.source.source_spectra | test_exsim_source.py::test_source_spectra<br>test_exsim_source.py::test_defaults_come_from_params |
| trim_c | exsim_dmb_included_subprograms.for | smsim.util.trim_c | test_exsim_same.py::test_trim_c_and_upstr |
| UPSTR | exsim_dmb_included_subprograms.for | smsim.util.upstr | test_exsim_same.py::test_trim_c_and_upstr |
| SKIP | exsim_dmb_included_subprograms.for | smsim.util.skip | test_exsim_same.py::test_skip_and_skipcmnt |
| skipcmnt | exsim_dmb_included_subprograms.for | smsim.util.skipcmnt, smsim.fortran_io.Records.skipcmnt | test_exsim_same.py::test_skip_and_skipcmnt<br>test_exsim_params.py::test_read_params_matches_fortran |
| get_lun | exsim_dmb_included_subprograms.for | smsim.util.get_lun | test_exsim_same.py::test_get_lun |
| accsqint | exsim_dmb_included_subprograms.for | smsim.timedomain.accsqint | test_ts_units.py::test_acc2v_and_accsqint |
| dcdt | exsim_dmb_included_subprograms.for | smsim.timedomain.dcdt | test_ts_units.py::test_rmvtrend_dcdt_avgstd |
| locate | exsim_dmb_included_subprograms.for | smsim.util.locate | test_exsim_same.py::test_locate_and_locate_d<br>test_exsim_geometry.py::test_dur_path_cmp<br>test_exsim_dmb_stages.py::test_stages<br>test_exsim_extreme_units.py::test_smsim_locate_follows_the_fortran_bisection_for_nan_unsorted_and_equal_tables<br>test_exsim_extreme.py::test_extreme_case |
| locate_d | exsim_dmb_included_subprograms.for | smsim.reff.locate_d | test_exsim_same.py::test_locate_and_locate_d |
| avg_std | exsim_dmb_included_subprograms.for | smsim.util.avg_std | test_exsim_same.py::test_avg_std<br>test_ts_units.py::test_rmvtrend_dcdt_avgstd |
| zbrent | exsim_dmb_included_subprograms.for | smsim.ff_subs.zbrent | test_exsim_same.py::test_zbrent_converges_like_the_exsim_version<br>test_exsim_same.py::test_zbrent_unbracketed_root_prints_and_stops<br>test_exsim_same.py::test_zbrent_iteration_limit_prints_and_returns_b |
| dist_3df | exsim_dmb_included_subprograms.for | smsim.ff_subs.dist_3df | test_exsim_same.py::test_dist_3df_geographic_and_cartesian_grids_and_debug_lines |
| find_h | exsim_dmb_included_subprograms.for | smsim.ff_subs.find_h | test_exsim_same.py::test_find_h_all_cases_and_nan |
| km2deg_f | exsim_dmb_included_subprograms.for | smsim.reff.km2deg_f | test_exsim_same.py::test_km2deg_f |
| deg2km_f | exsim_dmb_included_subprograms.for | smsim.reff.deg2km_f | test_exsim_same.py::test_deg2km_f |
| yintrf | exsim_dmb_included_subprograms.for | smsim.reff.yintrf, exsim.interp.yintrf | test_exsim_same.py::test_yintrf<br>test_exsim_extreme_units.py::test_yintrf_equals_smsim_for_ordinary_tables_and_pads_with_zeros_where_smsim_cannot<br>test_exsim_extreme.py::test_extreme_case |
| FORK | exsim_dmb_included_subprograms.for | smsim.fft.fork | test_ts_units.py::test_fork |
| get_npw2 | exsim_dmb_included_subprograms.for | smsim.tdfilter.get_npw2 | test_ts_units.py::test_get_npw2<br>test_exsim_extreme_units.py::test_get_npw2_equals_smsim_and_gives_zero_below_one |
| rs_calc | exsim_dmb_included_subprograms.for | smsim.oscillator.rs_calc | test_ts_units.py::test_rs_calc |
| time_diff | exsim_dmb_included_subprograms.for | smsim.util.time_diff | test_exsim_same.py::test_time_diff |
| buttrlcf | exsim_dmb_included_subprograms.for | smsim.filters.buttrlcf, exsim.source.buttrlcf | test_exsim_same.py::test_buttrlcf_float64_and_float32_versions<br>test_exsim_source.py::test_amplification_q_and_filter_pieces |
| acc2v | exsim_dmb_included_subprograms.for | exsim.timeseries.acc2v | test_ts_units.py::test_acc2v_and_accsqint |
| rmvtrend | exsim_dmb_included_subprograms.for | smsim.timedomain.rmvtrend | test_ts_units.py::test_rmvtrend_dcdt_avgstd |
| ran1 | exsim_dmb_included_subprograms.for | smsim.rng.Rng.ran1 | test_exsim_same.py::test_ran1_exact_and_state<br>test_ts_units.py::test_ran1_gasdev_sequences |
| gasdev | exsim_dmb_included_subprograms.for | smsim.rng.Rng.gasdev | test_exsim_same.py::test_gasdev_exact_and_state<br>test_ts_units.py::test_ran1_gasdev_sequences |
| gsprd_f | exsim_dmb_included_subprograms.for | smsim.reff.gsprd_f_setup, exsim.path.gsprd_f_params | test_exsim_same.py::test_gsprd_f_with_entry_setup<br>test_exsim_source.py::test_const_and_gsprd<br>test_exsim_limits.py::test_more_than_ten_spreading_segments |
| icmpmx | icmpmx.for | smsim.oscillator.icmpmx | test_ts_units.py::test_rs_calc |
| rdrvaa | rdrvaa.for | smsim.oscillator.rdrvaa | test_ts_units.py::test_rs_calc |

## Notes on the rows

- The entries `gsprd_f_setup` and `gsprd_f_deallocate` of `gsprd_f` are not separate routines. `smsim.reff.gsprd_f_setup`
  returns the callable that replaces the SAVE variables. Its deallocate method does nothing.
- `icmpmx` and `rdrvaa` are included at the end of `rs_calc` in `exsim_dmb_included_subprograms.for`. Their source is in
  the SMSIM source folder and their port is `smsim.oscillator`.
- The main program is `exsim.simulate.run_exsim` (the loops, the files and the screen text) and `examples/exsim_dmb.py`
  (the prompt for the params file name). `exsim.geometry.no_of_effective_subfaults` ports the statements of the main
  program that give the INTEGER `NoOfEffectiveSubfaults` by the implicit typing rule.
- `computeStochasticWave` is split in three. `source_const` is the spectral constant, `high_cut` is the high-frequency
  factor that it shares with `sourceSpectra`, and `computestochasticwave` is the rest.
- `buttrlcf` has two ports because the EXSIM copy has no REAL declaration. The EXSIM copy computes in single precision
  (`exsim.source.buttrlcf`) and the SMSIM copies in double precision (`smsim.filters.buttrlcf`).
- `skipcmnt` is `smsim.util.skipcmnt`. The params reader calls `smsim.fortran_io.Records.skipcmnt`, which does the same on the
  records of the file.
- `findDistanceAndAzimuth`, `findSubfaultDistance` and `site_coords_in_degrees` are the functions of `smsim.reff`. The
  EXSIM copies are tested through an EXSIM driver. `subfault_distances` is the same arithmetic on arrays.
- Duplicates between the EXSIM package and `smsim` were compared line by line and on extreme input (NaN, Infinity, -0, 1e-45,
  3.4e38, 1e39, 1e300, +-2**31 and beyond, npts from -5 to 2**31 - 1, signnpw2 = NaN, tables that are NaN, unsorted, equal, of two
  points, with Infinity). Result of the comparison:
  - Identical, so the EXSIM copy was deleted and `exsim/_f32.py` imports the smsim function: `fint` is `smsim.f32math.ifix`
    (the two tests, `abs(x) >= 2**31` and `x >= 2**31 or x <= -2**31 - 1`, differ only for values in (-2**31 - 1, -2**31), which
    truncate to -2**31 in both), `wrap32` (`smsim.f32math.wrap32`), `sin`, `cos`, `atan`, `exp`, `sqrt`, `log10`, `power` and `pi`
    (`smsim.f32math`), `get_npw2` (`smsim.tdfilter.get_npw2`) and `locate` (`smsim.util.locate`). The EXSIM `locate` returned the
    1-based Fortran j and `smsim.util.locate` returns j - 1, so `exsim.path.dur_path_cmp` uses it as is and `exsim.simulate`
    adds 1 where it prints the index. The old statement that the smsim `locate` differs for NaN was out of date: it now runs the
    same bisection, and `test_smsim_locate_follows_the_fortran_bisection_for_nan_unsorted_and_equal_tables` checks it against a
    transcription of the Fortran on 14 tables and 16 points.
  - One change in smsim to make the copies removable: the functions of `smsim.f32math` took scalars only, and the EXSIM ones
    took arrays. `smsim.f32math._wrap` now returns a float32 array if any argument is an array. The scalar result is unchanged
    (float32 scalar, same value).
  - Kept in EXSIM: `exsim.interp.yintrf`. It differs from `smsim.reff.yintrf` for a NaN table or point and for `x` below an
    unsorted table. The Fortran of EXSIM gets tables of 500 values of which n are used, so `yin(n+1)` is the zero beyond n and the
    result is NaN or the value that the zeros give. The smsim port has tables of n values: it raises IndexError for j + 1 = n and
    reads `yin[-1]` for j = -1. `exsim.interp.yintrf` pads with zeros (the read before the table, `yin(0)`, is undefined in
    Fortran and the port also uses 0 there). Also kept: `exsim._f32.log` (alog) and `nint`, which have no smsim counterpart.
- The conversions from REAL to INTEGER use `exsim._f32.fint` (NaN, Infinity and values beyond 32 bits give -2147483648, as the
  x86 instruction does) and sums of INTEGER values that can leave the 32-bit range use `exsim._f32.wrap32`. `alog10` and `alog` are
  `exsim._f32.log10` and `log` (-Infinity for 0, NaN for a negative number). `computeResponse` uses
  `exsim.response._peak_displacement`: the recursive filter of `smsim.oscillator.rdrvaa` when coefficients and series are
  finite, and the sample loop of the Fortran otherwise (a NaN state is never above the peak, an Infinity is).

## Comparison of the EXSIM routines with the SMSIM sources

"Same" means the normalised code is equal (`test_exsim_diff.py`). Names that are in both file families are compared with
every SMSIM copy.

| Routine | EXSIM file | SMSIM copies compared | Result |
|---|---|---|---|
| accsqint | included | td_subs_from_make_file | same |
| avg_std | included | smsim_util_subs | same |
| buttrlcf | included | rv_td_subs, smsim_subs_for_rv_programs, td_subs_from_make_file | differs only by the declaration REAL buttrlcf of the SMSIM copies |
| dcdt | included | td_subs_from_make_file | same |
| deg2km_f | included | ff_subprograms, reff_included_subprograms | same |
| dist_3df | included | ff_subprograms: same. reff_included_subprograms: differs (it takes latitude and longitude only, has no cartesian flag, no rx_nga, ry0_nga) | EXSIM = ff_subprograms |
| find_h | included | ff_subprograms: same. reff_included_subprograms: EXSIM adds IMPLICIT NONE and declarations only | same code |
| findDistanceAndAzimuth | exsim_dmb.for | reff.for | same |
| findSubfaultDistance | exsim_dmb.for | reff.for | same |
| fork | included | td_subs_from_make_file | same |
| gasdev | included | recipes, smsim_subs_for_rv_programs, td_subs_from_make_file | same |
| get_lun | included | smsim_util_subs | same |
| get_npw2 | included | td_subs_from_make_file | same |
| getInputParameters | exsim_dmb.for | reff.for | differs: it reads a different params file (SMSIM-style block, source block, amplification files, averages, output, sites) and creates random slip weights |
| gsprd_f | included | ff_subprograms, reff_included_subprograms | same |
| km2deg_f | included | ff_subprograms, reff_included_subprograms | same |
| locate | included | recipes, reff_included_subprograms, smsim_subs_for_rv_programs, td_subs_from_make_file | same |
| locate_d | included | ff_subprograms, reff_included_subprograms | same |
| ran1 | included | recipes, smsim_subs_for_rv_programs, td_subs_from_make_file | same |
| rmvtrend | included | td_subs_from_make_file | same |
| rs_calc | included | td_subs_from_make_file | same |
| site_coords_in_degrees | exsim_dmb.for | reff.for | same |
| skip | included | reff_included_subprograms, smsim_util_subs | same |
| skipcmnt | included | reff_included_subprograms, smsim_util_subs | same |
| time_diff | included | smsim_util_subs | same |
| trim_c | included | smsim_util_subs: same. reff_included_subprograms: differs in code (len_trim against len and a blank test), same result for every defined input | same as smsim_util_subs |
| upstr | included | reff_included_subprograms, smsim_util_subs | same |
| window | exsim_dmb.for | none (no subprogram of that name in the SMSIM sources. wind_box is similar but takes pi = 4 atan(1.0), window takes 3.141593) | no namesake |
| writePar | exsim_dmb.for | reff.for | differs: many more parameters, written from COMMON |
| yintrf | included | ff_subprograms, reff_included_subprograms | same |
| zbrent | included | ff_subprograms: same. reff_included_subprograms: differs (the reff version PAUSEs, EXSIM STOPs after a message or returns after a message) | EXSIM = ff_subprograms |

## Tolerances and behaviour

- Single-precision arithmetic follows the order of the Fortran. Exact equality is required for everything built from
  `+ - * /` and sqrt: moments, durations, amplification interpolation, the spectrum sampling, the random draws and the
  generator state, the integer counts and hypocentres, and all values of the params file and its echo.
  `sin`, `cos`, `exp`, `log`, `atan` and real powers (`x**2.` included) call the C runtime in Fortran, and `exsim._f32` calls the
  same functions (`smsim.f32math`). Every test of a Fortran value is exact (0 ulp): `sourceSpectra`, `q_func`, `buttrlcf`,
  `find_subfault_depth`, `find_subfault_distance`, `mavropapa`, the windows, `computeStochasticWave`, `computeFACCN`, the averages.
- `gasdev` is exact (the log is the C runtime logf, as in the Fortran executable).
- `getInputParameters` receives the COMMON variable `iseed` as an argument and `createRandomWeight` uses the COMMON
  variable: the same storage. `Params.rng` holds the generator state after the read. `Params.iseed` is its integer, the
  value `writePar` prints.
- `createRandomWeight` replaces a draw of 0 by 0.001. `ran1` never returns 0, so Fortran cannot reach it. A stub
  generator tests it.
- Fortran stops raise `smsim.fortran_io.FortranValueError` after printing the same lines (compared with the Fortran screen
  output). Run time errors of Fortran (a REAL token for an INTEGER, a site list without `stop`) raise ValueError or EOFError.
- Boore's `run_check` files were made with a compiler that writes list-directed REAL values with one blank between them
  and `0.00000000E+00` for zero. The reference here is the gfortran build, as in the SMSIM port. The Python run agrees with
  Boore's files in values, not in digits (`test_exsim_runcheck.py`).
- Fortran behaviours of the main program that are reproduced and tested by the whole-program comparison:
  `NumberOfActiveSubs` is computed before the hypocentre loop with i0 = j0 = 0. `risetime_max` is reset to 0 for every
  hypocentre and never updated, so `nptsTotalWave` excludes the rise time. `computeResponse` zeroes the last 5 s of the
  summed series, which `computeFACCN` then transforms. `writePSA_FA` rounds `amag` in the caller, so the analytical pulse of
  later sites uses the rounded value. The FAS rms and geometric averages use only the frequencies with FA > 0.

## Fortran array limits and buffer lengths

No Fortran array limit is kept. The port sizes every array from the input: 3000 sites, 10 spreading segments, 6
path-duration hinges, 10 output frequencies, 500 response frequencies, 500 amplification-table points, 70000 samples in
`padding` and `MavroPapa` (the "Burp" stop above 131072 points) and the stop for `nfreq` above 500 do not exist. Strings
are not cut to the Fortran lengths (title 60, fault type 10, files 30 and 80, stem 120, site line 200). They keep their full
length, with leading and trailing blanks removed as `trim_c` does. Each limit has a test in `test_exsim_limits.py` that
runs an input beyond it and compares the result with an equivalent input inside the Fortran size. The format widths of
the Fortran output are kept, with one exception. Fortran writes a site number with `i3` (the `h_f0` and duration records and
the `For site` lines of the parameters echo), `i2` (the elapsed-time line), `i4` (the headers of the acceleration, husid and
PSA files), `i5` (`distances_psa`) and `i3.3` (the names `<stem>_times_sNNN.out`, `_acc_`, `_husid_` and `_psa_fs_`). A site
number that does not fit prints as `***`, and sites 1000 and above would all write the files named `s***`, one over the
other. Python does not copy this defect. A field or file name is as wide as the Fortran one when the site number fits in it
and has as many digits as the number needs when it does not (`exsim.output.site_w`, `exsim.simulate._site_file`), so every
output that Fortran can write correctly is the same as before. The other `i3` fields (hypocentre number, `i0`, `j0`, subfault
`i` and `j`) keep the Fortran width and print `***` above 999, as Fortran does
(`test_exsim_extreme.py::test_extreme_case[many_subfaults_1001_along_strike]`).
`test_exsim_extreme_sites.py::test_more_than_999_sites_get_their_own_files` runs 1005 sites with the per-site files on.

## Extreme input

`test_exsim_extreme.py` runs the original and Python on about 280 absurd or degenerate inputs (`reference/harness/exsim/extreme/`:
`make_exsim_extreme_cases.py` writes the params files, `run_exsim_extreme.py` runs the gfortran builds and stores the results in
`reference/data/exsim/extreme_fortran/`). The answer of such a run is meaningless. The test asks for the same screen text, the
same files, the same numbers (within the tolerance of `test_exsim_dmb_runs.py`), NaN, Infinity and `***` in the same places and
the same end of the run. A case whose original depends on undefined behaviour (an array index out of bounds, an uninitialised
variable) is skipped, with the reason, in `SKIPS` of the test. The check is a second build of the original with run-time
bounds checking and every uninitialised local variable set to a signalling NaN or a marker integer
(`extreme_fortran/<label>/chk.txt`).

Tolerance: none. The summed series, the Fourier amplitudes, the response spectra and every printed token equal the Fortran text
(measured largest difference 0 in all 258 cases that run). With the analytical pulse on, the sign of the zero-frequency bin of the
summed series (a rounding residue of about 1e-7) decides the sign of the zero-frequency bin that `MavroPapa` returns, so the series
must be bit-exact for the pulse cases to agree; they are.
