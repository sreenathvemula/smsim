# Coverage (MATLAB, finite-fault distance, crustal amplification and source-copy routines)

Scope of this file: the Fortran routines and programs that belong to none of the core, time-domain and random-vibration
parts of the MATLAB port: the program `reff` with its subprograms (`reff.for`, `reff_included_subprograms.for`), the
program `crustal_amps_interpolate` with its function, the routines of `ff_subprograms.for` that differ from the `reff`
copies, and the checks that the copies of a routine in several source files are identical. The rows follow
`python/COVERAGE.md`. Functions are in `matlab/+smsim/`, programs in `matlab/examples/`, tests in `matlab/tests/`, written
`Class::test`. References are the gfortran outputs in `reference/data/` (drivers and build scripts in
`reference/harness/`, see `reference/harness/README.md`).

Run: `matlab -batch "addpath('matlab'); results = runtests('matlab/tests'); disp(table(results)); assert(all([results.Passed]))"`
from `06_smsim_port`. The tests of this file are `TestReff`, `TestCrustalAmps`, `TestFfSubs`, `TestSourceCopies` and
`TestDatetimeLahey`.

Result: every REAL value of every case equals the gfortran value bit for bit (0 ulp), and every output file equals the
gfortran file byte for byte (the MATLAB programs write the CRLF line ends that gfortran writes on Windows). Screen lines
are compared too, except the prompt line and the PAUSE text of libgfortran. The Python port could not reach this: it
rounds a double result where Fortran calls the C runtime, so it allows 1 ulp for `findSubfaultDistance` (3 of 288 values
differ) and 1e-4 degrees for the azimuth of `dist_3df`. The MATLAB port calls the C runtime functions through
`smsim.powf`, `cosf`, `sinf`, `log10f`, `expf` and the new `smsim.misc_atan2f` and `misc_acosf`, and all 288 values and all
azimuths agree exactly. This also shows that `t**2.` with a REAL exponent is a call of `powf` in the gfortran build
(`findSubfaultDistance`, `findDistanceAndAzimuth`), unlike `m4calc**2.0` in `rmod_calc`, which the core port found to be folded.

| Fortran routine | source file | MATLAB function | test(s) |
|---|---|---|---|
| compute_reff (program) | reff.for | examples/reff.m | TestReff::reff_outputs_match_fortran (38 cases: 35 complete runs, the zbrent pause, the two stops), TestReff::all_options_are_covered_by_the_cases, TestReff::example_defaults_and_missing_control_file, TestReff::inputs_larger_than_the_fortran_arrays_are_accepted |
| compute_distances | reff.for | smsim.compute_distances | TestReff::reff_outputs_match_fortran (the effective distance of every site), TestReff::inputs_larger_than_the_fortran_arrays_are_accepted |
| finddistanceandazimuth | reff.for | smsim.finddistanceandazimuth | TestReff::finddistanceandazimuth |
| findsubfaultdistance | reff.for | smsim.findsubfaultdistance | TestReff::findsubfaultdistance |
| getinputparameters | reff.for | smsim.getinputparameters | TestReff::getinputparameters_all_cases, TestReff::getinputparameters_stops, TestReff::reff_outputs_match_fortran |
| site_coords_in_degrees | reff.for | smsim.site_coords_in_degrees | TestReff::site_coords_in_degrees |
| writepar | reff.for | smsim.writepar | TestReff::reff_outputs_match_fortran (every `_parameters.out` byte for byte) |
| zbrent | reff_included_subprograms.for | smsim.zbrent | TestReff::zbrent_on_polynomials_and_rational_functions, TestReff::zbrent_on_gsprd_q_avg_f, TestReff::zbrent_unbracketed_root_pauses, TestReff::zbrent_iteration_limit_pauses |
| zbrent | ff_subprograms.for | smsim.ff_zbrent | TestFfSubs::zbrent_converges_like_the_ff_version, TestFfSubs::zbrent_unbracketed_root_prints_and_stops, TestFfSubs::zbrent_iteration_limit_prints_and_returns_b, TestFfSubs::gsprd_functions_and_zbrent_on_gsprd_q_avg_f_match_ff_build |
| dist_3df | reff_included_subprograms.for | smsim.dist_3df | TestReff::dist_3df_grid (3200 stations, all nine cases of each of the three distances), TestReff::dist_3df_stops_when_no_region_matches |
| dist_3df | ff_subprograms.for | smsim.ff_dist_3df | TestFfSubs::dist_3df_geographic_and_cartesian_grids_and_debug_lines (11008 calls, 22016 DEBUG lines) |
| find_h | reff_included_subprograms.for, ff_subprograms.for | smsim.find_h, smsim.ff_find_h | TestReff::find_h_all_cases_and_nan, TestFfSubs::find_h_all_cases_and_nan |
| km2deg_f | reff_included_subprograms.for, ff_subprograms.for | smsim.km2deg_f | TestReff::km2deg_f_grid, TestReff::km2deg_f_outside_table_is_undefined, TestReff::km2deg_and_deg2km_are_inverse_to_within_table_error, TestFfSubs::km2deg_f_matches_ff_build |
| deg2km_f | reff_included_subprograms.for, ff_subprograms.for | smsim.deg2km_f | TestReff::deg2km_f_grid, TestReff::deg2km_f_beyond_70_is_undefined, TestFfSubs::deg2km_f_matches_ff_build |
| yintrf | reff_included_subprograms.for, ff_subprograms.for | smsim.yintrf | TestReff::yintrf, TestFfSubs::yintrf_matches_ff_build |
| locate_d | reff_included_subprograms.for, ff_subprograms.for | smsim.locate_d | TestReff::locate_nr_and_locate_d, TestFfSubs::locate_d_matches_ff_build |
| gsprd_f (and entries gsprd_f_setup, gsprd_f_deallocate) | reff_included_subprograms.for, ff_subprograms.for | smsim.gsprd_f_setup, smsim.gsprd_f, smsim.gsprd_deallocate | TestReff::gsprd_f_gsprd_q_f_gsprd_q_avg_f, TestReff::gsprd_f_reference_distance_not_one, TestReff::gsprd_setup_accepts_more_than_ten_segments, TestFfSubs::gsprd_functions_and_zbrent_on_gsprd_q_avg_f_match_ff_build |
| gsprd_q_f (and entries) | reff_included_subprograms.for, ff_subprograms.for | smsim.gsprd_q_f_setup, smsim.gsprd_q_f, smsim.gsprd_deallocate | TestReff::gsprd_f_gsprd_q_f_gsprd_q_avg_f, TestFfSubs::gsprd_functions_and_zbrent_on_gsprd_q_avg_f_match_ff_build |
| gsprd_q_avg_f (and entries) | reff_included_subprograms.for, ff_subprograms.for | smsim.gsprd_q_avg_f_setup, smsim.gsprd_q_avg_f, smsim.gsprd_deallocate | TestReff::gsprd_f_gsprd_q_f_gsprd_q_avg_f, TestReff::zbrent_on_gsprd_q_avg_f, TestFfSubs::gsprd_functions_and_zbrent_on_gsprd_q_avg_f_match_ff_build |
| q_f (and entry q_f_setup) | reff_included_subprograms.for, ff_subprograms.for | smsim.q_f_setup, smsim.q_f, smsim.ff_q_f_setup | TestReff::q_f, TestFfSubs::q_f_matches_ff_build, TestSourceCopies::q_f_differs_only_in_the_end_of_file_character |
| crustal_amps_interpolate (program) | crustal_amps_interpolate.for | examples/crustal_amps_interpolate.m | TestCrustalAmps::program_output_matches_fortran (51 cases: 48 complete runs, an invalid interpolation type, an invalid frequency, a wrong date), TestCrustalAmps::program_requires_valid_frequency_line, TestCrustalAmps::example_default_control_file_and_missing_file, TestCrustalAmps::tables_larger_than_the_fortran_arrays_are_read_and_used |
| crustal_amps_interpolate_function | crustal_amps_interpolate_function.for | smsim.crustal_amps_interpolate_function | TestCrustalAmps::function_all_types_and_tables (2128 values), TestCrustalAmps::function_ends_and_bad_type |
| get_date, get_time (Lahey style of DATETIME.FOR) | DATETIME.FOR | smsim.get_date, smsim.get_time (style 'lahey') | TestDatetimeLahey::get_date_and_get_time_lahey_style (the Microsoft style is TestStandaloneUtil::microsoft_date_and_time_layout in the core file) |
| sort2 (NSTACK branch) | smsim_util_subs.for | smsim.sort2 (third argument) | TestSort2Nstack::nstack_branch_and_results_match_fortran (core file, already complete) |

The routines that the other source files copy (`trim_c`, `upstr`, `skip`, `skipcmnt`, `locate`) are ported in the core
file. `TestReff::reff_copies_of_trim_c_upstr_and_skipcmnt_match_matlab` runs the copies in `reff_included_subprograms.for`
(Fortran output `RTRIM`, `RUPSTR`, `RSK` of `reff_subs.txt`) against `smsim.trim_c`, `upstr` and `Records.skipcmnt`.

## Source copies

| Check | test |
|---|---|
| every routine that two of `td_subs_from_make_file.for`, `smsim_subs_for_rv_programs.for` and `rv_td_subs.for` hold has the same code, and `rv_td_subs.for` holds no routine of its own | TestSourceCopies::every_shared_routine_is_identical_in_the_three_source_files |
| `rv_subs.for` is the first 900 lines of `smsim_subs_for_rv_programs.for`; its five routines have the same code | TestSourceCopies::rv_subs_is_the_first_900_lines_of_smsim_subs_for_rv_programs, TestSourceCopies::rv_routines_have_the_same_code_as_the_main_library |
| seven routines of `ff_subprograms.for` have the same code as in `reff_included_subprograms.for`, `zbrent`, `dist_3df` and `find_h` differ, `q_f` differs by the end-of-file character | TestSourceCopies::ff_routines_with_the_same_code_as_reff_included_subprograms, TestSourceCopies::ff_routines_that_differ_are_the_ones_ported_in_ff_subs, TestSourceCopies::q_f_differs_only_in_the_end_of_file_character, TestSourceCopies::ff_routines_are_all_accounted_for |

## Helpers that have no Fortran routine of their own

| MATLAB function | role | test(s) |
|---|---|---|
| smsim.misc_atan2f, smsim.misc_acosf | `atan2f` and `acosf` of the C runtime (`System.MathF`, as `smsim.crt_call`), for `dist_3df` and `findDistanceAndAzimuth` | TestReff::dist_3df_grid, TestReff::finddistanceandazimuth, TestFfSubs::dist_3df_geographic_and_cartesian_grids_and_debug_lines |
| smsim.misc_dist_3df_core | the part of `dist_3df` that the reff and ff versions share | the dist_3df tests above |
| smsim.misc_gsprd | the body of `gsprd_f` and `gsprd_q_f` | the gsprd tests above |
| smsim.misc_km_tables | the REAL literal tables of `km2deg_f` and `deg2km_f` | the km2deg_f and deg2km_f tests above |

## Behaviour that differs from the Fortran program, and why

- The Fortran programs prompt for the control file and repeat the prompt until the file exists. The MATLAB examples take the
  file name as an argument (default `reff.ctl`, `crustal_amps_interpolate.ctl`) and return status 1 (`reff`) or `[]`
  (`crustal_amps_interpolate`) after the message ` ******* FILE DOES NOT EXIST ******* ` or ` ******* CONTROL FILE ... DOES NOT EXIST ******* `.
- `pause` in `zbrent` (root not bracketed, 100 iterations) throws `smsim:FortranStop:Runtime` after printing `PAUSE ...` to
  the error unit, as `smsim.fpause` does. `reff` has written the parameters file and the header of the distances file by then,
  which is what the Fortran program leaves when its input ends. The `ff_subprograms.for` version prints its message and stops
  (first case) or returns `b` (second case), as the Fortran file does.
- `km2deg_f` with a reference latitude outside 0 to 70 degrees and `deg2km_f` beyond 70 degrees index outside the Fortran
  table (undefined). Both throw `smsim:reff:undefined`.
- Spreading segments, sites, subfaults, table points and output frequencies are not limited to the 10, 300, 200, 2000 and
  10000 of the Fortran arrays (tests with 11 segments, 301 sites, 201 subfaults, 2501 table points and 10001 frequencies).
- `find_h` with NaN input prints its message and returns the values passed in (Fortran leaves `h` and `icase` unset).
  `dist_3df` then stops with the Fortran message (`icase_jb /= 1-9`).
- A control file for `crustal_amps_interpolate` whose frequency line holds a non-integer `nfreqs` (the shipped file has
  `0.005 100 50`) is a Fortran read error. It throws `smsim:Records:bad`.
- The scalar functions return doubles that hold singles (the convention of the package). Their computation is in `single`.
- State of the Fortran functions with entry points (`q_f`, `gsprd_f`, `gsprd_q_f`, `gsprd_q_avg_f`) is a struct returned by
  the `*_setup` function and passed to the evaluation function. The `*_deallocate` entries return 1 (`smsim.gsprd_deallocate`).
