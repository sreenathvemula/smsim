# Coverage of the fast MATLAB code

Fortran routine or program | exact MATLAB | fast MATLAB | test of the fast code

| Fortran | Exact | Fast | Test |
|---|---|---|---|
| ran1, gasdev (bulk) | `smsim.Rng` | `smsim.fast.GaussStream` | `TestFastTd` (noise, gauss_stream_*), `TestFastCloseout` (clock-sized seeds), `TestFastClockSeed` |
| spect_amp on an array | `smsim.spect_amp` | `smsim.fast.spect_amp` | `TestFastSpect` |
| acc_ts (batched) | `smsim.acc_ts` | `smsim.fast.TdSim`, `acc_ts_batch`, `AccSource`, `a_ts_peaks` | `TestFastTd`, `TestFastPrograms` (a_ts_drvr), `TestFastExtremeAts` |
| rdrvaa, rs_calc (peak response) | `smsim.rdrvaa`, `smsim.rs_calc` | `smsim.fast.peak_rd`, `peak_psv` | `TestFastTd`, `TestFastCore` |
| gm_td | `smsim.gm_td` | `smsim.fast.gm_td` | `TestFastTd`, `TestFastPrograms` (gm_td_drvr, tmrsk_loop_td_drvr) |
| fs_td | `smsim.fs_td` | `smsim.fast.fs_td` | `TestFastTd`, `TestFastPrograms` (fas_td_drvr) |
| gm_add_noise_td | `smsim.gm_add_noise_td` | `smsim.fast.gm_add_noise_td` | `TestFastNoise` |
| avg_std (double) | `smsim.avg_std` | `smsim.fast.avg_std` | `TestFastTd` (through gm_td) |
| acc2vd, accsqint (batch) | `smsim.acc2vd`, `smsim.accsqint` | `smsim.fast.trap_cumulative` and the code in `gm_td` | `TestFastTd` |
| trapezoidal_integration | `smsim.trapezoidal_integration` | (exact) | `TestFastCloseout` |
| SMCWrite, SMCRead | `smsim.smc_write`, `smsim.smc_read` | (exact) | `TestFastCloseout` |
| tmrs_loop_rv_drvr_core (RvLoop) | `smsim.RvLoop` | `smsim.fast.RvLoop` (`point`, and `block`/`commit` for a run of periods at once) | `TestFastRvPrograms` (loop_block_equals_points) |
| gm_rv | `smsim.gm_rv` | `smsim.rv_gm_fast` (+ `rv_moments_fast`, `rv_cl68_fast`, `rv_pf_fast`) | `TestRvFast`, `TestFastRvPrograms`, `TestFastCore` |
| gm_rv for many periods, PGV and PGA (batched) | none | `smsim.rv_base_grid`, `rv_moments_osc`, `rv_moments_gm`, `rv_motion_osc`, `rv_cl68_batch`, `rv_pf_batch` | `TestRvFast` (oscillator_moments_*, ground_motion_moments_*, motion_batch_equals_scalar), `TestFastRvPrograms` (gm_rv_batch_equals_scalar) |
| write(fmt) of many records | `smsim.ffmt` | `smsim.ffmt_rows` (plan in `smsim.ffmt_plan`) | `TestFortranIO` (ffmt_rows_equals_ffmt) |
| list-directed read of the ratios program | `smsim.Records.read_reals` | `smsim.fast.NumberRecords` | `TestFastMisc` |

| Program | Exact | Fast | Test |
|---|---|---|---|
| a_ts_drvr | `examples/a_ts_drvr.m` | `examples/fast/a_ts_drvr.m` | `TestFastPrograms`, `TestFastExtremeAts`, `TestFastClockSeed` |
| fas_drvr | `examples/fas_drvr.m` | `examples/fast/fas_drvr.m` | `TestFastPrograms` |
| fas_td_drvr | `examples/fas_td_drvr.m` | `examples/fast/fas_td_drvr.m` | `TestFastPrograms` |
| gm_td_drvr | `examples/gm_td_drvr.m` | `examples/fast/gm_td_drvr.m` | `TestFastPrograms` |
| gm_add_noise_td (example) | `examples/gm_add_noise_td.m` | `examples/fast/gm_add_noise_td.m` | `TestFastNoise` |
| gm_rv_drvr | `examples/gm_rv_drvr.m` | `examples/fast/gm_rv_drvr.m` | `TestFastRvPrograms` |
| tbl_rv_drvr | `examples/tbl_rv_drvr.m` | `examples/fast/tbl_rv_drvr.m` | `TestFastRvPrograms` |
| tmrsk_loop_rv_drvr | `examples/tmrsk_loop_rv_drvr.m` | `examples/fast/tmrsk_loop_rv_drvr.m` | `TestFastRvPrograms` |
| TSKfromLoop.MRfromFile.rv_drvr | `examples/TSKfromLoop_MRfromFile_rv_drvr.m` | `examples/fast/TSKfromLoop_MRfromFile_rv_drvr.m` | `TestFastRvPrograms` |
| tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params | `examples/tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params.m` | `examples/fast/...` | `TestFastRvPrograms` |
| tmrsk_loop_td_drvr | `examples/tmrsk_loop_td_drvr.m` | `examples/fast/tmrsk_loop_td_drvr.m` | `TestFastPrograms` |
| fmrsk_loop_fas_drvr | `examples/fmrsk_loop_fas_drvr.m` | `examples/fast/fmrsk_loop_fas_drvr.m` | `TestFastPrograms` |
| ratios_of_loop_program_output | `examples/ratios_of_loop_program_output.m` | `examples/fast/ratios_of_loop_program_output.m` | `TestFastMisc` |
| reff | `examples/reff.m` | none: the exact program takes 5 to 140 ms | `TestFastMisc` (timing) |
| crustal_amps_interpolate | `examples/crustal_amps_interpolate.m` | none: the exact program takes 1 to 33 ms | `TestFastMisc` (timing) |
| exsim_dmb | `examples/exsim_dmb.m` | `+exsim/+fast` (done earlier) | `TestExsimFast` |
