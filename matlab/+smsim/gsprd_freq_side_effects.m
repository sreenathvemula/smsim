function run = gsprd_freq_side_effects(run)
%GSPRD_FREQ_SIDE_EFFECTS  What gsprd_freq leaves in COMMON when spect_amp calls it (Fortran passes COMMON variables).
%   run = smsim.gsprd_freq_side_effects(run) returns the run with the Params updated (MATLAB structs are values, so
%   the caller must use the returned run, where Python mutates the Params object).
%   Option 1 sets its argument r1 = min(rmod, 60), which overwrites r1_dmb_gsprd. Option 2 sets r_ref = 1.0, which
%   overwrites r_ref and so changes const in the next const_am0_gsprd call (setup_run). The first has no effect on a
%   result. The second changes the output when the params file has gsprd option 2 with r_ref /= 1 and a driver
%   computes more than one magnitude and distance per params file (gm_rv_drvr). Ports
%   spectrum.gsprd_freq_side_effects.
p = run.params;
if p.i_gsprd_option == 1
    p.r1_dmb_gsprd = double(single(min(run.rmod, 60.0)));
elseif p.i_gsprd_option == 2
    p.r_ref = 1.0;
end
run.params = p;
end
