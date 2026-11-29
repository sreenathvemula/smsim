function c = components(f, run)
%COMPONENTS  The factors that spect_amp multiplies, as a struct of arrays (before the instrument term), in double.
%   Fields: buttrlcf, high_cut_filter, spect_shape, crustal_amp_factor, dimin, gsprd_freq (1 if i_gsprd_option is
%   0, 6 or 7). spect_amp_displacement is their product times freq_indep_factor. f scalar or array (Hz).
p = run.params;
f = double(f);
c.buttrlcf = smsim.buttrlcf(f, p.fcut, p.norder);
c.high_cut_filter = smsim.high_cut_filter(f, p);
c.spect_shape = smsim.spect_shape(f, run.scale);
c.crustal_amp_factor = smsim.crustal_amp_factor(f, p.famp, p.amp, 2);   % interp_type 2: lin f, log A
c.dimin = smsim.dimin(f, p, run.amag, run.rmod, run.rrup);
if p.i_gsprd_option > 0 && p.i_gsprd_option < 6
    c.gsprd_freq = smsim.gsprd_freq(f, run.rmod, p.r_ref, p.i_gsprd_option, p.r1_dmb_gsprd, ...
        p.pgsprd_r_le_r1_lf, p.pgsprd_r_le_r1_hf, p.pgsprd_r_gt_r1, p.ft1_dmb_gsprd, p.ft2_dmb_gsprd);
else
    c.gsprd_freq = ones(size(f));
end
end
