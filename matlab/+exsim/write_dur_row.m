function write_dur_row(fid, isite, ihypo, i0, j0, hypo_distance, dur_75_05, arias)
%WRITE_DUR_ROW  One record of <stem>_hypo_info_dur_75_05.out.
F = @single; I = @(x) int32(x);
fprintf(fid, '%s\n', exsim.fmt_(['(4x,i' sprintf('%d', exsim.site_w(3, isite)) ', 2x,i3, 1x,i3, 1x,i3, 1x,es12.5, 1x,f9.2, 1x,es10.3)'], ...
    I(isite), I(ihypo), I(i0), I(j0), F(hypo_distance), F(dur_75_05), F(arias)));
end
