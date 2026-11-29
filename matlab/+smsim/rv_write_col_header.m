function rv_write_col_header(fid, tag_out, less_output, samples)
%RV_WRITE_COL_HEADER  Write the column headings of the column file of the random-vibration loop drivers to fid.
%   smsim.rv_write_col_header(fid, tag_out, less_output, samples). tag_out is the four-character column tag, less_output
%   selects the subset of columns, samples true adds the sample column and the Q parameter columns of the Sea22
%   driver. Ports the heading statements shared by tmrsk_loop_rv_drvr, TSKfromLoop.MRfromFile.rv_drvr and
%   tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params (looprv.write_col_header).
if nargin < 4, samples = false; end
t = tag_out;
first = {};
if samples, first = {'sample'}; end
if less_output
    spec = smsim.RvLoop.FMT_HEAD_LESS;
    if samples, spec = ['(1x,a,' spec(2:end - 1) ', 9x,a, 6x,a, 6x,a, 6x,a, 8x,a)']; end
    extra = {};
    if samples, extra = {'Q0', 'eta_a', 'eta_b', 'eta_g', 'c_q'}; end
    txt = smsim.ffmt(spec, first{:}, 'damp', ['T:' t], ['F:' t], 'M', 'Rjb', 'h', 'Rrup', 'F_FF', 'Rps', 'k0', 'numsource', ...
        ['S:' t], 'gmim_V76(useDK80eq2)(g)', 'gmim_V76(useDK80eq2)(cgs)', extra{:});
else
    spec = smsim.RvLoop.FMT_HEAD_FULL;
    if samples, spec = ['(1x,a,' spec(2:end)]; end
    txt = smsim.ffmt(spec, first{:}, 'damp', ['T:' t], ['F:' t], 'M', 'Rjb', 'h', 'Rrup', 'F_FF', 'Rps', 'k0', 'numsource', ...
        ['S:' t], 'psa(cgs)_V76(useDK80eq2)', 'psa(g)_V76(useDK80eq2)', 'psv(cgs)_V76(useDK80eq2)', ...
        'sd(cgs)_V76(useDK80eq2)', 'gmim_V76(useDK80eq2)(g)', 'gmim_V76(useDK80eq2)(cgs)', ['fa:' t], ...
        ['fb:' t], ['DurSource:' t], ['DurPath:' t], ['DurEx:' t], ['DurRMS:' t], 'DurRMS/DurEx', 'T/DurEx', ...
        'DurOsc', 'DurOsc/DurEx', 'avib_used', 'avib_bj84', 'avib_lp99', 'y_rms', ...
        'log(psa_V76(useDK80eq2)(cgs))', 'log(psa_V76(useDK80eq2)(g))', 'na_V76(useDK80eq2)', 'anz', 'amom0', ...
        'amom1', 'amom2', 'amom4', 'dk-delta', 'R2PF:V76(useDK80eq2)', 'slope(power_of_rps_in_gsprd)', ...
        'gsprd', 'R2PF:CL_eq68_(special_purpose,_to_compare_with_R2PF:DKeq02)', 'Q');
end
fprintf(fid, '%s\n', txt);
end
