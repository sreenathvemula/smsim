function fup = rv_get_fup_write(fid_sum, fm, akappa, amp_cutoff)
%RV_GET_FUP_WRITE  get_fup for the loop drivers, with its line in the summary file. Returns the REAL fup (a double that
%   holds the single). Ports looprv.get_fup_write: the loop drivers print fup with 1pe10.3 and no leading text change.
fup = double(single(smsim.get_fup(single(fm), single(akappa), single(amp_cutoff))));
fprintf(fid_sum, '%s\n', [' fup calculated in driver = ' smsim.ffmt('(1pe10.3)', fup)]);
end
