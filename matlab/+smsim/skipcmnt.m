function comments = skipcmnt(records)
%SKIPCMNT  Skip a comment block of a smsim.Records; returns the cellstr of comment lines (ncomments = numel).
%   Ports skipcmnt (smsim_util_subs.for): one line, then lines that start with ! or |.
comments = records.skipcmnt();
end
