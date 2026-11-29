function s = tabs_rmv(string, nchar)
%TABS_RMV  Replace tabs among the first nchar characters of string by blanks. Ports tabs_rmv (smsim_util_subs.for).
s = char(string);
head = s(1:min(nchar, numel(s)));
head(head == sprintf('\t')) = ' ';
s = [head s(min(nchar, numel(s)) + 1:end)];
end
