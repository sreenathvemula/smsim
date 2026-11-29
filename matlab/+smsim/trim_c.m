function [out, nchar] = trim_c(cstr)
%TRIM_C  Strip leading and trailing blanks and tabs. Ports trim_c (smsim_util_subs.for).
%   Returns the new cstr and nchar. The text moves to the start, the rest of cstr is blank, and the length is
%   unchanged. nchar is 0 for an all-blank cstr (returned unchanged). A string of only tabs and blanks that
%   contains a tab leaves nchar unset in Fortran: this throws smsim:trim_c:undefined.
cstr = char(cstr);
nend = find(cstr ~= ' ', 1, 'last');
if isempty(nend)
    out = cstr;
    nchar = 0;
    return
end
work = cstr(1:nend);
work(work == sprintf('\t')) = ' ';
if all(work == ' ')
    error('smsim:trim_c:undefined', 'trim_c: string holds only tabs and blanks (nchar is unset in Fortran)');
end
nchar2 = find(work ~= ' ', 1, 'last');
nchar1 = find(work ~= ' ', 1);
nchar = nchar2 - nchar1 + 1;
out = [work(nchar1:nchar2) repmat(' ', 1, numel(cstr) - nchar)];
end
