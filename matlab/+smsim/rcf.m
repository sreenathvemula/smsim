function [f, ibgn, iend, istat] = rcf(kparm, cstr_in, ncstr_in, f, ibgn, iend, istat)
%RCF  Read the kparm-th field as a REAL with format F15.0. Ports RCF.
%   Returns [f, ibgn, iend, istat] (f as a double that holds the single value). istat 0 success, 1 fewer than kparm
%   fields, 2 empty field, 3 unreadable field. For istat > 0 the value f is unchanged (default 0).
if nargin < 4, f = 0; end
if nargin < 5, ibgn = 0; end
if nargin < 6, iend = 0; end
if nargin < 7, istat = 0; end
[status, cstr, i1, i2] = rc_field(kparm, cstr_in, ncstr_in, max(500, ncstr_in + 1));
if status ~= 0
    istat = status;
    return
end
try
    val = smsim.read_f(cstr(i1:i2-1), 15);
catch
    istat = 3;
    return
end
f = double(val);
ibgn = i1;
iend = i2 - 1;
istat = 0;
end
