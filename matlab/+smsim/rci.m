function [i, ibgn, iend, istat] = rci(kparm, cstr_in, ncstr_in, i, ibgn, iend, istat)
%RCI  Read the kparm-th field as an INTEGER with format I12. Ports RCI.
%   Returns [i, ibgn, iend, istat] with the same istat values as rcf.
if nargin < 4, i = 0; end
if nargin < 5, ibgn = 0; end
if nargin < 6, iend = 0; end
if nargin < 7, istat = 0; end
[status, cstr, i1, i2] = rc_field(kparm, cstr_in, ncstr_in, max(500, ncstr_in + 1));
if status ~= 0
    istat = status;
    return
end
try
    val = smsim.read_i(cstr(i1:i2-1), 12);
catch
    istat = 3;
    return
end
i = val;
ibgn = i1;
iend = i2 - 1;
istat = 0;
end
