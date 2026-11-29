function [c, nc, ibgn, iend] = rcc(kparm, cstr_in, ncstr_in, c, nc, ibgn, iend)
%RCC  Read the kparm-th blank or comma separated field of cstr_in as a character string. Ports RCC.
%   Returns [c, nc, ibgn, iend]. A missing or empty field gives nc = 0 and the other values unchanged (defaults
%   '', 0, 0, 0). ibgn and iend are the 1-based first and last character of the field. A leading '>' is skipped.
%   A string of only blanks reads CSTR(0:0) in Fortran (undefined): this throws smsim:rc:undefined.
if nargin < 4, c = ''; end
if nargin < 5, nc = 0; end
if nargin < 6, ibgn = 0; end
if nargin < 7, iend = 0; end
[status, cstr, i1, i2] = rc_field(kparm, cstr_in, ncstr_in, max(1000, ncstr_in + 1));
if status ~= 0
    nc = 0;
    return
end
c = cstr(i1:i2-1);
nc = i2 - i1;
ibgn = i1;
iend = i2 - 1;
end
