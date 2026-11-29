function [status, cstr, i1, i2] = rc_field(kparm, cstr_in, ncstr_in, bufsize)
%RC_FIELD  Locate the kparm-th blank or comma separated field (the loop shared by rcc, rcf and rci).
%   status: 0 found, 1 fewer fields than kparm (label 801), 2 empty field (label 802). i1, i2 are 1-based.
cstr_in = char(cstr_in);
cstr = cstr_in(1:min(ncstr_in, numel(cstr_in)));
cstr = [cstr repmat(' ', 1, ncstr_in - numel(cstr))];
cstr(cstr == sprintf('\t')) = ' ';
cstr = [cstr repmat(' ', 1, bufsize - numel(cstr))];
n = ncstr_in + 1;
while true
    n = n - 1;
    c = chk(cstr, n, bufsize);
    if c ~= ' ' && c ~= ',', break, end
end
i2 = 0;
term = ' ';
i1 = 0;
status = 0;
for k = 1:kparm
    i1 = i2;
    while true
        i2 = i1;
        while true
            i1 = i1 + 1;
            if chk(cstr, i1, bufsize) ~= ' ', break, end
        end
        if term == ' ' && chk(cstr, i1, bufsize) == ','
            term = ',';
            continue
        end
        break
    end
    if i1 <= n, sub = cstr(i1:n); else, sub = ''; end
    iblank = find(sub == ' ', 1);
    if isempty(iblank), iblank = 0; end
    icomma = find(sub == ',', 1);
    if isempty(icomma), icomma = 0; end
    if iblank == 0 && icomma == 0 && k < kparm
        status = 1;
        return
    end
    if iblank == 0, iblank = n - i1 + 2; end
    if icomma == 0, icomma = n - i1 + 2; end
    i2 = i1 + min(iblank, icomma) - 1;
    if i2 > n, term = '.'; else, term = chk(cstr, i2, bufsize); end
end
if i2 == i1
    status = 2;
    return
end
% optional '>' in front of the value
kk = find(cstr(i1:i2) == '>', 1);
if isempty(kk), kk = 0; end
i1 = i1 + kk;
end

function c = chk(cstr, i, bufsize)
if i < 1 || i > bufsize
    error('smsim:rc:undefined', 'field search left the work array (undefined in Fortran)');
end
c = cstr(i);
end
