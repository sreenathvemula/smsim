function lun = get_lun(open_units)
%GET_LUN  Highest unit number from 99 down to 10 that is not in open_units, else -1. Ports get_lun.
%   Fortran asks the run time system (inquire) which units are open. MATLAB has no unit numbers, so the caller
%   passes the set it treats as open.
taken = open_units(:)';
lun = -1;
for k = 99:-1:10
    if ~any(taken == k), lun = k; return, end
end
end
