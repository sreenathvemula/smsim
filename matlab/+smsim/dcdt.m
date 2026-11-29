function z = dcdt(y, dt, indx1, indx2, ldc, ldt)
%DCDT  Remove the mean (ldc) or the least-squares line (ldt) fitted over samples indx1 ... indx2 (1-based). Ports dcdt.
%   z = smsim.dcdt(y, dt, indx1, indx2, ldc, ldt) subtracts from the whole series (single column). The mean is removed
%   in preference to the trend if both flags are set. With ldc the Fortran routine writes two debug lines to the
%   screen, ' indx1, indx2, avy' and the three values (list-directed); this function does the same.
z = single(y(:));
if ~ldc && ~ldt, return, end
dt = single(dt);
nsum = indx2 - indx1 + 1;
i = (indx1:indx2).';
x = single(i - 1) * dt;
yy = z(indx1:indx2);
sumxy = sumseq(x .* yy);
sumx = sumseq(x);
sumx2 = sumseq(x .* x);
sumy = sumseq(yy);
if ldc
    avy = sumy / single(nsum);
    z = z - avy;
    fprintf('%s\n', ' indx1, indx2, avy');
    fprintf('%s\n', smsim.ld_line(int32(indx1), int32(indx2), avy));
    return
end
bxy = (sumxy - sumx * sumy / single(nsum)) / (sumx2 - sumx * sumx / single(nsum));
axy = (sumy - bxy * sumx) / single(nsum);
qxy = dt * bxy;
z = z - (axy + single((0:numel(z) - 1).') * qxy);
end

function s = sumseq(v)
% sum in single precision in index order, starting from 0.
if isempty(v), s = single(0); return, end
c = cumsum(single(v));
s = c(end);
end
