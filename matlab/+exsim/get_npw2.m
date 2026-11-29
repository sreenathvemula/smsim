function npw2 = get_npw2(npts, signnpw2)
%GET_NPW2  Power of two at or above npts (signnpw2 >= 0) or at or below it (signnpw2 < 0). Ports get_npw2.
%   The exponent is INT(alog(REAL(npts))/alog(2.0)) in REAL arithmetic, so npts <= 0 gives -2147483648 and then 0,
%   and 2.0**exponent above 2**127 is Infinity, whose INT is -2147483648. Returns a double that holds an integer.
x = double(single(npts));
if x < 0
    lg = NaN;
elseif x == 0
    lg = -Inf;
else
    lg = log(x);
end
npw2_exp = smsim.ifix(single(single(lg) / single(log(2.0))));
if signnpw2 < 0
    npw2 = smsim.ifix(p2(npw2_exp));
    return
end
temp = smsim.ifix(p2(npw2_exp));
if temp == npts
    npw2 = npts;
    return
end
npw2 = smsim.ifix(p2(smsim.wrap32(npw2_exp + 1)));
end

function v = p2(k)
% 2.0**REAL(k) as a single: exact for a power of two, Infinity above the single range, 0 below it.
v = single(pow2(double(single(k))));
end
