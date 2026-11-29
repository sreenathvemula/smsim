function npw2 = get_npw2(npts, signnpw2)
%GET_NPW2  Power of two at or above npts (signnpw2 >= 0) or at or below it (signnpw2 < 0). Ports get_npw2.
%   The exponent comes from a REAL logarithm, int(alog(float(npts))/alog(2.0)), as in Fortran. For npts <= 0 the
%   logarithm is -Infinity or NaN, INT of it is -2147483648 and 2.0**that is 0.
x = double(single(npts));
if x < 0, lg = NaN; else, lg = log(x); end   % log of a negative number is NaN in Fortran, not complex
npw2_exp = smsim.ifix(single(lg) / single(log(2)));
if signnpw2 < 0
    npw2 = smsim.ifix(single(2 ^ npw2_exp));
    return
end
temp = smsim.ifix(single(2 ^ npw2_exp));
if temp == npts
    npw2 = npts;
    return
end
npw2 = smsim.ifix(single(2 ^ smsim.wrap32(npw2_exp + 1)));
end
