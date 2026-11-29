function iseed = iseed_from_seed(seed, icount)
%ISEED_FROM_SEED  The initial iseed that acc_ts, gm_td and a_ts_drvr derive from the params seed.
%   Fortran: iseed = -abs(icount) if seed == -999 (icount from SYSTEM_CLOCK, given here or taken from the clock),
%   else -abs(seed), where seed is REAL and iseed INTEGER, so a fractional seed is truncated toward zero.
%   A negative iseed makes the first ran1 call start a new series. Ports rng.iseed_from_seed.
if seed == -999
    if nargin < 2 || isempty(icount)
        icount = mod(floor(posixtime(datetime('now')) * 1000), 2147483647);
    end
    iseed = -abs(double(icount));
    return
end
% REAL seed: -abs(seed) is a REAL, converted to INTEGER by truncation. A value outside the 32-bit range
% (and NaN) gives -2147483648, which is what the x86 conversion instruction returns.
iseed = smsim.ifix(-abs(single(seed)));
end
