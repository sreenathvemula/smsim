function [rd, rv, aa] = rs_calc(acc, omega, damp, dt, v0, d0, use_straightline_interp)
%RS_CALC  Peak response (rd, rv, aa) of one oscillator, single values. Ports rs_calc.
%   [rd, rv, aa] = smsim.rs_calc(acc, omega, damp, dt, v0, d0, use_straightline_interp). With use_straightline_interp
%   true the straight-line interpolation of smsim.icmpmx is used when the period is shorter than 10 dt (or dt is 0),
%   otherwise, and by default, smsim.rdrvaa. gm_td always uses the default. The argument order (v0 before d0) is that
%   of Fortran.
if nargin < 5, v0 = 0; end
if nargin < 6, d0 = 0; end
if nargin < 7, use_straightline_interp = false; end
om = double(single(omega)); dp = double(single(damp)); dtd = double(single(dt));
pr = 4.0 * asin(1.0) / om;
if use_straightline_interp && (dtd == 0.0 || pr < 10.0 * dtd)
    z = smsim.icmpmx(double(acc(:)), dtd, pr, om, dp);
    rd = single(z(1)); rv = single(z(2)); aa = single(z(3));
else
    [rd, rv, aa] = smsim.rdrvaa(acc, omega, damp, dt, d0, v0);
end
end
