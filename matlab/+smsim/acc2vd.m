function [acc, vel, dis] = acc2vd(acc, dt, rmv_trnd, vel0, dis0)
%ACC2VD  Velocity and displacement by trapezoidal integration of acceleration. Ports acc2vd.
%   [acc, vel, dis] = smsim.acc2vd(acc, dt, rmv_trnd, vel0, dis0). acc is returned as given, or, if rmv_trnd, with the
%   straight line between its first and last points removed (Fortran replaces the input in place). Units follow acc and
%   dt. vel0 and dis0 are the initial velocity and displacement (default 0).
if nargin < 3, rmv_trnd = false; end
if nargin < 4, vel0 = 0; end
if nargin < 5, dis0 = 0; end
acc = single(acc(:));
if rmv_trnd, acc = smsim.rmvtrend(acc); end
vel = smsim.trapezoidal_integration(acc, dt, vel0);
dis = smsim.trapezoidal_integration(vel, dt, dis0);
end
