function [amin, amax, imin, imax] = mnmaxidx(a, nstrt, nstop, ninc)
%MNMAXIDX  Minimum, maximum and the 1-based index (into a) of the first sample that holds each. Ports mnmaxidx.
%   nstrt, nstop, ninc are 1-based as in Fortran (defaults 1, numel(a), 1).
if nargin < 2, nstrt = 1; end
if nargin < 3 || isempty(nstop), nstop = numel(a); end
if nargin < 4, ninc = 1; end
idx = nstrt:ninc:nstop;
seg = a(idx);
if isempty(seg) || isnan(seg(1))   % nothing is ever greater or smaller than a NaN start value
    k0 = nstrt;
    if ~isempty(a), v = a(k0); else, v = NaN; end
    amin = v; amax = v; imin = k0; imax = k0;
    return
end
[amin, kmin] = min(seg, [], 'omitnan');
[amax, kmax] = max(seg, [], 'omitnan');
imin = idx(kmin);
imax = idx(kmax);
end
