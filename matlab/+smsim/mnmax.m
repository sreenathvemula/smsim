function [amin, amax] = mnmax(a, nstrt, nstop, ninc)
%MNMAX  Minimum and maximum of a(nstrt:ninc:nstop), indices 1-based as in Fortran. Ports mnmax.
%   Starts from a(nstrt) and updates on strict comparisons, so NaN values are skipped, and a NaN in a(nstrt)
%   is returned for both (every comparison with it is false). Defaults: nstrt 1, nstop numel(a), ninc 1.
if nargin < 2, nstrt = 1; end
if nargin < 3 || isempty(nstop), nstop = numel(a); end
if nargin < 4, ninc = 1; end
seg = a(nstrt:ninc:nstop);
if isempty(seg)
    if nstrt > 0 && nstrt <= numel(a), amin = a(nstrt); amax = a(nstrt); else, amin = NaN; amax = NaN; end
    return
end
if isnan(seg(1)), amin = seg(1); amax = seg(1); return, end
amin = min(seg, [], 'omitnan');
amax = max(seg, [], 'omitnan');
end
