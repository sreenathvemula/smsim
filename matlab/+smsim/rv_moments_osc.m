function m = rv_moments_osc(run, fup, fosc, ngc, wd, nstep, rf)
%RV_MOMENTS_OSC  The spectral moments [m0 m1 m2 m4] (as smsim.rv_moments_fast) of oscillators of frequencies fosc (Hz, column
%   vector) and damping run.damp >= 0.05 at one magnitude and distance, one row per oscillator, by Gauss-Legendre quadrature in
%   double precision. m = smsim.rv_moments_osc(run, fup, fosc).
%   The ground-displacement spectrum is evaluated once per magnitude and distance on two nested grids (smsim.rv_base_grid):
%   a fine one (panel ratio 1.04) and a coarse one (panels of five fine ones, ratio 1.22), 12 points per panel. An
%   oscillator uses the fine nodes in a window around its frequency (the coarse panels that touch fosc*(1 -+ wd), wd = 0.5 or
%   10 damping if larger) and the coarse nodes elsewhere, where the response is smooth on the scale of a panel. The factor of
%   the oscillator is evaluated at the used nodes only, the coarse ones for all oscillators in one matrix. Rows are NaN where the
%   integral is not finite or the oscillator is outside the fast path (damping below 0.05, fup or fosc not positive and finite).
if nargin < 4 || isempty(ngc), ngc = 12; end
if nargin < 5 || isempty(wd), wd = 0.5; end
if nargin < 6, nstep = []; end
fosc = fosc(:);
nosc = numel(fosc);
m = NaN(nosc, 4);
if ~(isfinite(fup) && fup > 0 && isfinite(run.damp) && run.damp >= 0.05) || any(~(fosc > 0 & isfinite(fosc))), return, end
c = smsim.constants();
if nargin < 7, rf = []; end
cache = smsim.rv_base_grid(run, fup, ngc, nstep, rf);
d = run.damp;
% window in coarse panels, one per oscillator
w = max(wd, 10 * d);
ec = cache.ec;
lo = min(max(fosc * (1 - w), ec(1)), ec(end));
hi = min(max(fosc * (1 + w), ec(1)), ec(end));
j1 = discretize(lo, ec);
j2 = discretize(hi, ec);
% coarse nodes, all oscillators: outside the window
fo2 = fosc .^ 2;
h2 = ((c.TWOPI * fosc) .^ 2).' .* cache.fc2 .^ 2 ./ ((fo2.' - cache.fc2) .^ 2 + ((2.0 * fosc * d) .^ 2).' .* cache.fc2);
inwin = cache.pc >= j1.' & cache.pc <= j2.';
aa = cache.b2c .* h2;
aa(inwin) = 0;
mc = cache.Wc.' * aa;                                    % 4 x nosc
mf = zeros(4, nosc);
for k = 1:nosc
    sl = cache.f1(j1(k)):cache.f2last(j2(k));            % fine nodes of the window
    f2 = cache.ff2(sl);
    hh = (c.TWOPI * fosc(k)) ^ 2 * f2 .^ 2 ./ ((fo2(k) - f2) .^ 2 + (2.0 * fosc(k) * d) ^ 2 * f2);
    mf(:, k) = cache.Wf(sl, :).' * (cache.b2f(sl) .* hh);
end
m = 2 * (mc + mf).';
m(~all(isfinite(m), 2), :) = NaN;
end
