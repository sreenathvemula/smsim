function m = rv_moments_fast(run, fup, level)
%RV_MOMENTS_FAST  The four spectral moments 2*int_0^fup A(f)^2 (2 pi f)^i df, i = 0, 1, 2, 4, by vectorised Gauss-Legendre
%   quadrature in double precision. Replaces the adaptive float32 odeint of smsim.amom_rv for fast use.
%   m = smsim.rv_moments_fast(run, fup, level). run is the smsim.setup_run struct with iaorins, idva, fosc, damp set
%   (as smsim.gm_rv sets them). level 1 (default): 8-point panels with edge ratio 1.02 on a geometric grid from fup*1e-7 to
%   fup; level 2: 10-point panels with ratio 1.004 (converged reference). Extra panel edges: the corner, filter and
%   amplification knots, and, for an oscillator, a refined grid across the resonance (width 30 damping). One call of
%   the vectorised spectrum evaluates the nodes for all four moments. Returns [m0 m1 m2 m4].
if nargin < 3, level = 1; end
c = smsim.constants();
p = run.params;
if level == 1 && isfinite(fup) && fup > 0
    if run.iaorins == 2 && run.fosc > 0 && isfinite(run.fosc) && run.damp >= 0.05 && isfinite(run.damp)
        m = shared_moments(run, fup, c);
        if all(isfinite(m)), return, end
    elseif run.iaorins == 1 && any(run.idva == [0 1 2])
        m = shared_moments(run, fup, c);
        if all(isfinite(m)), return, end
    end
end
if level == 1, ratio = 1.02; ng = 8; else, ratio = 1.004; ng = 10; end
n = ceil(log(1e7) / log(ratio));
e = fup * 10 .^ linspace(-7, 0, n + 1);
knots = [run.scale.fa run.scale.fb p.fhc1 p.fhc2 p.fcut p.fm p.famp(:)'];
if run.iaorins == 2 && run.fosc > 0
    d = max(run.damp, 1e-3);
    knots = [knots run.fosc * (1 + d * linspace(-30, 30, 240 * level + 1))];
end
knots = knots(isfinite(knots) & knots > 0 & knots < fup);
e = unique([0 e knots fup]);
% refine panels around the resonance: split each panel that lies within 30 damping of fosc further is covered by the knots
[x, w] = gauss_legendre(ng);
a = e(1:end-1); b = e(2:end);
f = (a + b) / 2 + (b - a) / 2 .* x(:);     % ng x npanel
wt = (b - a) / 2 .* w(:);
f = f(:); wt = wt(:);
A = smsim.rv_spect_double(f, run);
aa = A .^ 2;
om = c.TWOPI * f;
m = 2 * [sum(wt .* aa), sum(wt .* aa .* om), sum(wt .* aa .* om .^ 2), sum(wt .* aa .* om .^ 4)];
end

function m = shared_moments(run, fup, c)
% Moments of the ground motion (iaorins 1) or of an oscillator with damping of 0.05 or more. The spectrum of the ground
% displacement (idva = 0) does not depend on the oscillator or on idva, so smsim.rv_base_grid evaluates it once on the panels
% (ratio 1.04, 12 points, panel edges also at the corner and table frequencies and the transitions of spreading and Q) and
% keeps it between calls: the periods and the three ground motions of one magnitude and distance share it, and only the
% factor (2 pi f)^idva or the oscillator response is evaluated for each call. Against the converged level 2 integral the
% largest difference is 5e-10 in the 182 oscillator cases of TestRv (4.4e-8 before the extra panel edges, with ratio 1.01).
% Smaller damping uses the general code.
cache = smsim.rv_base_grid(run, fup);
if run.iaorins == 2
    % harmoscf for idva = 0 times 2*pi*fosc, in double
    fo = run.fosc;
    h2 = (c.TWOPI * fo) ^ 2 * cache.ff2 .^ 2 ./ ((fo * fo - cache.ff2) .^ 2 + (2.0 * fo * run.damp) ^ 2 * cache.ff2);
    aa = cache.b2f .* h2;
else
    aa = cache.b2f .* cache.om2f .^ run.idva;   % ((2 pi f)^idva)^2
end
m = 2 * (cache.Wf.' * aa).';
end

function [x, w] = gauss_legendre(n)
persistent cx cw
if numel(cx) >= n && ~isempty(cx{n}), x = cx{n}; w = cw{n}; return, end
k = 1:n - 1;
J = diag(k ./ sqrt(4 * k .^ 2 - 1), 1);
J = J + J';
[V, D] = eig(J);
[x, i] = sort(diag(D));
w = 2 * V(1, i)' .^ 2;
cx{n} = x; cw{n} = w;
end
