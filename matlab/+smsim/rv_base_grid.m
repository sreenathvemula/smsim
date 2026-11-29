function cache = rv_base_grid(run, fup, ngc, nstep, rf)
%RV_BASE_GRID  The ground-displacement spectrum A(f) on the quadrature nodes of the fast random-vibration moments, kept between
%   calls for one run (magnitude, distance, parameters) and fup. cache = smsim.rv_base_grid(run, fup, ngc, nstep). Two nested
%   grids of Gauss-Legendre panels from fup*1e-7 to fup, with panel edges also at the corner and table frequencies of the
%   spectrum: a fine one (panel ratio rf, default 1.04, 12 points per panel) and a coarse one (panels of nstep fine panels, default 5,
%   with ngc points, default 12). The poles of an oscillator response lie 0.05 of fosc from the real axis at the least, so a
%   fine panel of 4 percent keeps the 12-point rule below 1e-13 there (ratios up to 1.08 give the same 5e-10 against a
%   converged integral, the limit of that integral, in the 182 oscillator cases of TestRv). Fields: fine nodes ff2 = f^2, b2f = A^2, the weights Wf
%   (columns for the moments of order 0, 1, 2, 4 of 2 pi f), om2f = (2 pi f)^2; the same for the coarse nodes (fc2, b2c, Wc);
%   ec the coarse edges, pc the coarse panel of each coarse node, f1 and f2last the first and last fine node of each coarse
%   panel. A is evaluated with iaorins 1, idva 0 (run.iaorins, idva, fosc and damp do not matter).
if nargin < 3 || isempty(ngc), ngc = 12; end
if nargin < 4 || isempty(nstep), nstep = 5; end
if nargin < 5 || isempty(rf), rf = 1.04; end
persistent store
r0 = run; r0.iaorins = 1; r0.idva = 0; r0.fosc = 0; r0.damp = 0;
% gsprd option 1 overwrites r1_dmb_gsprd before it uses it (smsim.gsprd_freq_side_effects), so it is not part of the key
if r0.params.i_gsprd_option == 1, r0.params.r1_dmb_gsprd = 0; end
% the last 4 grids are kept (the Sea22 samples and the oscillator and ground-motion calls of a point alternate between a few runs)
for k = numel(store):-1:1
    e = store{k};
    if e.fup == fup && e.ngc == ngc && e.nstep == nstep && e.rf == rf && isequal(e.run, r0)
        cache = e;
        if k < numel(store), store(k) = []; store{end + 1} = e; end
        return
    end
end
cache = build(r0, fup, ngc, nstep, rf, smsim.constants());
store{end + 1} = cache;
if numel(store) > 4, store(1) = []; end
end

function cache = build(r0, fup, ngc, nstep, rf, c)
% Panel edges, nodes, weights and the ground-displacement spectrum on both grids.
p = r0.params;
n = ceil(log(1e7) / log(rf));
E = fup * 10 .^ linspace(-7, 0, n + 1);
knots = [r0.scale.fa r0.scale.fb p.fhc1 p.fhc2 p.fcut p.fm p.famp(:)' smsim.rv_break_freqs(r0)];
knots = knots(isfinite(knots) & knots > 0 & knots < fup);
ef = unique([0 E knots fup]);
ec = unique([0 E(1:nstep:end) knots fup]);
nf = numel(ef) - 1;
mid = (ef(1:end-1) + ef(2:end)) / 2;
cidx = discretize(mid, ec);                               % coarse panel of each fine panel
first = [1, find(diff(cidx) > 0) + 1];
last = [first(2:end) - 1, nf];
ngf = 12;
[xf, wf] = gl(ngf);
[xc, wc] = gl(ngc);
[ff, wtf] = nodes(ef, xf, wf);
[fc, wtc] = nodes(ec, xc, wc);
base = smsim.rv_spect_double([ff; fc], r0);
nff = numel(ff);
omf = c.TWOPI * ff; omc = c.TWOPI * fc;
cache = struct('run', r0, 'fup', fup, 'ngc', ngc, 'nstep', nstep, 'rf', rf, 'ec', ec, ...
    'f1', (first - 1) * ngf + 1, 'f2last', last * ngf, ...
    'ff2', ff .* ff, 'b2f', base(1:nff) .^ 2, 'Wf', [wtf, wtf .* omf, wtf .* omf .^ 2, wtf .* omf .^ 4], 'om2f', omf .^ 2, ...
    'fc2', fc .* fc, 'b2c', base(nff + 1:end) .^ 2, 'Wc', [wtc, wtc .* omc, wtc .* omc .^ 2, wtc .* omc .^ 4], ...
    'pc', reshape(repmat(1:numel(ec) - 1, ngc, 1), [], 1));
end

function [f, wt] = nodes(e, x, w)
a = e(1:end - 1); b = e(2:end);
f = (a + b) / 2 + (b - a) / 2 .* x(:);
wt = (b - a) / 2 .* w(:);
f = f(:); wt = wt(:);
end

function [x, w] = gl(n)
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
