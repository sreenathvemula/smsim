function m = rv_moments_cells(runs, fup, fosc, idva)
%RV_MOMENTS_CELLS  The spectral moments [m0 m1 m2 m4] (as smsim.rv_moments_fast) of many cells of one table of tbl_rv_drvr at once:
%   runs is a column struct array of smsim.setup_run structs with the same parameters and damping and each its own magnitude,
%   distance and source scaling, for one oscillator (fosc > 0, idva 0, damping 0.05 or more) or for ground motion (fosc 0, idva
%   0, 1 or 2). Row i of m belongs to runs(i); NaN rows where the integral is not finite or the oscillator is outside the fast path.
%   m = smsim.rv_moments_cells(runs, fup, fosc, idva).
%   One set of Gauss-Legendre panels (12 points) serves all cells: panels of ratio 1.22 from fup*1e-7 to fup, split to ratio 1.04
%   within 50 percent (10 damping if larger) of fosc, with edges at the corner and table frequencies of every cell. The factors
%   of the spectrum that do not depend on the cell (low-cut and high-cut filters, crustal amplification, oscillator response)
%   are evaluated once, the others (source shape, diminution, spreading, constant) for each cell on the shared nodes, and the
%   moments of all cells are one matrix product. The spectrum is that of smsim.rv_spect_double without the REAL-exact tail of the
%   diminution (below 1e-13 of the peak).
n = numel(runs);
m = NaN(n, 4);
run = runs(1);
p = run.params;
if ~(isfinite(fup) && fup > 0), return, end
isosc = fosc > 0;
if isosc && ~(isfinite(fosc) && isfinite(run.damp) && run.damp >= 0.05), return, end
c = smsim.constants();
rf = 1.04; nstep = 5;
N = ceil(log(1e7) / log(rf));
E = fup * 10 .^ linspace(-7, 0, N + 1);
keep = mod(0:N, nstep) == 0;
if isosc
    w = max(0.5, 10 * run.damp);
    keep = keep | (E >= fosc * (1 - w) & E <= fosc * (1 + w));
end
knots = [p.fhc1 p.fhc2 p.fcut p.fm p.famp(:)'];
for i = 1:n, knots = [knots runs(i).scale.fa runs(i).scale.fb smsim.rv_break_freqs(runs(i))]; end %#ok<AGROW>
knots = knots(isfinite(knots) & knots > 0 & knots < fup);
e = unique([0 E(keep) E(end) knots fup]);
[x, wg] = gl(12);
a = e(1:end - 1); b = e(2:end);
f = reshape((a + b) / 2 + (b - a) / 2 .* x(:), [], 1);
wt = reshape((b - a) / 2 .* wg(:), [], 1);
om = c.TWOPI * f;
W = [wt, wt .* om, wt .* om .^ 2, wt .* om .^ 4];
shared = smsim.buttrlcf(f, p.fcut, p.norder) .* smsim.high_cut_filter(f, p) .* smsim.crustal_amp_factor(f, p.famp, p.amp, 2);
B = zeros(numel(f), n);
if p.fr1 >= 0, qv = smsim.q(f, p, 0); end   % Q depends on the magnitude only in the Stafford form (fr1 < 0)
for i = 1:n
    r = runs(i);
    if p.fr1 == -1.0, dist = r.rrup; else, dist = r.rmod; end
    if p.fr1 < 0, qv = smsim.q(f, p, r.amag); end
    dm = exp(-c.PI * (smsim.kappa_f(r.amag, p) + dist ./ (p.c_q * qv)) .* f);
    if p.fm ~= 0.0, dm = dm ./ sqrt(1.0 + (f / p.fm) .^ 8); end
    if p.i_gsprd_option > 0 && p.i_gsprd_option < 6
        gs = smsim.gsprd_freq(f, r.rmod, p.r_ref, p.i_gsprd_option, p.r1_dmb_gsprd, p.pgsprd_r_le_r1_lf, p.pgsprd_r_le_r1_hf, ...
            p.pgsprd_r_gt_r1, p.ft1_dmb_gsprd, p.ft2_dmb_gsprd);
    else
        gs = 1;
    end
    A = r.gs.freq_indep_factor * shared .* smsim.spect_shape(f, r.scale) .* dm .* gs;
    B(:, i) = A .^ 2;
end
if isosc
    H = (c.TWOPI * fosc) ^ 2 * f .^ 4 ./ ((fosc * fosc - f .^ 2) .^ 2 + (2.0 * fosc * run.damp) ^ 2 * f .^ 2);
else
    H = om .^ (2 * idva);
end
m = 2 * (W.' * (B .* H)).';
m(~all(isfinite(m), 2), :) = NaN;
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
