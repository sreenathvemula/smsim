function b = rv_motion_osc(run, perosc, m, idva)
%RV_MOTION_OSC  smsim.motion_from_moments (fast path, dur4n_block false) for oscillators at many periods at once, and for peak
%   ground velocity and acceleration.
%   b = smsim.rv_motion_osc(run, perosc, m, idva). run is the smsim.setup_run struct (iaorins 2 for the oscillator rows) with
%   damp set, perosc the periods (column vector, s) and m the moments [m0 m1 m2 m4], one row per period (smsim.rv_moments_osc).
%   idva (default all 0) marks the rows of ground motion (iaorins 1) with idva 1 (velocity) or 2 (acceleration), the periods -1
%   and 0 of the loop programs: for them perosc is not used, and avib, avib_bj84 and avib_lp99 are NaN (the call leaves them
%   unset). b has the fields of smsim.rv_result as column vectors (double values that hold singles), in REAL arithmetic in the
%   order of the Fortran statements as motion_from_moments does, and b.ok. b.ok is false, and the other fields are absent, when any period needs the
%   scalar code: a screen message (arg1 or arg2 below 0, a Drms/Dex table cell out of range), a value that is not finite, an
%   osc_crrctn without a branch (the values of the previous call stay in COMMON) or a failure of the peak-factor integrals.
F = @single;
YNULL = double(single(-9.99));
b = struct('ok', false);
runs = run(:);   % one run for all rows, or one per row (the cells of a table of tbl_rv_drvr)
run = runs(1);
p = run.params;
c = smsim.constants();
n = numel(perosc);
perosc = perosc(:);
if nargin < 4 || isempty(idva), idva = zeros(n, 1); end
idva = idva(:);
isgm = idva > 0;
isos = ~isgm;
m0 = F(m(:, 1)); m1 = F(m(:, 2)); m2 = F(m(:, 3)); m4 = F(m(:, 4));
if ~all(isfinite(m(:))) || any(m0 <= 0) || any(m2 <= 0) || any(m4 <= 0), return, end
if ~any(p.osc_crrctn == 0:5), return, end
pi_ = F(c.PI);

arg1 = F(1.0) - m1 .* m1 ./ m0 ./ m2;
if any(arg1 < 0), return, end
deltay = smsim.sqrtf(arg1);
xi = m2 ./ smsim.sqrtf(m0 .* m4);
arg2 = F(1.0) - xi .* xi;
if any(arg2 < 0), return, end
eps_rv = smsim.sqrtf(arg2);
freq20 = smsim.sqrtf(m2 ./ m0) ./ (F(2.0) * pi_);
freq42 = smsim.sqrtf(m4 ./ m2) ./ (F(2.0) * pi_);

rr = @(i) runs(min(i, numel(runs)));
dursource = zeros(n, 1); durpath = zeros(n, 1);
for i = 1:n
    dursource(i) = double(F(smsim.dursource(p, rr(i).scale)));
    durpath(i) = double(F(smsim.durpath(rr(i).rmod, p)));
end
durex = F(dursource) + F(durpath);

% duration for the rms of the oscillator (the ground-motion rows get durex)
twopi = F(c.TWOPI);
damp = F(run.damp);
po = perosc; po(isgm) = 1;
fosc = F(1 ./ po);
tosc = F(1.0) ./ (twopi * damp .* fosc);
k = p.osc_crrctn;
avib_bj84 = F(1.0) / F(3.0);
avib_lp99 = deltay .* smsim.sqrtf(twopi);
if k == 0
    avib = ones(n, 1); trms = durex;
elseif k == 1
    avib = repmat(double(avib_bj84), n, 1);
    x = fosc .* durex; rf = x .* x .* x;
    trms = durex + tosc .* (rf ./ (rf + F(avib)));
elseif k == 2
    avib = double(avib_lp99);
    x = fosc .* durex; rf = x .* x;
    trms = durex + tosc .* (rf ./ (rf + F(avib)));
else
    avib = ones(n, 1);
    trms = durex;
    if any(isos)
        per_dex = F(perosc(isos)) ./ durex(isos);
        if k == 3, tabs = {p.bt12wna}; elseif k == 4, tabs = {p.bt12ena}; else, tabs = {p.bt12ena, p.bt12wna}; end
        f = zeros(numel(per_dex), numel(tabs), 'single');
        for i = 1:numel(tabs)
            ri = find(isos);
            d = drms_rows(double(per_dex), [rr(ri).amag].', [rr(ri).rmod].', double(damp), tabs{i}, c.TWOPI);
            if isempty(d), return, end
            f(:, i) = F(d);
        end
        if numel(tabs) == 1, drms = f(:, 1); else, drms = F(0.5) * (f(:, 1) + f(:, 2)); end
        trms(isos) = durex(isos) .* drms;
    end
end
trms(isgm) = durex(isgm);
trms = F(trms);
if ~all(isfinite(trms)) || any(trms <= 0), return, end
rms = smsim.sqrtf(m0 ./ trms);

ane = F(2.0) * freq42 .* durex;
anz = F(2.0) * freq20 .* durex;
ane(ane <= 1.0) = F(1.002);
anz(anz <= F(1.33)) = F(1.33);
arias = F(0.0) * m0;
isa = idva == 2;
arias(isa) = pi_ / (F(2.0) * F(981.0)) * m0(isa);
td = ones(n, 1, 'single');
if any(isgm) && any(k == [3 4 5])
    gi = find(isgm);
    t = td_rows(p, [rr(gi).amag].', [rr(gi).rmod].', idva(gi));
    if any(isnan(t)), return, end
    td(gi) = F(t);
end

cl1 = smsim.sqrtf(F(2.0) * smsim.logf(anz));
cl2 = cl1 + F(0.5772) ./ cl1;
try
    [cl68, zup_used] = smsim.rv_cl68_batch(double(ane), double(xi), p.zup);
catch
    return
end
cl68 = F(cl68);

dyp = deltay;
lessd = F(damp) > dyp & isos;                   % Fortran amax1(deltay, damp) for oscillators: deltay unless damp is larger
dyp(lessd) = F(damp);
anz_prime = anz;
lo = dyp <= F(0.10);
mid = ~lo & dyp <= F(0.69);
if any(lo), anz_prime(lo) = max(F(2.1), F(2.0) * dyp(lo) .* anz(lo)); end
if any(mid), anz_prime(mid) = (F(1.63) * smsim.powf(dyp(mid), F(0.45)) - F(0.38)) .* anz(mid); end
big = anz_prime > 1.0;
dk1 = repmat(single(YNULL), n, 1); dk2 = dk1;
dk1(big) = smsim.sqrtf(F(2.0) * smsim.logf(anz_prime(big)));
dk2(big) = dk1(big) + F(0.5772) ./ dk1(big);

[na, pf, ok] = smsim.rv_pf_batch(double(anz), double(deltay), p.eps_int);
if ~ok, return, end
pf = F(pf);
gm = td .* (rms .* pf);

if ~all(isfinite([double(cl68); double(gm); double(cl1); double(cl2)])), return, end

col = @(x) repmat(double(x), n / numel(x), 1);
b = struct();
b.gmsim = col(gm);
b.amom0 = col(m0); b.amom1 = col(m1); b.amom2 = col(m2); b.amom4 = col(m4);
b.deltay = col(deltay); b.eps_rv = col(eps_rv); b.xi = col(xi);
b.freq20 = col(freq20); b.freq42 = col(freq42);
b.dursource_calc = col(dursource); b.durpath_calc = col(durpath); b.durex = col(durex);
b.trms = col(trms); b.rms_from_get_motion = col(rms);
b.ane = col(ane); b.anz = col(anz);
b.arias_rv = col(arias); b.td_rv_mod = col(td);
b.pk_rms_cl_1 = col(cl1); b.pk_rms_cl_2 = col(cl2);
b.zup_used = zup_used; b.pk_rms_cl_eq68 = col(cl68);
b.pk_cl_eq68 = col(td .* rms .* cl68); b.pk_cl_1 = col(td .* rms .* cl1); b.pk_cl_2 = col(td .* rms .* cl2);
b.deltay_prime = col(dyp); b.anz_prime = col(anz_prime);
b.pk_rms_dk_1 = col(dk1); b.pk_rms_dk_2 = col(dk2);
b.pk_dk_2 = col(td .* rms .* dk2);
b.pk_dk_2(~big) = YNULL; b.pk_rms_dk_1(~big) = YNULL; b.pk_rms_dk_2(~big) = YNULL;
b.na_dk80_eq2 = na; b.pk_rms_dk80_eq2 = col(pf); b.pk_dk80_eq2 = col(gm);
b.avib = col(avib); b.avib_bj84 = col(avib_bj84); b.avib_lp99 = col(avib_lp99);
b.avib(isgm) = NaN; b.avib_bj84(isgm) = NaN; b.avib_lp99(isgm) = NaN;
y = repmat(YNULL, n, 1);
b.ane_dur4n_trms = y; b.anz_dur4n_trms = y; b.anz_prime_dur4n_trms = y;
b.pk_rms_dk_1_dur4n_trms = y; b.pk_rms_dk_2_dur4n_trms = y; b.pk_dk_2_dur4n_trms = y;
b.zup_used_dur4n_trms = y; b.pk_rms_cl_eq68_dur4n_trms = y; b.pk_cl_eq68_dur4n_trms = y;
b.ok = true;
end

function d = drms_vec(per_dex, amag, rmod, damp, bt, twopi)
% Drms/Dex in double precision for a vector of per_dex (the same formula as drms_fast of motion_from_moments), [] when the scalar
% code has to run: the magnitude or distance is outside the table, the cell is empty, or a result is not a finite real number.
d = [];
[ok, j, k, logr] = smsim.rv_bt12_cell(amag, rmod, bt, '');
if ~ok || (bt.c(1, j, k) == 0.0 && bt.c(2, j, k) == 0.0) || any(per_dex <= 0), return, end
C = [bt.c(:, j, k), bt.c(:, j + 1, k), bt.c(:, j + 1, k + 1), bt.c(:, j, k + 1)];
t = (amag - bt.m(j)) / (bt.m(j + 1) - bt.m(j));
u = (double(logr) - bt.logr(k)) / (bt.logr(k + 1) - bt.logr(k));
eta = per_dex(:);
pw = eta .^ C(3, :);
f = C(1, :) + C(2, :) .* (1.0 - pw) ./ (1.0 + pw);
bt12osc = 1.0 + C(4, :) .* (1.0 / (twopi * damp)) .* (eta ./ (1.0 + C(5, :) .* eta .^ C(6, :))) .^ C(7, :);
y = log10(f .* bt12osc);
yi = (1.0 - t) * (1.0 - u) * y(:, 1) + t * (1.0 - u) * y(:, 2) + t * u * y(:, 3) + (1.0 - t) * u * y(:, 4);
dd = 10.0 .^ yi;
if ~isreal(dd) || ~all(isfinite(dd)), return, end
d = dd;
end

function t = td_factor(p, run, idva)
% TD/RV factor of PGV (idva 1) or PGA (idva 2) for osc_crrctn 3 to 5, as td_rv_mod_of in motion_from_moments. NaN where the
% scalar code has to run: the point is outside a table or in an empty cell (the scalar code prints a message), or the factor is ynull.
F = @single;
YNULL = double(single(-9.99));
k = p.osc_crrctn;
if k == 3, tabs = {p.bt12wna}; elseif k == 4, tabs = {p.bt12ena}; else, tabs = {p.bt12ena, p.bt12wna}; end
v = zeros(1, numel(tabs));
for i = 1:numel(tabs)
    bt = tabs{i};
    if idva == 1, tab = bt.td_rv_pgv; else, tab = bt.td_rv_pga; end
    [ok, j, kk] = smsim.rv_bt12_cell(run.amag, run.rmod, bt, '');
    if ~ok || tab(j, kk) == 0.0, t = NaN; return, end
    v(i) = smsim.rv_bt12_td_rv(run.amag, run.rmod, tab, bt, YNULL);
end
if k == 5, t = double(F(0.5) * (F(v(1)) + F(v(2)))); else, t = v(1); end
if t == YNULL, t = NaN; end
end

function d = drms_rows(per_dex, amag, rmod, damp, bt, twopi)
% drms_vec for one table with a magnitude and distance for each row: [] when any row needs the scalar code.
d = [];
[ok, j, k, logr] = cells_of(amag, rmod, bt);
n = numel(per_dex);
if ~all(ok) || any(per_dex <= 0), return, end
sz = size(bt.c); nm = sz(2);
cc = reshape(bt.c, sz(1), []);
ix = {j + (k - 1) * nm, j + 1 + (k - 1) * nm, j + 1 + k * nm, j + k * nm};
if any(cc(1, ix{1}) == 0 & cc(2, ix{1}) == 0), return, end
bm = bt.m(:);
t = (amag - bm(j)) ./ (bm(j + 1) - bm(j));
lr = bt.logr(:);
u = (double(logr) - lr(k)) ./ (lr(k + 1) - lr(k));
y = zeros(n, 4);
for q = 1:4
    C = cc(:, ix{q}).';
    eta = per_dex;
    pw = eta .^ C(:, 3);
    f = C(:, 1) + C(:, 2) .* (1.0 - pw) ./ (1.0 + pw);
    bt12osc = 1.0 + C(:, 4) .* (1.0 / (twopi * damp)) .* (eta ./ (1.0 + C(:, 5) .* eta .^ C(:, 6))) .^ C(:, 7);
    y(:, q) = log10(f .* bt12osc);
end
yi = (1.0 - t) .* (1.0 - u) .* y(:, 1) + t .* (1.0 - u) .* y(:, 2) + t .* u .* y(:, 3) + (1.0 - t) .* u .* y(:, 4);
dd = 10.0 .^ yi;
if ~isreal(dd) || ~all(isfinite(dd)), return, end
d = dd;
end

function t = td_rows(p, amag, rmod, idva)
% td_factor for many rows (cells of a table): NaN rows (all of them) where the scalar code has to run.
F = @single;
YNULL = double(single(-9.99));
n = numel(amag);
k = p.osc_crrctn;
if k == 3, tabs = {p.bt12wna}; elseif k == 4, tabs = {p.bt12ena}; else, tabs = {p.bt12ena, p.bt12wna}; end
v = zeros(n, numel(tabs));
for i = 1:numel(tabs)
    bt = tabs{i};
    [ok, j, kk, logr] = cells_of(amag, rmod, bt);
    if ~all(ok), t = NaN(n, 1); return, end
    sz = size(bt.td_rv_pga); nm = sz(1);
    for iv = 1:2
        rows = idva == iv;
        if ~any(rows), continue, end
        if iv == 1, tab = bt.td_rv_pgv; else, tab = bt.td_rv_pga; end
        jr = j(rows); kr = kk(rows);
        i1 = jr + (kr - 1) * nm; i2 = jr + 1 + (kr - 1) * nm; i3 = jr + 1 + kr * nm; i4 = jr + kr * nm;
        if any(tab(i1) == 0.0), t = NaN(n, 1); return, end
        y1 = F(tab(i1)); y2 = F(tab(i2)); y3 = F(tab(i3)); y4 = F(tab(i4));
        mj = F(bt.m(jr)); mj1 = F(bt.m(jr + 1)); lk = F(bt.logr(kr)); lk1 = F(bt.logr(kr + 1));
        tt = (F(amag(rows)) - mj(:)) ./ (mj1(:) - mj(:));
        uu = (logr(rows) - lk(:)) ./ (lk1(:) - lk(:));
        v(rows, i) = double((F(1.0) - tt) .* (F(1.0) - uu) .* y1(:) + tt .* (F(1.0) - uu) .* y2(:) + tt .* uu .* y3(:) + (F(1.0) - tt) .* uu .* y4(:));
    end
end
if k == 5, t = double(F(0.5) * (F(v(:, 1)) + F(v(:, 2)))); else, t = v(:, 1); end
t(t == YNULL) = NaN;
if any(isnan(t)), t = NaN(n, 1); end
end

function [ok, j, k, logr] = cells_of(amag, rmod, bt)
% rv_bt12_cell for vectors, silent: table indices of each (magnitude, distance) and whether it is inside the table.
j = smsim.locate(single(bt.m(1:bt.nm)), single(amag));
logr = smsim.log10f(single(rmod));
k = smsim.locate(single(bt.logr(1:bt.nr)), logr);
ok = j >= 1 & j < bt.nm & k >= 1 & k < bt.nr;
j = max(j, 1); k = max(k, 1);
end
