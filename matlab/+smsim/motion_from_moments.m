function res = motion_from_moments(run, perosc, amom0, amom1, amom2, amom4, common, dur4n_block, fast)
%MOTION_FROM_MOMENTS  Everything get_motion does after the four spectral moments: durations, number of extrema, rms
%   and the peak factors. Ports the second half of get_motion.
%   res = smsim.motion_from_moments(run, perosc, amom0, amom1, amom2, amom4, common, dur4n_block). Separate so that it
%   can be tested with the moments Fortran computed. run is the struct of smsim.setup_run with iaorins, idva, fosc and
%   damp set (as gm_rv sets them). common is an smsim.RvCommon (default none: then every field the call leaves unset
%   is NaN). dur4n_block true runs the block that iflag = 0 switches off in Fortran, which repeats the peak-factor
%   calculation with the number of extrema and zero crossings taken over trms instead of durex.
%   REAL (single) arithmetic in the order of the Fortran statements, with logf and powf of the C runtime. Fields as in
%   smsim.rv_result; all values are doubles that hold singles. fast true (default false) computes the peak factors with
%   the double-precision smsim.rv_cl68_fast and smsim.rv_pf_fast.
if nargin < 7, common = []; end
if nargin < 8 || isempty(dur4n_block), dur4n_block = false; end
if nargin < 9, fast = false; end
res = motion_body(run, perosc, amom0, amom1, amom2, amom4, common, dur4n_block, fast);
if ~isempty(common)
    res = common.merge(res);
else
    names = fieldnames(res);
    for i = 1:numel(names)
        if isempty(res.(names{i})), res.(names{i}) = NaN; end
    end
end
end

function res = motion_body(run, perosc, amom0, amom1, amom2, amom4, common, dur4n_block, fast)
p = run.params;
F = @single;
YNULL = double(single(-9.99));   % REAL ynull
c = smsim.constants();
res = smsim.rv_result();
m0 = F(amom0); m1 = F(amom1); m2 = F(amom2); m4 = F(amom4);
res.amom0 = double(m0); res.amom1 = double(m1); res.amom2 = double(m2); res.amom4 = double(m4);
pi_ = F(c.PI);
ynull = F(YNULL);

arg1 = F(1.0) - m1 * m1 / m0 / m2;
if arg1 < 0.0
    fprintf('%s\n', [' !!! arg1 in deltay calc = ' ' ' smsim.es_(10, 3, arg1) '; .lt. 0, so setting = 0.0']);
    arg1 = F(0.0);
end
deltay = smsim.sqrtf(arg1);   % "q" of Der Kiureghian (1980)
xi = m2 / smsim.sqrtf(m0 * m4);
arg2 = F(1.0) - xi * xi;
if arg2 < 0.0
    fprintf('%s\n', [' !!! arg2 in eps_rv calc = ' ' ' smsim.es_(10, 3, arg2) '; .lt. 0, so setting = 0.0']);
    arg2 = F(0.0);
end
eps_rv = smsim.sqrtf(arg2);
freq20 = smsim.sqrtf(m2 / m0) / (F(2.0) * pi_);
freq42 = smsim.sqrtf(m4 / m2) / (F(2.0) * pi_);
res.deltay = double(deltay); res.xi = double(xi); res.eps_rv = double(eps_rv);
res.freq20 = double(freq20); res.freq42 = double(freq42);

% Duration of excitation for the number of extrema, duration of rms for the amplitude.
res.dursource_calc = double(F(smsim.dursource(p, run.scale)));
res.durpath_calc = double(F(smsim.durpath(run.rmod, p)));
durex = F(res.dursource_calc) + F(res.durpath_calc);
res.durex = double(durex);
if run.iaorins >= 2
    [trms, res, ok] = trms_osc(p, run, res, perosc, common, fast);
    if ~ok, res = ynull_result(res); return, end
else
    trms = double(durex);
end
trms = F(trms);
res.trms = double(trms);
rms = smsim.sqrtf(m0 / trms);
res.rms_from_get_motion = double(rms);

ane = F(2.0) * freq42 * durex;
anz = F(2.0) * freq20 * durex;
if ane <= 1.0, ane = F(1.002); end
if anz <= F(1.33), anz = F(1.33); end
res.ane = double(ane); res.anz = double(anz);

% Arias intensity (meaningful for PGA only): 0.0 * amom0 is NaN where amom0 is infinite
if run.iaorins == 1 && run.idva == 2
    res.arias_rv = double(pi_ / (F(2.0) * F(981.0)) * m0);
else
    res.arias_rv = double(F(0.0) * m0);
end

if run.iaorins == 1, td_rv_mod = F(td_rv_mod_of(p, run)); else, td_rv_mod = F(1.0); end
res.td_rv_mod = double(td_rv_mod);
if td_rv_mod == ynull, res = ynull_result(res); return, end

% Cartwright and Longuet-Higgins
cl1 = smsim.sqrtf(F(2.0) * smsim.logf(anz));
cl2 = cl1 + F(0.5772) / cl1;
res.pk_rms_cl_1 = double(cl1); res.pk_rms_cl_2 = double(cl2);
if fast, [cl68, res.zup_used] = smsim.rv_cl68_fast(res.ane, res.xi, p.zup); else, [cl68, res.zup_used] = smsim.cl68_numrcl_int(res.ane, res.xi, p.zup); end
cl68 = F(cl68);
res.pk_rms_cl_eq68 = double(cl68);
res.pk_cl_eq68 = double(td_rv_mod * rms * cl68);
res.pk_cl_1 = double(td_rv_mod * rms * cl1);
res.pk_cl_2 = double(td_rv_mod * rms * cl2);

% Der Kiureghian and Asfura asymptotic factors
if run.iaorins == 1, dyp = deltay; else, dyp = smsim.fmax(deltay, F(run.damp)); end
res.deltay_prime = double(dyp);
anz_prime = anz_prime_of(dyp, anz);
res.anz_prime = double(anz_prime);
if anz_prime > 1.0
    dk1 = smsim.sqrtf(F(2.0) * smsim.logf(anz_prime));
    dk2 = dk1 + F(0.5772) / dk1;
    res.pk_rms_dk_1 = double(dk1); res.pk_rms_dk_2 = double(dk2);
    res.pk_dk_2 = double(td_rv_mod * rms * dk2);
else
    res.pk_rms_dk_1 = YNULL; res.pk_rms_dk_2 = YNULL; res.pk_dk_2 = YNULL;
end

% DK80 eq. 2 (the value gm_rv returns)
if fast, [res.na_dk80_eq2, pf] = smsim.rv_pf_fast(res.anz, res.deltay, p.eps_int); else, [res.na_dk80_eq2, pf] = smsim.pf_dk80eq2pdf(res.anz, res.deltay, p.eps_int); end
pf = F(pf);
res.pk_rms_dk80_eq2 = double(pf);
gm = td_rv_mod * (rms * pf);
res.pk_dk80_eq2 = double(gm);
res.gmsim = double(gm);

% Block switched off in Fortran by iflag = 0: dur4n = trms instead of durex in the number of extrema.
if ~dur4n_block
    res.ane_dur4n_trms = YNULL; res.anz_dur4n_trms = YNULL; res.anz_prime_dur4n_trms = YNULL;
    res.pk_rms_dk_1_dur4n_trms = YNULL; res.pk_rms_dk_2_dur4n_trms = YNULL; res.pk_dk_2_dur4n_trms = YNULL;
    res.zup_used_dur4n_trms = YNULL; res.pk_rms_cl_eq68_dur4n_trms = YNULL; res.pk_cl_eq68_dur4n_trms = YNULL;
    return
end
ane4 = F(2.0) * freq42 * trms;
anz4 = F(2.0) * freq20 * trms;
if ane4 <= 1.0, ane4 = F(1.002); end
if anz4 <= F(1.33), anz4 = F(1.33); end
res.ane_dur4n_trms = double(ane4); res.anz_dur4n_trms = double(anz4);
anz_prime4 = anz_prime_of(dyp, anz4);
res.anz_prime_dur4n_trms = double(anz_prime4);
dk1 = smsim.sqrtf(F(2.0) * smsim.logf(anz_prime4));
res.pk_rms_dk_1_dur4n_trms = double(dk1);
res.pk_rms_dk_2_dur4n_trms = double(dk1 + F(0.5772) / dk1);
res.pk_dk_2_dur4n_trms = double(rms * F(res.pk_rms_dk_2_dur4n_trms));
if fast, [cl68_4, res.zup_used_dur4n_trms] = smsim.rv_cl68_fast(res.ane_dur4n_trms, res.xi, p.zup); else, [cl68_4, res.zup_used_dur4n_trms] = smsim.cl68_numrcl_int(res.ane_dur4n_trms, res.xi, p.zup); end
cl68_4 = F(cl68_4);
res.pk_rms_cl_eq68_dur4n_trms = double(cl68_4);
res.pk_cl_eq68_dur4n_trms = double(rms * cl68_4);
end

function res = ynull_result(res)
res.pk_dk80_eq2 = double(single(-9.99));
res.gmsim = double(single(-9.99));
end

function ap = anz_prime_of(dyp, anz)
% Der Kiureghian and Asfura effective number of zero crossings (REAL arithmetic).
F = @single;
if dyp <= F(0.10)
    ap = smsim.fmax(F(2.1), F(2.0) * dyp * anz);
elseif dyp <= F(0.69)
    ap = (F(1.63) * smsim.powf(dyp, F(0.45)) - F(0.38)) * anz;
else
    ap = anz;
end
end

function [trms, res, ok] = trms_osc(p, run, res, perosc, common, fast)
% Duration for the rms of an oscillator (iaorins >= 2) for each osc_crrctn. ok is false on ynull.
F = @single;
YNULL = double(single(-9.99));   % REAL ynull
c = smsim.constants();
twopi = F(c.TWOPI);
fosc = F(run.fosc); damp = F(run.damp); durex = F(res.durex);
k = p.osc_crrctn;
ok = true;
res.avib_bj84 = double(F(1.0) / F(3.0));
res.avib_lp99 = double(F(res.deltay) * smsim.sqrtf(twopi));
tosc = F(1.0) / (twopi * damp * fosc);
if k == 0
    res.avib = 1.0;
    trms = double(durex);
elseif k == 1
    res.avib = res.avib_bj84;
    x = fosc * durex;
    rf = x * x * x;
    trms = double(durex + tosc * (rf / (rf + F(res.avib))));
elseif k == 2
    res.avib = res.avib_lp99;
    x = fosc * durex;
    rf = x * x;
    trms = double(durex + tosc * (rf / (rf + F(res.avib))));
elseif any(k == [3 4 5])
    res.avib = 1.0;
    per_dex = F(perosc) / durex;
    if k == 3, tabs = {p.bt12wna}; elseif k == 4, tabs = {p.bt12ena}; else, tabs = {p.bt12ena, p.bt12wna}; end
    factors = zeros(1, 0, 'single');
    for i = 1:numel(tabs)
        if fast
            d = drms_fast(double(per_dex), run.amag, run.rmod, double(damp), tabs{i}, YNULL, c.TWOPI);
        else
            d = smsim.rv_drms_dex_f(double(per_dex), run.amag, run.rmod, double(damp), tabs{i}, YNULL, c.TWOPI);
        end
        if d == YNULL, trms = []; ok = false; return, end
        factors(end + 1) = F(d); %#ok<AGROW>
    end
    if numel(factors) == 1, drms = factors(1); else, drms = F(0.5) * (factors(1) + factors(2)); end
    trms = double(durex * drms);
else
    % No branch in Fortran for any other value: avib and trms keep what the previous call left in COMMON.
    if isempty(common), res.avib = 0.0; trms = 0.0; else, res.avib = common.stale('avib'); trms = common.stale('trms'); end
end
end

function d = drms_fast(per_dex, amag, rmod, damp, bt, ynull, twopi)
% Drms/Dex in double precision (the fast path). The cell of the table, the four corner coefficients and the interpolation
% weights depend on the magnitude and distance only, so the periods of one run share them. Anything out of the ordinary
% (outside the table, an empty cell, a result that is not finite) goes to smsim.rv_drms_dex_f, which also prints its messages.
persistent cbt cm cr C t u
if isempty(cbt) || cm ~= amag || cr ~= rmod || ~isequal(cbt, bt)
    cbt = []; C = [];
    [ok, j, k, logr] = smsim.rv_bt12_cell(amag, rmod, bt, '');
    if ok && ~(bt.c(1, j, k) == 0.0 && bt.c(2, j, k) == 0.0)
        C = [bt.c(:, j, k), bt.c(:, j + 1, k), bt.c(:, j + 1, k + 1), bt.c(:, j, k + 1)];
        t = (amag - bt.m(j)) / (bt.m(j + 1) - bt.m(j));
        u = (double(logr) - bt.logr(k)) / (bt.logr(k + 1) - bt.logr(k));
        cbt = bt; cm = amag; cr = rmod;
    end
end
d = NaN;
if ~isempty(C) && per_dex > 0   % a negative period (an instrument code) gives complex powers: the REAL code gives NaN
    eta = per_dex;
    pw = eta .^ C(3, :);
    f = C(1, :) + C(2, :) .* (1.0 - pw) ./ (1.0 + pw);
    bt12osc = 1.0 + C(4, :) .* (1.0 / (twopi * damp)) .* (eta ./ (1.0 + C(5, :) .* eta .^ C(6, :))) .^ C(7, :);
    y = log10(f .* bt12osc);
    yi = (1.0 - t) * (1.0 - u) * y(1) + t * (1.0 - u) * y(2) + t * u * y(3) + (1.0 - t) * u * y(4);
    d = 10.0 ^ yi;
end
if ~isreal(d) || ~isfinite(d), d = smsim.rv_drms_dex_f(per_dex, amag, rmod, damp, bt, ynull, twopi); end
end

function t = td_rv_mod_of(p, run)
% TD/RV factor for PGA and PGV (iaorins 1, osc_crrctn 3 to 5), 1.0 otherwise.
F = @single;
YNULL = double(single(-9.99));   % REAL ynull
k = p.osc_crrctn;
if ~any(k == [3 4 5]) || run.idva == 0
    t = 1.0;
    return
end
if run.idva ~= 1 && run.idva ~= 2
    smsim.fstop(' ERROR: iaorins=1, but idva != 0, 1, or 2; QUIT!');
end
wna = p.bt12wna; ena = p.bt12ena;
if k == 3
    t = smsim.rv_bt12_td_rv(run.amag, run.rmod, pick(wna, run.idva), wna, YNULL);
elseif k == 4
    t = smsim.rv_bt12_td_rv(run.amag, run.rmod, pick(ena, run.idva), ena, YNULL);
else
    w = smsim.rv_bt12_td_rv(run.amag, run.rmod, pick(wna, run.idva), wna, YNULL);
    e = smsim.rv_bt12_td_rv(run.amag, run.rmod, pick(ena, run.idva), ena, YNULL);
    t = double(F(0.5) * (F(e) + F(w)));   % as in Fortran, only a both-ynull average is caught
end
end

function tab = pick(bt, idva)
if idva == 1, tab = bt.td_rv_pgv; else, tab = bt.td_rv_pga; end
end
