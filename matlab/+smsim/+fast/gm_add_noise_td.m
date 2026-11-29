function [res, run] = gm_add_noise_td(p, run, grid, rng, per, damp, iseed2, acc_noise_white, freq_acc_noise_spike, ...
        acc_noise_spike, save_fas, nfreq_fas, nacc_save, itype_mean, t4mean_strt_in, t4mean_stop_in, spec_mean, ...
        flc, nslope_lc, fhc, nslope_hc, icaus, taper_beginning, taper_end, psvcalc, nsims)
%GM_ADD_NOISE_TD  Fast smsim.gm_add_noise_td: the series come from smsim.fast.TdSim, the noise of ran1(iseed2) in bulk, the
%   response spectra from smsim.fast.peak_psv and the Fourier spectrum from fft. Port of smsim.fast.addnoise (Python).
%   [res, run] = smsim.fast.gm_add_noise_td(p, run, grid, rng, per, damp, iseed2, acc_noise_white, freq_acc_noise_spike,
%   acc_noise_spike, save_fas, nfreq_fas, nacc_save, itype_mean, t4mean_strt_in, t4mean_stop_in, spec_mean, flc, nslope_lc,
%   fhc, nslope_hc, icaus, taper_beginning, taper_end, psvcalc, nsims) has the arguments and the result of
%   smsim.gm_add_noise_td (see there for the steps). What changes:
%   * the series of acc_ts come from smsim.fast.TdSim (fft, the random numbers of smsim.fast.GaussStream, which gives the
%     sequence of smsim.Rng), one series per simulation, then converted to single as in the exact code.
%   * the noise of ran1(iseed2) is drawn in bulk from the same generator object. Fortran has one shuffle table for both
%     seeds, so the generator keeps one table and the seed of the noise is swapped in and out around its draws.
%   * the response spectra use smsim.fast.peak_psv and the Fourier spectrum uses fft.
%   * the filters, the pads and the Wood-Anderson and WWSSN-SP responses are the exact routines.
%   An Rng that was already used (rng.iy or rng.iset not 0) is passed to smsim.gm_add_noise_td. rng supplies the seed only.
if nargin < 25 || isempty(psvcalc), psvcalc = 'N'; end
if nargin < 26 || isempty(nsims), nsims = p.nsims; end
if rng.iy ~= 0 || rng.iset ~= 0
    [res, run] = smsim.gm_add_noise_td(p, run, grid, rng, per, damp, iseed2, acc_noise_white, freq_acc_noise_spike, ...
        acc_noise_spike, save_fas, nfreq_fas, nacc_save, itype_mean, t4mean_strt_in, t4mean_stop_in, spec_mean, ...
        flc, nslope_lc, fhc, nslope_hc, icaus, taper_beginning, taper_end, psvcalc, nsims);
    return
end
per = single(per(:));
nper = numel(per);
npw2 = grid.npw2;
dt = single(run.params.dt);
c = smsim.constants();
PI32 = single(c.PI); TWOPI32 = single(c.TWOPI);
[nslope_lc, nslope_hc, nroll_lc, nroll_hc, d4notch, npad] = noise_pads(run.params, flc, fhc, nslope_lc, nslope_hc, icaus);
npad4alloc = npad;
nlz = floor(npad / 2); ntz = floor(npad / 2); %#ok<NASGU>
npts4alloc = npw2 + 2 * npad4alloc + 2;
do_filter = flc > 0 || fhc > 0;
instrument = per(1) == -3 || per(1) == -2;
ftype = filter_type(flc, fhc);
pga4 = zeros(nsims, 1, 'single'); pgv4 = pga4; pgd4 = pga4; asq4 = pga4; d75 = pga4;
psv4 = zeros(nsims, nper, 'single');
fas_sim = zeros(nfreq_fas, 1, 'single');
freq_fas_sim = zeros(nfreq_fas, 1, 'single');
acc_save = zeros(npw2, 1, 'single'); vel_save = acc_save; dis_save = acc_save;
stream = smsim.fast.GaussStream(rng.idum);
sim = smsim.fast.TdSim(p, run, grid, stream);
idum2 = double(iseed2);
sps = single(1) / dt;
tend = single(npw2 - 1) * dt;
npts_out = npw2;
n4mnmax = 0; yout = [];
want_fas = ~isempty(save_fas) && save_fas(1) == 'Y';
for isim = 1:nsims
    acc_temp = single(sim.batch(1));
    % step 2: noise
    if acc_noise_white > 0
        [u, idum2] = uniform_seed2(stream, npw2, idum2);
        acc_temp = acc_temp + single(acc_noise_white) * (single(2) * u - single(1));
    end
    for j = 1:numel(acc_noise_spike)
        if acc_noise_spike(j) > 0
            [v, idum2] = uniform_seed2(stream, 1, idum2);
            rphase = PI32 * (single(2) * v - single(1));
            i = single((0:npw2 - 1).');
            arg = TWOPI32 * single(freq_acc_noise_spike(j)) * i * dt + rphase;
            acc_temp = acc_temp + single(acc_noise_spike(j)) * smsim.sinf(arg);
        end
    end
    acc = zeros(max(npts4alloc, npw2) + 2 * npad + 2, 1, 'single');
    % step 3: mean
    t4mean_strt = single(t4mean_strt_in); t4mean_stop = single(t4mean_stop_in);
    if itype_mean == 0
        avg_all = single(0);
    elseif itype_mean == -1
        avg_all = single(spec_mean);
    elseif itype_mean == 1
        if t4mean_strt < 0, t4mean_strt = single(0); end
        if t4mean_stop > tend, t4mean_stop = tend; end
        n1 = floor(double(sps * t4mean_strt + single(1.1)) + 0.5);
        n2 = floor(double(sps * t4mean_stop + single(1.1)) + 0.5);
        n4 = n2 - n1 + 1;
        avg_dp = sum_seq(double(acc_temp(n1:n2)));
        avg_all = single(avg_dp / double(n4));
    else
        smsim.fstop(['  Should not be here, ' '         improper value of itype_mean.  itype_mean = ' smsim.i_(2, itype_mean) ' QUITTING!!']);
    end
    acc(1:npw2) = acc_temp - avg_all;
    % step 4: pads for an acausal filter
    if do_filter && icaus == 0
        nlz = floor(npad / 2); ntz = floor(npad / 2);
        [acc, npts_out] = smsim.smcpadf(acc, npw2, sps, nlz, ntz, true, taper_beginning, taper_end, ...
            true, false, true, true, true, true);
    else
        nlz = 0; ntz = 0;
        npts_out = npw2;
    end
    % step 5: filter
    if do_filter
        acc = smsim.filter(acc, npts_out, dt, flc, nroll_lc, icaus, fhc, nroll_hc, icaus, icaus, d4notch, ftype);
    end
    % step 6: measures
    [~, vel, dis] = smsim.acc2vd(acc(1:npts_out), dt, false, 0, 0);
    if isim == nacc_save
        acc_save = acc(nlz + 1:nlz + npw2);
        vel_save = vel(nlz + 1:nlz + npw2);
        dis_save = dis(nlz + 1:nlz + npw2);
    end
    [lo, hi] = smsim.mnmax(acc(1:npts_out)); pga4(isim) = smsim.fmax(abs(lo), abs(hi));
    [lo, hi] = smsim.mnmax(vel); pgv4(isim) = smsim.fmax(abs(lo), abs(hi));
    [lo, hi] = smsim.mnmax(dis); pgd4(isim) = smsim.fmax(abs(lo), abs(hi));
    asq = smsim.accsqint(acc(1:npts_out), dt, false);
    amax_sq = asq(npts_out);
    asq4(isim) = amax_sq;
    j05 = smsim.locate(asq, single(0.05) * amax_sq);
    j75 = smsim.locate(asq, single(0.75) * amax_sq);
    d75(isim) = single(j75 - j05) * dt;
    if instrument
        if per(1) == -3, instr = 'WWSSN-SP'; else, instr = 'WA'; end
        [yout, nout] = smsim.acc2seismo_response(acc, npts_out, dt, instr, 0, 0, 'Y');
        n4mnmax = min(nout, npts_out);
        [lo, hi] = smsim.mnmax(yout(1:n4mnmax));
        psv4(isim, 1) = smsim.fmax(abs(lo), abs(hi));
        psvcalc = 'Y';
        if isim == nacc_save
            vel_save = zeros(npw2, 1, 'single');
            m = min(nout, npw2);
            vel_save(1:m) = yout(1:m);
        end
    elseif per(1) > 0
        psvcalc = 'Y';
        psv4(isim, :) = single(smsim.fast.peak_psv(double(acc(1:npts_out)), double(dt), double(per), double(single(damp))));
    end
    % step 8: Fourier spectrum
    if want_fas
        npw2_fas = smsim.get_npw2(npts_out, +1.0);
        work = zeros(npw2_fas, 1, 'single');
        if instrument
            work(1:n4mnmax) = yout(1:n4mnmax);
        else
            work(1:npts_out) = acc(1:npts_out);
        end
        spec = fft(double(work));   % |fork| = |fft| / sqrt(n): the factor dt sqrt(n) leaves dt |fft|
        df = single(1) / (single(npw2) * dt);
        i = (0:nfreq_fas - 1).';
        freq_fas_sim = single(i) * df;
        i_fas = 1 + i * floor(npw2_fas / npw2);
        amp = single(double(dt) * abs(spec(i_fas)));
        fas_sim = fas_sim + amp .* amp;
    end
end
if want_fas
    fas_sim = sqrt(fas_sim / single(nsims));
end
names = {'pga', 'pgv', 'pgd', 'asq', 'd75'};
arr = {pga4, pgv4, pgd4, asq4, d75};
ar = struct(); gm = struct();
for k = 1:numel(names)
    [ar.(names{k}), ar.([names{k} '_s'])] = smsim.avg_std(arr{k}, 1);
    [gm.(names{k}), gm.([names{k} '_s'])] = smsim.avg_std(arr{k}, 2);
end
psvsim = zeros(nper, 1, 'single'); psvsim_std = psvsim; psvsimgm = psvsim; psvsimgm_std = psvsim;
if any(psvcalc == 'yY')
    for i = 1:nper
        [psvsim(i), psvsim_std(i)] = smsim.avg_std(psv4(:, i), 1);
        [psvsimgm(i), psvsimgm_std(i)] = smsim.avg_std(psv4(:, i), 2);
    end
end
arias_fctr = PI32 / (single(2) * single(981));   % g = 981 cm/s^2
res = struct('psvsim', psvsim, 'psvsim_std', psvsim_std, 'psvsimgm', psvsimgm, 'psvsimgm_std', psvsimgm_std, ...
    'pgasim', ar.pga, 'pgasim_std', ar.pga_s, 'pgvsim', ar.pgv, 'pgvsim_std', ar.pgv_s, ...
    'pgdsim', ar.pgd, 'pgdsim_std', ar.pgd_s, ...
    'arias', double(arias_fctr * single(ar.asq)), 'arias_std', double(arias_fctr * single(ar.asq_s)), ...
    'pgasimgm', gm.pga, 'pgasimgm_std', gm.pga_s, 'pgvsimgm', gm.pgv, 'pgvsimgm_std', gm.pgv_s, ...
    'pgdsimgm', gm.pgd, 'pgdsimgm_std', gm.pgd_s, ...
    'ariasgm', double(arias_fctr * single(gm.asq)), 'ariasgm_std', double(arias_fctr * single(gm.asq_s)), ...
    'dur_75_05', ar.d75, 'dur_75_05gm', gm.d75, 'acc_save', acc_save, 'vel_save', vel_save, 'dis_save', dis_save, ...
    'freq_fas_sim', freq_fas_sim, 'fas_sim', fas_sim, 'psvcalc', psvcalc, 'npad', npad, 'nlz', nlz, 'npts_out', npts_out);
run = sim.run;
end

function [u, idum2] = uniform_seed2(stream, n, idum2)
% one shuffle table, two seeds: swap the seed around the draws
idum1 = stream.idum;
stream.idum = idum2;
u = stream.uniform(n);
idum2 = stream.idum;
stream.idum = idum1;
end

function s = sum_seq(v)
s = 0;
for k = 1:numel(v), s = s + v(k); end
end

function t = filter_type(flc, fhc)
if flc == fhc && flc ~= 0
    t = 'NOTCH';
elseif flc ~= 0 && fhc ~= 0
    t = 'BAND';
elseif flc ~= 0
    t = 'LC';
else
    t = 'HC';
end
end

function [nslope_lc, nslope_hc, nroll_lc, nroll_hc, d4notch, npad] = noise_pads(p, flc, fhc, nslope_lc, nslope_hc, icaus)
% Filter orders and pad length as at the top of gm_add_noise_td.
d4notch = single(0);
nroll_lc = 0; nroll_hc = 0;
if flc > 0 || fhc > 0
    if flc == fhc && flc ~= 0
        d4notch = single(nslope_lc) * smsim.powf(single(10), single(-abs(double(nslope_hc))));
    elseif icaus == 0
        nslope_lc = max(nslope_lc, 4); nslope_hc = max(nslope_hc, 4);
        nslope_lc = 4 * double(fix(single(nslope_lc) / single(4)));
        nslope_hc = 4 * double(fix(single(nslope_hc) / single(4)));
        nroll_lc = fix(nslope_lc / 4); nroll_hc = fix(nslope_hc / 4);
    else
        nslope_lc = max(nslope_lc, 2); nslope_hc = max(nslope_hc, 2);
        nslope_lc = 2 * double(fix(single(nslope_lc) / single(2)));
        nslope_hc = 2 * double(fix(single(nslope_hc) / single(2)));
        nroll_lc = fix(nslope_lc / 2); nroll_hc = fix(nslope_hc / 2);
    end
end
dt = single(p.dt);
pi32 = smsim.f32_pi();
if flc == 0 && fhc == 0
    npad = 0;
elseif flc == fhc && flc ~= 0
    if icaus == 1, npad = 0; else, npad = smsim.ifix(single(3) * pi32 / d4notch); end
else
    nroll_bp = max(nroll_lc, nroll_hc);
    if icaus == 1
        npad = 0;
    elseif flc == 0
        npad = smsim.ifix(single(3) * single(nroll_hc) / (single(fhc) * dt));
    elseif fhc == 0
        npad = smsim.ifix(single(3) * single(nroll_lc) / (single(flc) * dt));
    else
        npad1 = smsim.ifix(single(3) * single(nroll_lc) / (single(flc) * dt));
        npad2 = smsim.ifix(single(6) * single(nroll_bp) / ((single(fhc) - single(flc)) * dt));
        npad = max(npad1, npad2);
    end
end
end
