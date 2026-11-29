function [acc, run, stages] = acc_ts(p, run, grid, rng)
%ACC_TS  One simulated acceleration time series (cm/s^2, single column of npw2 samples). Ports acc_ts.
%   [acc, run, stages] = smsim.acc_ts(p, run, grid, rng). run is the struct of smsim.setup_run for the M and R, grid
%   that of smsim.get_npts_for_td_calcs, rng the smsim.Rng that all simulations of one run share (its state carries
%   over between calls as iseed does in Fortran). The Params used are run.params (p is accepted for the Fortran-like
%   call and equals run.params when run comes from setup_run). acc_ts calls const_am0_gsprd for every series, and
%   spect_amp leaves a changed r_ref (gsprd option 2) in COMMON: the returned run holds that change in run.params, so
%   a loop must pass the returned run to the next call (and a driver that reuses the Params takes run.params).
%   stages (optional third output) is a struct with the intermediate arrays: noise (samples nstart to nstop), windowed
%   (the whole work array), fft (packed spectrum), spect (target amplitudes at bins 1 ... npw2/2 - 1, then Nyquist),
%   sqrt_avgsqamp, scaled (packed spectrum after shaping).
%   Method: unit Gaussian noise from sample nstart to nstop is windowed (box with cosine tapers or exponential),
%   transformed with realft, divided by the square root of its mean squared amplitude, multiplied by spect_amp and
%   transformed back. The factor 2 df is the realft inverse normalisation (2/N) times N dt, with df = 1/(N dt).
p = run.params;
gs = smsim.const_am0_gsprd(p, run.scale.am0, run.amag, run.rmod, run.rrup);
run.iaorins = 1; run.idva = 2; run.gs = gs;
npw2 = grid.npw2; nstart = grid.nstart; nstop = grid.nstop;
dt = single(p.dt);
work = zeros(npw2, 1, 'single');
n = nstop - nstart + 1;
noise = smsim.white_noise(rng, n, p.iran_type);
work(nstart:nstop) = noise;   % rmean = 0: the mean of the noise is not removed
want_stages = nargout > 2;
stages = struct();
if want_stages, stages.noise = noise; end
if p.indxwind == 0
    i = (nstart:nstop).';
    work(nstart:nstop) = smsim.wind_box(i, nstart, nstop, grid.ntaper) .* work(nstart:nstop);
else
    t = single((0:n - 1).') * dt;
    work(nstart:nstop) = smsim.wind_exp(t, grid.te, p.eps_w, p.eta_w) .* work(nstart:nstop);
end
if want_stages, stages.windowed = work; end
work = smsim.realft(work, +1);
if want_stages, stages.fft = work; end
sqrt_avgsqamp = sqrt(smsim.avgsq_realft(work));
df = single(1) / (single(npw2) * dt);
k = (1:npw2 / 2 - 1).';   % Fortran i = 2 ... npw2/2, f = (i - 1) df
f = single(k) * df;
amp = single(smsim.spect_amp(double(f), run));
sfact = amp ./ sqrt_avgsqamp;
fnyq = single(1) / (single(2) * dt);
spect_nyq = single(smsim.spect_amp(double(fnyq), run));
if want_stages
    stages.spect = [amp; spect_nyq];
    stages.sqrt_avgsqamp = sqrt_avgsqamp;
end
work(2 * k + 1) = sfact .* work(2 * k + 1);
work(2 * k + 2) = sfact .* work(2 * k + 2);
work(1) = single(0);   % fine for acceleration, not for displacement
work(2) = spect_nyq * work(2) / sqrt_avgsqamp;
if want_stages, stages.scaled = work; end
work = smsim.realft(work, -1);
afact = single(2) * df;
run = smsim.gsprd_freq_side_effects(run);
acc = single(afact * work);
end
