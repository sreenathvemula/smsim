function [seism, hij, c4taper, fc4taper] = computestochasticwave(p, rng, npadl, subfault_moment, subfault_distance, f0main, f0, dur_sub, iflagscalefactor, ifftsub, spectra, stages)
%COMPUTESTOCHASTICWAVE  (fast, double precision) Accelerogram (cm/s^2, single column, ifftsub samples) of one subfault. Ports computeStochasticWave.
%    Windowed Gaussian noise (placed after npadl zeros) is transformed, normalised to unit mean-square amplitude,
%    multiplied by the subfault source spectrum and transformed back. Returns seism, hij (the scaling factor) and the
%    taper constants c4taper and fc4taper that Fortran leaves in COMMON for sourceSpectra.
%    p: struct with the COMMON values named as in Fortran (the struct of exsim.read_params): rho, beta, prtitn, rtp, fs, fmax,
%       akappa, taper, iwind, totalMoment, nsubs, dt, pi.
%    rng: smsim.Rng holding iseed and the generator state.
%    spectra: function handle spectra(f, subfault_distance, const, scaling_factor, subfault_moment, f0, c4taper,
%       fc4taper) returning the single array of sourceSpectra at the frequency array f.
%    stages: optional exsim.Stages that receives noise (windowed noise, ifftsub samples), spectrum (complex, after the
%       first transform), scaled (the scaled spectrum), avamp and amp.
F = @double;
if nargin < 12, stages = []; end
one = F(1);
dt = F(p.dt);
pi_ = F(p.pi);
n = double(ifftsub);
tmax = F(n) * dt;
df = one / tmax;
const = exsim.fast.source_const(p);
nnyq = floor(n / 2) + 1;

dur_sub = F(dur_sub);
if dur_sub < 0
    smsim.fstop(smsim.ld_line('STOPPING!!! Negative duration. Check duration model'));
end
ndur = smsim.ifix(single(dur_sub) / single(p.dt));   % sample counts follow the single arithmetic of Fortran
ntaper = smsim.ifix(single(p.taper) * single(ndur));
nstop = smsim.wrap32(ndur + ntaper + ntaper);
if nstop > n
    smsim.fstop({smsim.ld_line('PROGRAM STOPS: subsource duration too long.'), ...
        smsim.ld_line('Options to fix the problem:'), ...
        smsim.ld_line('1) Increase iFFTsub or dt, or'), ...
        smsim.ld_line('2) Reduce distance to observation point, or'), ...
        smsim.ld_line('3) Change parameters of duration model')});
end

s = complex(zeros(n, 1, 'double'));
ii = (1:max(nstop, 0))';
if p.iwind == 0
    wnd = exsim.fast.window(ii, 1, nstop, ntaper);
elseif p.iwind == 1
    wnd = exsim.fast.wind2(ii, 1, nstop, ntaper, dur_sub, 0.2, 0.2);
else
    smsim.fstop(smsim.ld_line('STOPPING: invalid value of iwind (= ', int32(p.iwind), ')'));
end
if nstop > 0
    noise = double(rng.gasdev_array(nstop));
    s(npadl + 1:npadl + nstop) = F(wnd .* noise);
end
if ~isempty(stages), stages.add('noise', real(s)); end
s = exsim.fast.fork_fast(s, -1);
if ~isempty(stages), stages.add('spectrum', s); end

nsubs = F(p.nsubs);
total_moment = F(p.totalMoment);
average_moment = total_moment / nsubs;
f = F((0:nnyq - 1)') * df;
if iflagscalefactor == 3
    q = F(f0main) / F(f0);
    scaling = exsim.fast.sq(nsubs) * (q * q);
else
    if iflagscalefactor ~= 1 && iflagscalefactor ~= 2
        smsim.fstop({smsim.ld_line(' ERROR, iflagscalefactor = ', int32(iflagscalefactor)), ...
            smsim.ld_line('; not a legal value; QUITTING!!!')});
    end
    highc = exsim.fast.high_cut(f, p.akappa, p.fmax, pi_);
    two_pi_f = F(2) * pi_ * f;
    shape1 = one ./ (one + exsim.fast.pw(f / F(f0main), F(2)));   % **2. is powf
    shape2 = one ./ (one + exsim.fast.pw(f / F(f0), F(2)));
    if iflagscalefactor == 1
        s1 = const * total_moment * two_pi_f .* shape1 .* highc;
        s2 = const * average_moment * two_pi_f .* shape2 .* highc;
    else
        s1 = const * total_moment * exsim.fast.pw(two_pi_f, F(2)) .* shape1 .* highc;
        s2 = const * average_moment * exsim.fast.pw(two_pi_f, F(2)) .* shape2 .* highc;
    end
    c1 = cumsum(s1 .* s1 / nsubs);
    c2 = cumsum(s2 .* s2);
    sum1 = c1(end); sum2 = c2(end);
    scaling = exsim.fast.sq(F(sum1 / sum2));
end
c4taper = exsim.fast.sq(nsubs) / scaling;
fc4taper = F(f0) / exsim.fast.sq(c4taper);

avamp = exsim.fast.sq(exsim.fast.avg(nnyq, s));
amp = spectra(f, subfault_distance, const, scaling, subfault_moment, f0, c4taper, fc4taper);
amp = F(amp(:));
half = (amp .* real(s(1:nnyq))) / avamp;
halfi = (amp .* imag(s(1:nnyq))) / avamp;
s2 = complex(zeros(n, 1, 'double'));
s2(1:nnyq) = complex(half, halfi);
% s(n + 2 - i) = conjg(s(i)) for i = 2 ... nnyq; the Nyquist bin maps onto itself
if nnyq >= 2
    k = (1:nnyq - 1)';
    s2(n - k + 1) = conj(s2(k + 1));
end
s2(nnyq) = complex(real(s2(nnyq)), F(0));
if ~isempty(stages)
    stages.add('scaled', s2);
    stages.add('avamp', avamp);
    stages.add('amp', amp);
end
s2 = exsim.fast.fork_fast(s2, +1);
afact = exsim.fast.sq(F(n)) / tmax;
seism = F(afact * real(s2));
hij = F(scaling);
end
