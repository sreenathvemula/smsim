function fa = computefaccn(total_wave, npts, dt, nfreq, freq)
%COMPUTEFACCN  (fast, double precision) Fourier amplitude spectrum (cm/s) of total_wave(1:npts) sampled at freq(1:nfreq), single column. Ports computeFACCN.
%    The spectrum dt sqrt(npts) |fork(x)| is formed for bins 1 ... npts/2+1 (the Nyquist bin set to 0) and passed to
%    exsim.sample. Bins above the Nyquist keep the time-series values, as in Fortran, where the work array spectrum
%    starts as a copy of totalWave. total_wave is not changed.
dt = double(dt);
spectrum = double(total_wave(1:npts));
spectrum = spectrum(:);
cf = exsim.fast.fork_fast(exsim.fast.makeitcomplex(spectrum, npts), -1);
ncall = floor(npts / 2) + 1;
df = single(1) / (single(dt) * single(npts));   % the bin spacing follows the single arithmetic of Fortran
cf(ncall) = 0;
spectrum(1:ncall) = (dt * exsim.fast.sq(double(npts))) * exsim.fast.cabs(cf(1:ncall));
fa = exsim.fast.sample(spectrum, ncall, df, nfreq, freq);
end
