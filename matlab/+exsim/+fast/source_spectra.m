function out = source_spectra(f, subfault_distance, const, scaling_factor, a_moment, corner_f, p, gsprd, c4taper, fc4taper)
%SOURCE_SPECTRA  (fast, double precision) Acceleration Fourier amplitude of a subfault at f (Hz, single array) and distance subfault_distance (km), single. Ports sourceSpectra.
%    The omega-squared spectrum with the low-frequency taper, spreading, anelastic attenuation, kappa or fmax diminution,
%    crustal and site amplification and the low-cut filter. p is the parameter struct (the values that Fortran keeps in
%    COMMON: twopi, pi, the Q parameters, akappa, fmax, nslope, flocut, c_q and the amplification tables). gsprd is the
%    setup of exsim.gsprd_f_params(p). c4taper and fc4taper (set by computeStochasticWave in COMMON) default to
%    p.c4taper and p.fc4taper. The operations follow the Fortran order in single precision.
F = @double;
one = F(1); two = F(2);
f = F(f);
dist = F(subfault_distance);
const = F(const); sf = F(scaling_factor); am0 = F(a_moment); f0 = F(corner_f);
if nargin < 9 || isempty(c4taper), c4 = F(p.c4taper); else, c4 = F(c4taper); end
if nargin < 10 || isempty(fc4taper), fc4 = F(p.fc4taper); else, fc4 = F(fc4taper); end
twopi = F(p.twopi);
pi_ = F(p.pi);
akappa = F(p.akappa); fmax = F(p.fmax);
c_q = F(p.c_q);
w = twopi * f;
sf_hf_taper = sf * c4 * (one + exsim.fast.pw(f / f0, two)) ./ (one + exsim.fast.pw(f / fc4, two));
sa = const * am0 * sf_hf_taper .* exsim.fast.pw(w, two) .* (one ./ (one + exsim.fast.pw(f / f0, two)));
q = exsim.fast.q_func_params(f, p);
gamma = w ./ (two * q * c_q);
gamma(f == 0) = F(0);
anelas = exp(-gamma * dist);
highc = exsim.fast.high_cut(f, akappa, fmax, pi_);
ga = double(exsim.gsprd(gsprd, dist));
am1 = exsim.fast.amplf(f, p.freq_crustal_amps, p.amp_crustal_amps, p.n_crustal_amps);
am2 = exsim.fast.amplf(f, p.freq_site_amps, p.amp_site_amps, p.n_site_amps);
norder = fix(p.nslope / 2);   % integer division; nslope must be a power of 2
out = sa * ga .* highc .* anelas .* am1 .* am2 .* exsim.fast.buttrlcf(f, p.flocut, norder);
out = F(out);
end
