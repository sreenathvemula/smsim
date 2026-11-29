function out = source_spectra(f, subfault_distance, const, scaling_factor, a_moment, corner_f, p, gsprd, c4taper, fc4taper)
%SOURCE_SPECTRA  Acceleration Fourier amplitude of a subfault at f (Hz, single array) and distance subfault_distance (km), single. Ports sourceSpectra.
%   The omega-squared spectrum with the low-frequency taper, spreading, anelastic attenuation, kappa or fmax diminution,
%   crustal and site amplification and the low-cut filter. p is the parameter struct (the values that Fortran keeps in
%   COMMON: twopi, pi, the Q parameters, akappa, fmax, nslope, flocut, c_q and the amplification tables). gsprd is the
%   setup of exsim.gsprd_f_params(p). c4taper and fc4taper (set by computeStochasticWave in COMMON) default to
%   p.c4taper and p.fc4taper. The operations follow the Fortran order in single precision.
F = @single;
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
sf_hf_taper = sf * c4 * (one + smsim.powf(f / f0, two)) ./ (one + smsim.powf(f / fc4, two));
sa = const * am0 * sf_hf_taper .* smsim.powf(w, two) .* (one ./ (one + smsim.powf(f / f0, two)));
q = exsim.q_func_params(f, p);
gamma = w ./ (two * q * c_q);
gamma(f == 0) = F(0);
anelas = smsim.expf(-gamma * dist);
highc = exsim.high_cut(f, akappa, fmax, pi_);
ga = exsim.gsprd(gsprd, dist);
am1 = exsim.amplf(f, p.freq_crustal_amps, p.amp_crustal_amps, p.n_crustal_amps);
am2 = exsim.amplf(f, p.freq_site_amps, p.amp_site_amps, p.n_site_amps);
norder = fix(p.nslope / 2);   % integer division; nslope must be a power of 2
out = sa * ga .* highc .* anelas .* am1 .* am2 .* exsim.buttrlcf(f, p.flocut, norder);
out = F(out);
end
