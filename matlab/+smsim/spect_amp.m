function a = spect_amp(f, run, spinsf_branch)
%SPECT_AMP  Fourier spectral amplitude at f (Hz, scalar or array). Ports spect_amp.
%   a = h * (2*pi*f)^idva * freq_indep_factor * buttrlcf * high_cut_filter * spect_shape * crustal_amp_factor *
%       dimin * gsprd_freq, with h the instrument or oscillator response. run is the struct of smsim.setup_run.
%   spinsf_branch true enables iaorins = 5, the WWSSN-SP branch that is commented out in Fortran.
%   The value is the single (REAL) result of the Fortran operations in their order, with the C-runtime powf, expf
%   and so on (smsim.Spect32), returned as double with the size of f. A run with an option that stops the Fortran
%   program (numsource, itype_hcfilt or i_gsprd_option out of range) takes the double code, which raises the stop.
%   The units of the result for idva = 0, 1, 2 are the Fourier amplitude of displacement (cm-s), velocity (cm) or
%   acceleration (cm/s) in SMSIM's units (f in Hz, distances in km, moment in dyne-cm).
if nargin < 3, spinsf_branch = false; end
if ~spinsf_branch && smsim.Spect32.supported(run)
    S = smsim.Spect32(run);
    if isscalar(f)
        a = double(S.eval(f));
    else
        a = double(S.vec(f));
    end
else
    a = spect_amp64(f, run, spinsf_branch);
end
end

function out = spect_amp64(f, run, spinsf_branch)
% spect_amp in double (rounded to single only where overflow, underflow or NaN decide the result).
c = smsim.constants();
f = double(f);
cc = smsim.components(f, run);
r32 = @single;
[h, idva] = smsim.instrument_response(f, run.iaorins, run.idva, run.fosc, run.damp, spinsf_branch);
tiny = double(realmin('single'));
d32 = r32(run.gs.freq_indep_factor) * ones(size(f), 'single');
denorm = false(size(f));
keys = {'buttrlcf', 'high_cut_filter', 'spect_shape', 'crustal_amp_factor', 'dimin'};
for k = 1:numel(keys)
    d32 = d32 .* r32(cc.(keys{k}));
    denorm = denorm | (abs(double(d32)) < tiny & d32 ~= 0);
end
if run.params.i_gsprd_option > 0 && run.params.i_gsprd_option < 6
    d32 = r32(cc.gsprd_freq) .* d32;
    denorm = denorm | (abs(double(d32)) < tiny & d32 ~= 0);
end
out32 = r32(h) .* r32((double(r32(c.TWOPI) * r32(f))) .^ double(idva)) .* d32;
denorm = denorm | (abs(double(out32)) < tiny & out32 ~= 0);
disp_ = run.gs.freq_indep_factor * cc.buttrlcf .* cc.high_cut_filter .* cc.spect_shape .* cc.crustal_amp_factor ...
    .* cc.dimin .* cc.gsprd_freq;
out64 = h .* (c.TWOPI * f) .^ double(idva) .* disp_;
out = smsim.choose32(out32, out64, denorm);
end
