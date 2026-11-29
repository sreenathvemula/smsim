function out = buttrlcf(f, fcut, norder)
%BUTTRLCF  Low-cut filter response 1/(1 + (fcut/f)^(2*norder)); 1 if fcut = 0, 0 at f = 0. Ports buttrlcf.
%   The filter mimics a two-pass zero-phase Butterworth filter, so the response is 1/2 at fcut. f scalar or array
%   (Hz), double, with the REAL range limits. The REAL-exact value used inside spect_amp is smsim.Spect32.
f = double(f);
if fcut == 0.0
    out = ones(size(f));
    return
end
out = 1.0 ./ (1.0 + smsim.real_range_vec(rpow(fcut ./ f, 2.0 * norder)));
out(f == 0.0) = 0.0;
end
