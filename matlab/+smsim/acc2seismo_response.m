function [yout, nout] = acc2seismo_response(acc, nacc, dt, instr_type, taper_beginning, taper_end, strip_pads)
%ACC2SEISMO_RESPONSE  Seismometer response to the acceleration acc(1:nacc). Ports acc2seismo_response.
%   [yout, nout] = smsim.acc2seismo_response(acc, nacc, dt, instr_type, taper_beginning, taper_end, strip_pads).
%   instr_type is WA, WWSSN-SP, USGS-SP or PIDC-SP (any case). The response is applied in the frequency domain (poles
%   and zeros, gain normalised at fgain) after zero padding to a power of two npw2 with tapers of taper_beginning and
%   taper_end seconds. strip_pads 'Y' returns the nacc samples of the unpadded span (nout = nacc), 'N' the whole npw2
%   samples. yout is the single column of nout samples. The input is acceleration (idva = 2 in
%   poles_zeros_response). PIDC-SP has its phase set to zero. The response is evaluated in double (vectorised) and
%   rounded to single before it multiplies the spectrum; Fortran uses single complex arithmetic, so results agree to
%   about 1e-6 of the response peak, not bit for bit.
instr_type = upper(strtrim(instr_type));
[gain, fgain, nz, ~, sp] = smsim.poles_zeros_values(instr_type);
[ampnorm, ~] = smsim.poles_zeros_response(double(fgain), 1.0, nz, sp, 2);
gainfactor = single(gain) / single(ampnorm);
acc = single(acc(:));
yout = acc(1:nacc);
npw2 = smsim.get_npw2(nacc, +1.0);
sps = single(1) / single(dt);
df_fft = sps / single(npw2);
npw2d2 = npw2 / 2;
nzpad = npw2 - nacc;
nlz = floor(nzpad / 2);
ntz = nzpad - nlz;
[yout, nout] = smsim.smcpadf(yout, nacc, sps, nlz, ntz, true, taper_beginning, taper_end, ...
    false, false, false, false, false, false);
if nout ~= npw2
    error('smsim:acc2seismo_response:nout', 'nout = %d /= npw2 = %d', nout, npw2);
end
cx = complex(yout(1:npw2), zeros(npw2, 1, 'single'));
cx = smsim.fork(cx, -1.0);
j = (0:npw2d2 - 1).';
f = single(j) * df_fft;
[amp, phase] = smsim.poles_zeros_response(double(f), double(gainfactor), nz, sp, 2);
if strcmp(instr_type, 'PIDC-SP'), phase = zeros(size(phase), 'single'); end
rr = single(amp .* cos(phase));
ri = single(amp .* sin(phase));
cr = real(cx(1:npw2d2)); ci = imag(cx(1:npw2d2));
cx(1:npw2d2) = complex(rr .* cr - ri .* ci, rr .* ci + ri .* cr);
cx(npw2d2 + 1) = 0;
jj = (1:npw2d2 - 1).';
cx(npw2 - jj + 1) = conj(cx(jj + 1));
cx = smsim.fork(cx, +1.0);
if strcmp(strip_pads, 'Y')
    nstartm1 = nlz; nout = nacc;
elseif strcmp(strip_pads, 'N')
    nstartm1 = 0; nout = npw2;
else
    error('smsim:acc2seismo_response:strip', 'strip_pads must be Y or N');
end
yout = real(cx(nstartm1 + 1:nstartm1 + nout));
end
