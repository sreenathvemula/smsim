function [amp, phase] = poles_zeros_response(f, gain, nz, sp, idva)
%POLES_ZEROS_RESPONSE  Amplitude and phase of gain * s^(nz-idva) / prod(s - sp_i), s = i*2*pi*f. Ports poles_zeros_response.
%   sp is the vector of poles (complex). idva is 0, 1 or 2 for displacement, velocity or acceleration. f scalar or
%   array (Hz), double. The amplitude is evaluated in double; where the single-precision complex chain overflows
%   (above 1e38 gives inf, inf/inf gives NaN) or underflows, the single value is used.
c = smsim.constants();
f = double(f);
s = 1i * c.TWOPI * f;
work = s .^ (nz - idva);
for k = 1:numel(sp)
    work = work ./ (s - double(sp(k)));
end
amp64 = gain * abs(work);
s32 = complex(zeros(size(f), 'single'), single(c.TWOPI) * single(f));
w32 = complex(ones(size(f), 'single'), zeros(size(f), 'single'));
for k = 1:(nz - idva)
    w32 = w32 .* s32;
end
for k = 1:numel(sp)
    w32 = w32 ./ (s32 - single(sp(k)));
end
amp32 = single(gain) * abs(w32);
amp = smsim.pick_real(amp32, amp64);
phase = atan2(imag(work), real(work));
phase((imag(work) == 0) & (real(work) == 0)) = 0;
end
