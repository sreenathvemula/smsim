function w = wind_box(i, nstart, nstop, ntaper)
%WIND_BOX  Box window of unit height with raised-cosine tapers of ntaper samples at both ends. Ports wind_box.
%   w = smsim.wind_box(i, nstart, nstop, ntaper) with i the 1-based sample index (scalar or array). The window is 0
%   outside nstart ... nstop, 1 between nstart + ntaper and nstop - ntaper, and a half-cosine ramp in the two tapers.
%   Single result, computed in single with the float32 pi = 4*atan(1) and the C-runtime sine, as Fortran does.
w = zeros(size(i), 'single');
inside = i >= nstart & i <= nstop;
w(inside) = 1;
ramp = inside & ~(i >= nstart + ntaper & i <= nstop - ntaper);
if any(ramp(:))
    dum1 = single(nstop + nstart) / single(2);
    dum2 = single(nstop - nstart - ntaper) / single(2);
    pi_ = smsim.f32_pi();
    arg = pi_ * (abs(single(i(ramp)) - dum1) - dum2) / single(ntaper);
    w(ramp) = single(0.5) * (single(1) - smsim.sinf(arg));
end
end
