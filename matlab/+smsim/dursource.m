function d = dursource(p, scale)
%DURSOURCE  Source duration (s) = w_fa/fa + w_fb/fb (numsource 13: 10^(0.488 M - 2.244)). Ports dursource.
%   p is a Params struct, scale the SourceScale struct from spect_scale. REAL arithmetic (returned as a double that
%   holds the single); fa = 0 gives an infinite duration, as in Fortran.
F = @single;
if scale.numsource ~= 13
    d = double(F(p.w_fa) / F(scale.fa) + F(p.w_fb) / F(scale.fb));
else   % 10.0**(0.488*amag - 2.244) in REAL, with powf of the C runtime
    d = double(smsim.powf(F(10), F(0.488) * F(scale.amag) - F(2.244)));
end
end
