function d = find_subfault_depth(j, dw, dip, h)
%FIND_SUBFAULT_DEPTH  Depth (km) of the centre of subfault row j (1-based, scalar or array), single. Ports findSubFaultDepth.
%   Row 1 is at the upper edge: h + (j - 0.5) dw sin(dip), dip in degrees.
F = @single;
d2r = smsim.f32_pi() / F(180);
d = F(h) + (F(j) - F(0.5)) .* F(dw) .* smsim.sinf(d2r * F(dip));
end
