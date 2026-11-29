function [slope, gsprd] = gsprd_sub(rmod, r_ref, rlow, a_s, b_s, m_s, amag)
%GSPRD_SUB  Piecewise power-law geometrical spreading. Ports gsprd_sub (gsprd_func is identical).
%   Segment i starts at rlow(i) and has slope a_s(i) + b_s(i)*(amag - m_s(i)). The first segment also covers rmod
%   below rlow(1) and the last also covers rmod above rlow(end). The amplitude is r_ref/rlow(1) at rlow(1) and
%   continuous across segments. Returns [slope, gsprd] for the segment that holds rmod. REAL arithmetic in the
%   Fortran order (powf of the C runtime); outputs are doubles that hold the singles.
F = @single;
rlow = F(rlow(:)); a_s = F(a_s(:)); b_s = F(b_s(:)); m_s = F(m_s(:));
rmod = F(rmod); amag = F(amag); r_ref = F(r_ref);
nseg = numel(rlow);
geff = zeros(nseg, 1, 'single');
geff(1) = r_ref / rlow(1);
for i = 2:nseg
    slope_i = a_s(i - 1) + b_s(i - 1) * (amag - m_s(i - 1));
    geff(i) = geff(i - 1) * smsim.powf(rlow(i) / rlow(i - 1), slope_i);
end
if rmod <= rlow(1)
    j = 1;
elseif rmod >= rlow(end)
    j = nseg;
else
    j = smsim.locate(double(rlow), double(rmod));
    if j < 1, j = nseg; end   % rmod NaN: locate gives 0 and Fortran reads before the array. The Python port reads the last element (a_s[-1]); the gsprd is NaN either way
end
sl = a_s(j) + b_s(j) * (amag - m_s(j));
slope = double(sl);
gsprd = double(geff(j) * smsim.powf(rmod / rlow(j), sl));
end
