function accum_y = sum4averagey(accum_y, y, iflagpsa_avg)
%SUM4AVERAGEY  accum_y plus y (arithmetic), log10(y) (geometric) or y squared (rms), single. Ports sum4AverageY.
F = @single;
accum_y = F(accum_y); y = F(y);
if iflagpsa_avg == 1
    accum_y = F(accum_y + y);
elseif iflagpsa_avg == 2
    accum_y = F(accum_y + smsim.log10f(y));
elseif iflagpsa_avg == 3
    accum_y = F(accum_y + smsim.powf(y, F(2)));
else
    smsim.fstop(smsim.ld_line(' ERROR, iflagpsa_avg not 1, 2, or 3; = ', int32(iflagpsa_avg)));
end
end
