function avg_y = computeaveragey(accum_y, ny, iflagpsa_avg)
%COMPUTEAVERAGEY  Average from an accumulated sum over ny values, single. Ports computeAverageY.
%   iflagpsa_avg 1: arithmetic, 2: geometric (10**mean of the logs), 3: rms. Geometric with a zero sum returns -9.99.
F = @single;
accum_y = F(accum_y);
if iflagpsa_avg == 2 && accum_y == 0
    avg_y = F(-9.99);
elseif iflagpsa_avg == 1
    avg_y = F(accum_y / F(ny));
elseif iflagpsa_avg == 2
    avg_y = smsim.powf(F(10), F(accum_y / F(ny)));
elseif iflagpsa_avg == 3
    avg_y = smsim.sqrtf(F(accum_y / F(ny)));
else
    smsim.fstop(smsim.ld_line(' ERROR, iflagpsa_avg not 1, 2, or 3; = ', int32(iflagpsa_avg)));
end
end
