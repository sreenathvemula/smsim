function [accum_fas, nn] = sum4averagefa(accum_fas, fa, nfreq, nn, iflagfas_avg)
%SUM4AVERAGEFA  Add the nfreq values of fa to accum_fas and count them in nn (both returned). Ports sum4AverageFA.
%   Only fa > 0 counts (the sampled spectrum is -9.999 where undefined). iflagfas_avg 1: sum of FA. 2: sum of log10(FA).
%   3: running mean of FA squared, (accum (n-1) + FA^2) / n. Another flag stops with the Fortran message (the first
%   counted value).
F = @single;
for i = 1:nfreq
    if fa(i) > 0
        nn(i) = nn(i) + 1;
        if iflagfas_avg == 1
            accum_fas(i) = F(accum_fas(i) + fa(i));
        elseif iflagfas_avg == 2
            accum_fas(i) = F(accum_fas(i) + smsim.log10f(fa(i)));
        elseif iflagfas_avg == 3
            accum_fas(i) = F(F(F(accum_fas(i) * F(nn(i) - 1)) + smsim.powf(fa(i), F(2))) / F(nn(i)));
        else
            smsim.fstop(smsim.ld_line(' ERROR, iflagfas_avg not 1, 2, or 3; = ', int32(iflagfas_avg)));
        end
    end
end
end
