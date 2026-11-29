function [ds, dp, de] = durex(p, scale, rmod)
%DUREX  The durations of get_npts_for_td_calcs: [dursource, durpath, durex = dursource + durpath] (doubles).
ds = smsim.dursource(p, scale);
dp = smsim.durpath(rmod, p);
de = ds + dp;
end
