function [avg, n_start, n_stop] = get_avg(a, n_start, n_stop, npts, sps, icorr_cumavg) %#ok<INUSD>
%GET_AVG  Mean of a(n_start..n_stop), summed in double precision. Ports Get_Avg.
%   Indices are 1-based and inclusive, as in Fortran. n_start < 0 is reset to 1 and n_stop > npts to npts
%   (n_start = 0 is not reset and reads a(0), undefined in Fortran, so it throws smsim:get_avg:undefined).
%   sps and icorr_cumavg do not change the result (both branches are the same). Returns the single average and
%   the possibly reset indices.
a = single(a(:));
if n_start < 0, n_start = 1; end
if n_stop > npts, n_stop = npts; end
if n_start < 1
    error('smsim:get_avg:undefined', 'n_start = 0 reads a(0)');
end
n4 = n_stop - n_start + 1;
cs = cumsum(double(a(n_start:n_stop)));
cum = cs(end);
avg = single(cum / double(single(n4)));
end
