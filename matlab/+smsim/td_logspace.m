function x = td_logspace(start, stop, n)
%TD_LOGSPACE  start*10**(real(i-1)*dlog) for i = 1..n, dlog = alog10(stop/start)/real(n-1) (0 if n = 1), in REAL arithmetic.
%   The loop that the driver programs use for periods, k0, distances and stresses. Returns a row of singles
%   (doubles that hold singles are accepted as input). Ports driver_io.logspace.
start = single(start); stop = single(stop);
if n == 1
    dlog = single(0);
else
    dlog = smsim.log10f(stop / start) / single(n - 1);
end
i = single(0:n - 1);
x = start * smsim.powf(single(10), i * dlog);
end
