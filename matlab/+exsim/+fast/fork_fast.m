function y = fork_fast(cx, signi)
%FORK_FAST  (fast, double precision) Scaled complex FFT of cx (any length, double column) with the convention of FORK, by MATLAB fft.
%    y(k) = sqrt(1/n) sum_j cx(j) exp(2 pi i signi (j-1)(k-1)/n). signi = -1 is fft/sqrt(n), signi = +1 is ifft*sqrt(n).
cx = double(cx(:));
n = numel(cx);
if signi < 0, y = fft(cx) / sqrt(n); else, y = ifft(cx) * sqrt(n); end
end
