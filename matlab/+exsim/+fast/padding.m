function [out, ncheck] = padding(x, n)
%PADDING  (fast, double precision) Zero-pad x to ncheck = 2**k, the smallest power of two (k >= 1) with ncheck >= n. Ports padding.
%    out is a single column, a copy of x extended with zeros to ncheck samples if needed, with out(n+1:ncheck) = 0. The
%    Fortran arrays hold 70000 samples and the routine stops above 131072 points: here any n is padded.
x = double(x(:));
ncheck = 2;
while ncheck < n, ncheck = ncheck * 2; end
out = zeros(max(ncheck, numel(x)), 1, 'double');
out(1:numel(x)) = x;
out(n+1:ncheck) = 0;
end
