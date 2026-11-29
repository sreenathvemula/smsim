function a = avgsq_realft(s)
%AVGSQ_REALFT  Mean squared amplitude of a packed spectrum over bins 1 ... n/2 - 1 (not DC, not Nyquist). Ports avgsq_realft.
%   The Fortran sum runs in single in the order re^2, im^2 of bin 1, bin 2, ...; the cumulative sum keeps it.
s = single(s(:));
npts = numel(s);
q = zeros(2 * (npts / 2 - 1), 1, 'single');
x = s(3:npts);
q(1:2:end) = x(1:2:end) .* x(1:2:end);
q(2:2:end) = x(2:2:end) .* x(2:2:end);
% sum = sum + s(2j-1)**2 + s(2j)**2 adds the two squares one after the other
c = cumsum(q);
a = c(end) / single(npts / 2 - 1);
end
