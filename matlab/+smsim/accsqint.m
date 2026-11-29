function [a_sq_int, acc] = accsqint(acc, dt, rmv_trnd)
%ACCSQINT  Running integral of acceleration squared (straight lines between samples), for the Arias intensity. Ports accsqint.
%   [a_sq_int, acc] = smsim.accsqint(acc, dt, rmv_trnd) returns a_sq_int (single, 0 at the first sample) and acc,
%   detrended by least squares if rmv_trnd. The sum is in double.
if nargin < 3, rmv_trnd = false; end
acc = single(acc(:));
if rmv_trnd, acc = smsim.dcdt(acc, dt, 1, numel(acc), false, true); end
ddt_3 = double(single(dt) / single(3));
a = double(acc);
a_sq_int = zeros(numel(a), 1, 'single');
if numel(a) > 1
    a1 = a(1:end - 1); a2 = a(2:end);
    a_sq_int(2:end) = single(cumsum((a1 .^ 2 + a1 .* a2 + a2 .^ 2) * ddt_3));
end
end
