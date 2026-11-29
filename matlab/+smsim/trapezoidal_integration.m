function out = trapezoidal_integration(y, dt, yint_0)
%TRAPEZOIDAL_INTEGRATION  Running trapezoidal integral of y with initial value yint_0, summed in double, returned as a single column.
%   Element 1 is yint_0. Ports Trapezoidal_Integration.
y = double(single(y(:)));
ddt_2 = 0.5 * double(single(dt));
out = zeros(numel(y), 1, 'single');
if isempty(y), return, end
out(1) = single(yint_0);
if numel(y) > 1
    out(2:end) = single(cumsum((y(1:end - 1) + y(2:end)) * ddt_2) + double(single(yint_0)));
end
end
