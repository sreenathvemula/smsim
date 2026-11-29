function y = trap_cumulative(x, dt)
%TRAP_CUMULATIVE  Running trapezoidal integral along dimension 1 of x (rows are samples), 0 at the first sample, double.
%   The integral of acc2vd without trend removal, for all columns at once.
y = zeros(size(x));
y(2:end, :) = cumsum((x(1:end - 1, :) + x(2:end, :)) * (0.5 * dt), 1);
end
