function z = rmvtrend(y)
%RMVTREND  y minus the straight line through its first and last points (single column). Ports rmvtrend.
y = single(y(:));
n = numel(y);
y1 = y(1); y2 = y(n);
slope = (y2 - y1) / single(n - 1);
z = y - (y1 + slope * single((0:n - 1).'));
end
