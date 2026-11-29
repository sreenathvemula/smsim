function d = dur_path_cmp(subfault_distance, rpathdur, pathdur, durslope, ndur_hinges)
%DUR_PATH_CMP  Duration (s) due to the path of a subfault record at distance subfault_distance (km, scalar or array), single.
%   rpathdur, pathdur: hinge distances (ascending) and durations; ndur_hinges defaults to their length. The duration is
%   pathdur(1) at or below rpathdur(1), follows the straight line between hinges, and continues beyond the last
%   hinge with slope durslope. Ports dur_path_cmp (the same rule as durpath in SMSIM).
F = @single;
r = F(rpathdur(:)); dd = F(pathdur(:));
if nargin < 5 || isempty(ndur_hinges), n = numel(r); else, n = double(ndur_hinges); end
slope = F(durslope);
x = F(subfault_distance);
below = dd(1);
beyond = dd(n) + (x - r(n)) * slope;
if n > 1
    j = smsim.locate(r(1:n), x);   % 1-based lower hinge; used only where r(1) < x < r(n)
    j = min(max(j, 1), n - 1);
    mid = dd(j) + (x - r(j)) .* (dd(j + 1) - dd(j)) ./ (r(j + 1) - r(j));
else
    mid = beyond;
end
d = mid;
mm = x >= r(n);
d(mm) = beyond(mm);
mm = x <= r(1);
d(mm) = below;
d = F(d);
end
