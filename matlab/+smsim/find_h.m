function [h, icase] = find_h(rx, rz, w1, w2, s1, s2, h_in, icase_in)
%FIND_H  Distance h (km) in the fault plane from (rx, rz) to the rectangle s1 <= x <= s2, w1 <= z <= w2.
%   Returns h and icase, the case 1 to 9 of Kaklamanos et al. Ports find_h (reff_included_subprograms.for).
%   If no region matches (only for NaN input) the Fortran prints ' ERROR: Region not found in find_h' and leaves h and
%   icase unset: h_in and icase_in (default 0) are returned. REAL arithmetic, h is a double that holds a single.
if nargin < 7, h_in = 0; end
if nargin < 8, icase_in = 0; end
F = @single;
rx = F(rx); rz = F(rz); w1 = F(w1); w2 = F(w2); s1 = F(s1); s2 = F(s2);
if rx <= s1 && rz <= w1
    h = smsim.sqrtf((s1 - rx) * (s1 - rx) + (w1 - rz) * (w1 - rz)); icase = 7;
elseif rz <= w1 && rx >= s1 && rx <= s2
    h = w1 - rz; icase = 4;
elseif rx >= s2 && rz <= w1
    h = smsim.sqrtf((rx - s2) * (rx - s2) + (w1 - rz) * (w1 - rz)); icase = 1;
elseif rx >= s2 && rz >= w1 && rz <= w2
    h = rx - s2; icase = 2;
elseif rx >= s2 && rz >= w2
    h = smsim.sqrtf((rx - s2) * (rx - s2) + (rz - w2) * (rz - w2)); icase = 3;
elseif rz >= w2 && rx >= s1 && rx <= s2
    h = rz - w2; icase = 6;
elseif rz >= w2 && rx <= s1
    h = smsim.sqrtf((s1 - rx) * (s1 - rx) + (rz - w2) * (rz - w2)); icase = 9;
elseif rx <= s1 && rz >= w1 && rz <= w2
    h = s1 - rx; icase = 8;
elseif rx >= s1 && rx <= s2 && rz >= w1 && rz <= w2
    h = F(0); icase = 5;
else
    fprintf(' ERROR: Region not found in find_h\n');
    h = h_in; icase = icase_in;
end
h = double(h);
end
