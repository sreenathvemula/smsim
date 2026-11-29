function j = locate_d(xx, x)
%LOCATE_D  Index j (1-based) of the lower knot of the interval of xx that holds x, double precision. Ports locate_d.
%   The code is that of smsim.locate (the REAL locate), which already works in double: xx(j) <= x < xx(j+1) for
%   ascending or descending xx, 1 for x == xx(1), numel(xx) - 1 for x == xx(end), 0 or numel(xx) outside the table.
%   Ports locate_d of reff_included_subprograms.for and ff_subprograms.for.
j = smsim.locate(xx, x);
end
