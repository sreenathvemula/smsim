function r = fmin(a, b)
%FMIN  Fortran MIN(a, b) of two REAL values as gfortran compiles it: a if a < b else b.
%   A NaN in a gives b, a NaN in b gives NaN (MATLAB min would skip the NaN). Scalars or equal-size arrays.
r = b;
m = a < b;
if isscalar(m) && isscalar(a), if m, r = a; end, return, end
if isscalar(a), a = repmat(a, size(b)); end
if isscalar(b), r = repmat(b, size(a)); end
r(m) = a(m);
end
