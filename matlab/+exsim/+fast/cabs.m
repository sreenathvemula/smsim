function y = cabs(z)
%CABS  (fast, double precision) Modulus of a complex number or array as a single: the hypotf of the parts. Ports cabs of a COMPLEX.
%    The double hypot of the two single parts is rounded once to single. Infinity if either part is infinite, even
%    when the other is NaN (C99 hypot; MATLAB's hypot gives NaN there).
z = double(z);
re = double(real(z));
im = double(imag(z));
y = double(hypot(re, im));
inf_ = isinf(re) | isinf(im);
y(inf_) = Inf;
end
