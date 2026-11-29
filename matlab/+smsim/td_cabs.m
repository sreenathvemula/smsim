function y = td_cabs(z)
%TD_CABS  Modulus of a single complex array as the C cabsf (hypotf of the parts) returns it, single.
%   The hypotenuse is formed in double from the two single parts and rounded once to single, which is the correctly
%   rounded value that the C runtime gives (MATLAB's abs of a single complex can differ in the last bit). Infinity
%   if a part is infinite even when the other is NaN. Not a port of a Fortran routine (Fortran calls cabs).
y = single(hypot(double(real(z)), double(imag(z))));
end
