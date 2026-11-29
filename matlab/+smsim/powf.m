function z = powf(x, y)
%POWF  x**y of two REALs as the C runtime powf returns it (single; arrays accepted, a scalar is broadcast).
%   Ports f32math.powf and f32math.vpowf. gfortran compiles x**y with a REAL exponent to powf of ucrtbase.dll.
z = crt_hybrid('powf', 0.02, x, y);
end
