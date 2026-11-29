function p = f32_pi()
%F32_PI  4.0*atan(1.0) in REAL, as the Fortran programs compute it (single). Ports f32math.pi.
p = single(4) * single(atan(1));
end
