function n = wrap32(n)
%WRAP32  An integer as a 32-bit signed value (Fortran INTEGER arithmetic wraps around). Double in, double out.
%   Ports f32math.wrap32.
n = mod(double(n) + 2147483648, 4294967296) - 2147483648;
end
