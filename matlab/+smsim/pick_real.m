function out = pick_real(out32, out64)
%PICK_REAL  Elementwise: the double value where the single result is a normal finite number, else the single result.
%   Single arithmetic decides overflow, underflow and 0*inf, and the double value keeps the digits wherever REAL
%   arithmetic would not have left its range. Ports f32math.pick_real.
out32 = single(out32);
good = isfinite(out32) & abs(out32) >= realmin('single');
out = double(out32);
out(good) = double(out64(good));
end
