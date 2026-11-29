function out = choose32(out32, out64, use32)
%CHOOSE32  out32 where use32 is true or the REAL result is not a normal finite number, else out64. Ports f32math.choose32.
out32 = single(out32);
bad = ~isfinite(out32) | abs(out32) < realmin('single');
use = use32 | bad;
out = double(out64);
out(use) = double(out32(use));
end
