function e = gsprd_pwr_dmb(f, r, r1, eta_r_le_r1_lf, eta_r_le_r1_hf, eta_r_gt_r1, ft1, ft2)
%GSPRD_PWR_DMB  Distance exponent of DMB frequency-dependent spreading (option 2). Ports gsprd_pwr_dmb.
%   Constant eta_r_gt_r1 for r > r1. For r <= r1 it is eta_lf below ft1, eta_hf above ft2 and linear in log f
%   between. f scalar or array (double); e has the size of f.
f = double(f);
if r > r1
    e = repmat(eta_r_gt_r1, size(f));
    return
end
mid = eta_r_le_r1_lf - ((eta_r_le_r1_lf - eta_r_le_r1_hf) / real_log(ft2 / ft1)) .* real_log(f / ft1);
e = mid;
e(f <= ft2) = mid(f <= ft2);
e(~(f <= ft2)) = eta_r_le_r1_hf;
e(f <= ft1) = eta_r_le_r1_lf;
end

function z = real_log(x)
z = log(x);
if ~isreal(z), bad = imag(z) ~= 0; z = real(z); z(bad) = NaN; end
end
