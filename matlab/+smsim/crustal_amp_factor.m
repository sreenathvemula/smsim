function out = crustal_amp_factor(f, famp, amp, interp_type)
%CRUSTAL_AMP_FACTOR  Crustal (site) amplification at f by interpolation in the (famp, amp) table. Ports crustal_amp_factor.
%   interp_type 1: linear f and A. 2 (default, the type spect_amp uses): linear f and log A. 3: log f and linear A.
%   4: log f and log A. The amplification is constant outside the table range. f scalar or array (Hz), double.
%   An interp_type outside 1 to 4 throws smsim:crustal_amp_factor:type.
if nargin < 4, interp_type = 2; end
f = double(f);
famp = double(famp(:));
amp = double(amp(:));
out = repmat(amp(end), size(f));
out(f <= famp(1)) = amp(1);
inside = f > famp(1) & f < famp(end);
if any(inside(:))
    fi = f(inside);
    j = smsim.locate(famp, fi);
    f0 = famp(j); f1 = famp(j + 1); a0 = amp(j); a1 = amp(j + 1);
    f0 = reshape(f0, size(fi)); f1 = reshape(f1, size(fi)); a0 = reshape(a0, size(fi)); a1 = reshape(a1, size(fi));
    switch interp_type
        case 1
            val = a0 + (a1 - a0) ./ (f1 - f0) .* (fi - f0);
        case 2
            val = a0 .* rpow(10.0, rlog10(a1 ./ a0) ./ (f1 - f0) .* (fi - f0));
        case 3
            val = a0 + (a1 - a0) ./ rlog10(f1 ./ f0) .* rlog10(fi ./ f0);
        case 4
            val = a0 .* rpow(fi ./ f0, rlog10(a1 ./ a0) ./ rlog10(f1 ./ f0));
        otherwise
            error('smsim:crustal_amp_factor:type', 'interp_type = %d is not 1 to 4', interp_type);
    end
    out(inside) = val;
end
end
