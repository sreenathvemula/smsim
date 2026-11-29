function s = spect_shape(f, scale)
%SPECT_SHAPE  Source displacement spectrum shape at frequency f (Hz, scalar or array). Ports spect_shape.
%   scale is the SourceScale struct from spect_scale (it supplies fa, fb, am0b_m0, numsource and the pf/pd
%   exponents). Returns sa*sb, evaluated in double with the REAL range limits (overflow gives infinity, underflow
%   0). The REAL-exact evaluation used inside spect_amp is smsim.Spect32. An illegal numsource prints the Fortran
%   message and throws smsim:FortranStop:Value.
rr = @smsim.real_range_vec;
f = double(f);
fa = scale.fa; fb = scale.fb; am = scale.am0b_m0;
pf_a = scale.pf_a; pd_a = scale.pd_a; pf_b = scale.pf_b; pd_b = scale.pd_b;
n = scale.numsource;
switch n
    case 1
        sb = 1;
        sa = 1 ./ rpow_(1 + rr(rpow_(f / fa, pf_a)), pd_a);
    case {2, 8}   % Joyner
        sb = 1 ./ rpow_(1 + rr((f / fb) .^ 2), 0.25);
        sa = 1 ./ rpow_(1 + rr((f / fa) .^ 2), 0.75);
    case {3, 4, 6, 9, 10}   % Atkinson-type additive two-corner
        sb = 1;
        sa = (1 - am) ./ (1 + rr((f / fa) .^ 2)) + am ./ (1 + rr((f / fb) .^ 2));
    case 5   % Haddon
        pda = 1 / 8;
        pdb = pda;
        pfa = 1 / pda;
        pfb = pfa;
        sa = 1 ./ rpow_(1 + rr(rpow_(f / fa, pfa)), pda);
        sb = 1 ./ rpow_(1 + rr(rpow_(f / fb, pfb)), pdb);
    case 7   % Boatwright and Choy
        sa = ones(size(f));
        big = f >= fa;
        sa(big) = fa ./ f(big);
        sb = 1 ./ sqrt(1 + rr((f / fb) .^ 2));
    case {11, 13}   % multiplicative two-corner (13 uses 4, 0.25, 4, 0.25)
        sa = 1 ./ rpow_(1 + rr(rpow_(f / fa, pf_a)), pd_a);
        sb = 1 ./ rpow_(1 + rr(rpow_(f / fb, pf_b)), pd_b);
    case 12   % general additive two-corner
        sb = 1;
        sa = (1 - am) ./ rpow_(1 + rr(rpow_(f / fa, pf_a)), pd_a) + am ./ rpow_(1 + rr(rpow_(f / fb, pf_b)), pd_b);
    otherwise
        smsim.fstop({[' !!!!!! numsource = ' smsim.i_(5, n) ', .ne. legal value; quitting !!!!!!']});
end
s = rr(sa .* sb);
if isscalar(s) && ~isscalar(f), s = repmat(s, size(f)); end
end

function z = rpow_(x, y)
z = x .^ y;
if ~isreal(z)
    bad = imag(z) ~= 0;
    z = real(z);
    z(bad) = NaN;
end
end
