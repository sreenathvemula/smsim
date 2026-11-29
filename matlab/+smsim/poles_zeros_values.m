function [gain, fgain, nz, np_, sp] = poles_zeros_values(instr_type)
%POLES_ZEROS_VALUES  Poles and zeros of a common seismometer, for displacement response. Ports poles_zeros_values.
%   instr_type (case insensitive, blanks trimmed): 'WA', 'WWSSN-SP', 'USGS-SP' or 'PIDC-SP'. Returns gain and fgain
%   (single), nz, np_ (the number of poles) and sp, a column of np_ complex single poles. For velocity and
%   acceleration response reduce nz by 1 and 2. Any other name prints the Fortran message and throws
%   smsim:FortranStop:Value (the message is that of the error text of the Python port).
key = smsim.upstr(smsim.trim_text(instr_type));
c = @(re_, im_) complex(single(re_), single(im_));
switch key
    case 'WA'
        gain = 2080.0; fgain = 0.01; nz = 2; np_ = 2;
        sp = [c(-5.41925, -5.68479); c(-5.41925, +5.68479)];
    case 'WWSSN-SP'
        gain = 1.0; fgain = 1.0; nz = 3; np_ = 5;
        sp = [c(-3.72500, -6.22000); c(-3.72500, +6.22000); c(-5.61200, 0.0); c(-13.24000, 0.0); c(-21.08000, 0.0)];
    case 'USGS-SP'
        gain = 1.0; fgain = 1.0; nz = 5; np_ = 8;
        sp = [c(-2.22144, +2.22144); c(-2.22144, -2.22144); c(-4.66503, +4.66503); c(-4.66503, -4.66503); ...
            c(-11.7736, +11.7736); c(-11.7736, -11.7736); c(-28.8787, +28.8787); c(-28.8787, -28.8787)];
    case 'PIDC-SP'
        gain = 1.0; fgain = 1.0; nz = 7; np_ = 12;
        one = [c(-5.02655, 0.0); c(-2.51327, +4.35312); c(-2.51327, -4.35312); ...
            c(-28.2743, 0.0); c(-14.1372, -24.4863); c(-14.1372, +24.4863)];
        sp = [one; one];   % the response is acausal (filtered twice), so the poles repeat
    otherwise
        error('smsim:poles_zeros_values:name', ' ERROR: instr_type = %s not recognized; QUITTING!', key);
end
gain = single(gain);
fgain = single(fgain);
end
