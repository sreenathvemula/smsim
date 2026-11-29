function a = crustal_amps_interpolate_function(f, famp, amp, interp_type, namps)
%CRUSTAL_AMPS_INTERPOLATE_FUNCTION  Amplification at frequency f from the table (famp, amp) of namps points. Ports
%   crustal_amps_interpolate_function. interp_type 1: linear f and A, 2: linear f and log A, 3: log f and linear A,
%   4: log f and log A. The value is the first amplitude below famp(1) and the last above famp(namps). Between knots
%   it interpolates in the cell found by locate. REAL arithmetic with log10f and powf of the C runtime. Returns a
%   double that holds a single. namps defaults to numel(famp). Throws smsim:crustal_amps:type for a type outside
%   1 to 4 (the Fortran result is undefined and the program never calls the function with such a type).
F = @single;
famp = F(famp(:)); amp = F(amp(:));
n = numel(famp);
if nargin > 4 && ~isempty(namps), n = namps; end
f = F(f);
if f <= famp(1), a = double(amp(1)); return, end
if f >= famp(n), a = double(amp(n)); return, end
j = smsim.locate(famp(1:n), f);
switch interp_type
    case 1
        slope = (amp(j + 1) - amp(j)) / (famp(j + 1) - famp(j));
        a = amp(j) + slope * (f - famp(j));
    case 2
        slope = smsim.log10f(amp(j + 1) / amp(j)) / (famp(j + 1) - famp(j));
        a = amp(j) * smsim.powf(F(10), slope * (f - famp(j)));
    case 3
        slope = (amp(j + 1) - amp(j)) / smsim.log10f(famp(j + 1) / famp(j));
        a = amp(j) + slope * smsim.log10f(f / famp(j));
    case 4
        slope = smsim.log10f(amp(j + 1) / amp(j)) / smsim.log10f(famp(j + 1) / famp(j));
        a = amp(j) * smsim.powf(f / famp(j), slope);
    otherwise
        error('smsim:crustal_amps:type', 'interp_type = %d is not 1 to 4', interp_type);
end
a = double(a);
end
