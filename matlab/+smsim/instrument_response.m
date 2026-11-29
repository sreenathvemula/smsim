function [h, idva] = instrument_response(f, iaorins, idva, fosc, damp, spinsf_branch)
%INSTRUMENT_RESPONSE  The factor h of spect_amp and the idva it uses, as [h, idva].
%   iaorins 1: h = 1. 2: oscillator, h = 2*pi*fosc*harmoscf (uses idva, fosc, damp). 3: Wood-Anderson (gain 2080 at
%   100 Hz for displacement). 4: WWSSN-SP (unit gain at 1 Hz). Fortran sets idva = 0 inside spect_amp for iaorins 3
%   and 4, so the returned idva is 0 there. Any other iaorins gives h = 1. iaorins 5 with spinsf_branch true runs the
%   WWSSN-SP branch of spect_amp that is commented out in the Fortran source: h = 17.1*spinsf(f, 1.0, 0.75, 0.0,
%   0.49, 1.0). f scalar or array (Hz), double. Ports the iaorins branch of spect_amp.
if nargin < 4, fosc = 0.0; end
if nargin < 5, damp = 0.0; end
if nargin < 6, spinsf_branch = false; end
c = smsim.constants();
f = double(f);
if iaorins == 2
    h = c.TWOPI * fosc * smsim.harmoscf(f, fosc, damp, idva);
elseif iaorins == 3
    idva = 0;
    sp = [complex(-5.41925, -5.68479); complex(-5.41925, +5.68479)];
    ampnorm = smsim.poles_zeros_response(100.0, 1.0, 2, sp, idva);   % fgain = 100 Hz for idva = 0
    h = smsim.poles_zeros_response(f, 2080.0 / ampnorm, 2, sp, idva);
elseif iaorins == 4
    idva = 0;
    sp = [complex(-3.72500, -6.22000); complex(-3.72500, +6.22000); complex(-5.61200, 0.0); ...
        complex(-13.24000, 0.0); complex(-21.08000, 0.0)];
    ampnorm = smsim.poles_zeros_response(1.0, 1.0, 3, sp, idva);
    h = smsim.poles_zeros_response(f, 1.0 / ampnorm, 3, sp, idva);
elseif iaorins == 5 && spinsf_branch   % commented out in Fortran
    h = zeros(size(f));
    for k = 1:numel(f), h(k) = 17.1 * smsim.spinsf(f(k), 1.0, 0.75, 0.0, 0.49, 1.0); end
else
    h = ones(size(f));
end
end
