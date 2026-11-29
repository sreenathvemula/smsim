function out = high_cut_filter(f, p)
%HIGH_CUT_FILTER  High-cut filter: 1 below fhc1, 0 above fhc2, a cosine taper to the power eta_hcfilt between.
%   itype_hcfilt 0: none. 1: raised half-cycle of cosine. 2: quarter cycle of cosine. Ports high_cut_filter.
%   f scalar or array (Hz), double. Another itype_hcfilt prints the Fortran message and throws
%   smsim:FortranStop:Value.
f = double(f);
c = smsim.constants();
if p.itype_hcfilt == 0
    out = ones(size(f));
    return
end
x = (f - p.fhc1) / (p.fhc2 - p.fhc1);
if p.itype_hcfilt == 1
    mid = rpow(0.5 * (1.0 + cos(c.PI * x)), p.eta_hcfilt);
elseif p.itype_hcfilt == 2
    mid = rpow(cos(0.5 * c.PI * x), p.eta_hcfilt);
else
    smsim.fstop({' ERROR: itype_hcfilt /= 0, 1, or 2; QUITTING!!'});
end
out = mid;
out(f >= p.fhc2) = 0.0;
out(f <= p.fhc1) = 1.0;
end
