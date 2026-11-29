function a = filter(a, npts, dt, flc, nroll_lc, icaus_lc, fhc, nroll_hc, icaus_hc, icaus_bn, d4notch, filter_type)
%FILTER  Filter a(1:npts) by filter_type NF, LC, HC, LCHC, BAND or NOTCH. Ports filter (2017 form).
%   a = smsim.filter(a, npts, dt, flc, nroll_lc, icaus_lc, fhc, nroll_hc, icaus_hc, icaus_bn, d4notch, filter_type).
%   Low-cut and high-cut sections may be causal or acausal independently (icaus_lc, icaus_hc). A band or notch filter
%   uses icaus_bn. The band-pass order is max(nroll_lc, nroll_hc). An unknown type stops with the Fortran message.
%   Call it as smsim.filter (MATLAB's own filter is a different function).
switch strtrim(filter_type)
    case 'NF'
        return
    case 'LC'
        a = smsim.locut(a, npts, flc, dt, nroll_lc, icaus_lc);
    case 'HC'
        a = smsim.hicut(a, npts, fhc, dt, nroll_hc, icaus_hc);
    case 'LCHC'
        a = smsim.locut(a, npts, flc, dt, nroll_lc, icaus_lc);
        a = smsim.hicut(a, npts, fhc, dt, nroll_hc, icaus_hc);
    case 'BAND'
        a = smsim.band(a, npts, flc, fhc, dt, max(nroll_lc, nroll_hc), icaus_bn);
    case 'NOTCH'
        a = smsim.notch(a, npts, flc, dt, d4notch, icaus_bn);
    otherwise
        smsim.fstop(' In filter, unknown filter type; quitting!!! ');
end
end
