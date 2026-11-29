function r = buttrlcf(f, fcut, norder)
%BUTTRLCF  Response of the norder two-pass Butterworth low-cut filter, single: 1 if fcut = 0, 0 at f = 0, else 1/(1+(fcut/f)**(2 norder)).
%   The EXSIM copy has no REAL declaration, so it computes in single precision (the SMSIM copies use double). The power is
%   powf of the C runtime. f may be an array. Ports buttrlcf (exsim_dmb_included_subprograms.for).
F = @single;
f = F(f);
fcut = F(fcut);
if fcut == 0
    r = ones(size(f), 'single');
else
    r = F(1) ./ (F(1) + smsim.powf(fcut ./ f, F(2) * F(norder)));
    r(f == 0) = F(0);
end
end
