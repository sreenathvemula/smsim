function out = dk80eq2pdf(pf, q, anz)
%DK80EQ2PDF  pdf of the peak factor from analytic derivatives of eq. 2 of Der Kiureghian (1980). Ports DK80eq2PDF.
%   out = smsim.dk80eq2pdf(pf, q, anz), pf scalar or array, q = deltay (bandwidth), anz = number of zero crossings.
%   REAL arithmetic in the Fortran order, with expf and powf of the C runtime (the cancellation in 1 - exp(-pf^2/2) and
%   in C*dBda - B*dCda makes the result sensitive to a last-bit difference). Returns a double array of the size of pf.
F = @single;
pf = F(pf); q = F(q); anz = F(anz);
sqrtpidiv2 = sqrt(F(2.0) * F(pi / 4));   % sqrt(2.0*atan(1.0)), folded by the compiler
qe = smsim.powf(q, F(1.2));
e1 = smsim.expf(-F(0.5) * (pf .* pf));
e2 = smsim.expf(-sqrtpidiv2 * qe * pf);
a = F(1.0) - e1;
b = F(1.0) - e2;
c = a ./ e1;
e = smsim.expf(-anz * b ./ c);
dada = pf .* e1;
dbda = sqrtpidiv2 * qe * e2;
dcda = pf ./ e1;
deda = -anz * e .* (c .* dbda - b .* dcda) ./ (c .* c);
out = double(a .* deda + e .* dada);
end
