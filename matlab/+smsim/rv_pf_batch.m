function [na, pf, ok] = rv_pf_batch(anz, q, tol)
%RV_PF_BATCH  smsim.rv_pf_fast for many (anz, q) pairs (column vectors): the mean peak factor of DK80 eq. 2 in double precision.
%   The number of intervals doubles from 10 until (pf - pf_previous)/pf_previous < tol, separately for each element. ok is false
%   if a value is not finite or na passes 2^22, where smsim.rv_pf_fast stops with an error (the caller then runs the scalar code).
anz = anz(:); q = q(:);
n = numel(anz);
na = zeros(n, 1); pf = zeros(n, 1); ok = true;
act = (1:n).';
nn = 10;
pf1 = rie(anz, q, nn);
if ~all(isfinite(pf1)), ok = false; return, end
while true
    nn = 2 * nn;
    p2 = rie(anz(act), q(act), nn);
    if ~all(isfinite(p2)), ok = false; return, end
    done = (p2 - pf1) ./ pf1 < tol;
    na(act(done)) = nn; pf(act(done)) = p2(done);
    act = act(~done); pf1 = p2(~done);
    if isempty(act), return, end
    if nn > 2 ^ 22, ok = false; return, end
end
end

function s = rie(anz, q, na)
da = 6 / na; a = (2:na - 2).' * da;
sp = sqrt(pi / 2); qe = (q .^ 1.2).';
anz = anz.';
e1 = exp(-0.5 * a .^ 2);
e2 = exp(-(sp * qe) .* a);
A = 1 - e1; B = 1 - e2; C = A ./ e1; E = exp(-anz .* B ./ C);
dEda = -anz .* E .* (C .* ((sp * qe) .* e2) - B .* (a ./ e1)) ./ C .^ 2;
s = (sum(a .* (A .* dEda + E .* (a .* e1)), 1) * da).';
end
