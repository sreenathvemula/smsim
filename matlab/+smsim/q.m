function out = q(f, p, amag, cache)
%Q  Quality factor Q(f). Ports q.
%   p.fr1 >= 0: Q = qr1*(f/fr1)^s1 below ft1, qr2*(f/fr2)^s2 above ft2, and a power law joining the two between.
%   p.fr1 < 0 (Stafford): Q = qr1*f^eta with eta = s1 + ft1*tanh(amag - ft2). Q = 9999 at f = 0.
%   Evaluated in double with the REAL range limits (the REAL-exact value is smsim.Spect32.q).
%   cache: omitted or [] recomputes qt1, qt2, st on every call, which agrees with Fortran for one params file per
%   process (all uses in the two main drivers). A smsim.QCache reproduces the Fortran SAVE: the values from the
%   first call with f /= 0 are kept, so a second params file read in the same process uses the first file's
%   transition values.
if nargin < 4, cache = []; end
f = double(f);
if p.fr1 < 0
    eta = p.s1 + p.ft1 * tanh(amag - p.ft2);
    out = p.qr1 * rpow(f, eta);
else
    if isempty(cache) || ~cache.done
        qt1 = p.qr1 * rpow(p.ft1 / p.fr1, p.s1);
        qt2 = p.qr2 * rpow(p.ft2 / p.fr2, p.s2);
        st = 0;
        if p.ft1 ~= p.ft2
            st = rlog10(qt2 / qt1) / rlog10(p.ft2 / p.ft1);
        end
        if ~isempty(cache) && any(f(:) ~= 0)
            cache.qt1 = qt1; cache.qt2 = qt2; cache.st = st; cache.done = true;
        end
    else
        qt1 = cache.qt1;
        st = cache.st;
    end
    out = qt1 * rpow(f / p.ft1, st);
    lo = f <= p.ft1;
    hi = f >= p.ft2;
    out(hi) = p.qr2 * rpow(f(hi) / p.fr2, p.s2);
    out(lo) = p.qr1 * rpow(f(lo) / p.fr1, p.s1);
end
out = smsim.real_range_vec(out);
out(f == 0) = 9999;
end
