function a = amplf(f, afreq, amp, namp)
%AMPLF  (fast, double precision) Amplification at f (scalar or array, Hz), single: amp(1) for f <= afreq(1), amp(namp) for f >= afreq(namp), else linear. Ports amplf.
%    The Fortran visits the table in order and takes the first interval i >= 2 with f <= afreq(i). A table that is
%    not ascending (or holds NaN) is searched that way point by point. A frequency that falls in no interval
%    (NaN, or a table that is not ascending) leaves the Fortran result undefined: this returns NaN for NaN and
%    throws smsim:amplf:undefined for the other.
F = @double;
afreq = F(afreq(:)); amp = F(amp(:)); f = F(f);
if nargin < 4 || isempty(namp), n = numel(afreq); else, n = double(namp); end
a = zeros(size(f), 'double');
if isempty(f), return, end
if n >= 2 && all(isfinite(afreq(1:n))) && all(diff(afreq(1:n)) >= 0)
    lo = ones(size(f)); hi = repmat(n, size(f));
    while true
        act = (hi - lo) > 1;
        if ~any(act(:)), break, end
        mid = floor((lo + hi) / 2);
        ge = reshape(afreq(mid), size(f)) >= f;
        hi(act & ge) = mid(act & ge);
        lo(act & ~ge) = mid(act & ~ge);
    end
    i = hi; l = hi - 1;
    rs = @(v, ix) reshape(v(ix), size(ix));
    d = (rs(amp, i) - rs(amp, l)) ./ (rs(afreq, i) - rs(afreq, l)) .* (f - rs(afreq, l));
    a = rs(amp, l) + d;
    a(isnan(f)) = NaN;
elseif n >= 2
    for k = 1:numel(f)
        a(k) = scalar_(f(k), afreq, amp, n);
    end
    return
else
    a(:) = NaN;
end
m = f >= afreq(n);
a(m) = amp(n);
m = f <= afreq(1);
a(m) = amp(1);
end

function y = scalar_(f, afreq, amp, n)
if f <= afreq(1), y = amp(1); return, end
if f >= afreq(n), y = amp(n); return, end
for i = 2:n
    if f <= afreq(i)
        d = (amp(i) - amp(i - 1)) / (afreq(i) - afreq(i - 1)) * (f - afreq(i - 1));
        y = amp(i - 1) + d;
        return
    end
end
if isnan(f), y = double(NaN); return, end
error('smsim:amplf:undefined', 'amplf: no interval found (frequency table not ascending); Fortran returns an undefined value');
end
