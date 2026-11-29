function w = wind2(i, nstart, nstop, ntaper, tw, eps_, eta)
%WIND2  (fast, double precision) Saragoni and Hart (1974) window between nstart + ntaper and nstop - ntaper, sine tapers outside, single. Ports wind2.
%    i is the 1-based sample index (scalar or array), tw the duration (s), eps_ the fraction of tw at the peak, eta the
%    fraction of the peak amplitude at tw. The window is 0 outside nstart ... nstop.
F = @double;
w = zeros(size(i), 'double');
inside = (i >= nstart) & (i <= nstop);
if ~any(inside(:)), return, end
tw = F(tw); eps_ = F(eps_); eta = F(eta);
one = F(1);
b = -eps_ * exsim.fast.lg(eta) / (one + eps_ * (exsim.fast.lg(eps_) - one));
c = b / (eps_ * tw);
a = exsim.fast.pw(F(2.7182818) / (eps_ * tw), b);
mid = inside & (i >= nstart + ntaper) & (i <= nstop - ntaper);
lo = inside & (i < nstart + ntaper);
hi = inside & ~mid & ~lo;
if any(mid(:))
    t = (tw / F(nstop - nstart - 2 * ntaper)) * F(i(mid) - nstart - ntaper + 1);
    w(mid) = a * exsim.fast.pw(t, b) .* exp(-c * t);
end
if any(lo(:))
    t1 = tw / F(nstop - nstart - 2 * ntaper);
    wf = a * exsim.fast.pw(t1, b) * exp(-c * t1);
    w(lo) = abs(sin(F(i(lo) - nstart) / F(ntaper) * F(3.141592654) / F(2))) * wf;
end
if any(hi(:))
    wf = a * exsim.fast.pw(tw, b) * exp(-c * tw);
    w(hi) = abs(sin(F(nstop - i(hi)) / F(ntaper) * F(3.141592654) / F(2))) * wf;
end
end
