function pk = findpeakvalue(n, x)
%FINDPEAKVALUE  Largest absolute value of x(1:n), 0 if all are zero or NaN (a NaN is never above the peak), single. Ports findPeakValue.
x = single(x(:));
a = abs(x(1:n));
pk = single(0);
if ~isempty(a)
    m = max(a, [], 'omitnan');
    if ~isnan(m) && m > pk, pk = m; end
end
end
