function a_sq_int = accsqint(acc, dt)
%ACCSQINT  (fast, double precision) Running integral of acceleration squared (straight lines between samples), double column, 0 at the first sample. Ports accsqint.
%    For the Arias intensity and the husid. dt in s. No trend removal (the main program calls it without).
a = double(acc(:));
a_sq_int = zeros(numel(a), 1);
if numel(a) > 1
    a1 = a(1:end - 1); a2 = a(2:end);
    a_sq_int(2:end) = cumsum((a1 .^ 2 + a1 .* a2 + a2 .^ 2) * (double(dt) / 3));
end
end
