function a = avg(n, s)
%AVG  Mean of |s|^2 over s(1:n) (single sum in index order). Ports avg.
amp = exsim.cabs(s(1:n));
sq = amp .* amp;
c = cumsum(sq(:));
a = c(end) / single(n);
end
