function cx = makeitcomplex(x, n)
%MAKEITCOMPLEX  (fast, double precision) Single complex column cx(k) = x(k) + 0i for k = 1:n. Ports makeItComplex.
x = double(x(:));
cx = complex(x(1:n), zeros(n, 1, 'double'));
end
