function cx = makeitcomplex(x, n)
%MAKEITCOMPLEX  Single complex column cx(k) = x(k) + 0i for k = 1:n. Ports makeItComplex.
x = single(x(:));
cx = complex(x(1:n), zeros(n, 1, 'single'));
end
