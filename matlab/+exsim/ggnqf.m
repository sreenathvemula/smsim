function g = ggnqf(rng)
%GGNQF  Gaussian white noise by the approximate method of Ross (1985): the sum of twelve ran1 draws minus 6. Ports ggnqf.
usum = single(0);
for k = 1:12
    usum = usum + rng.ran1();
end
g = single(usum - single(6));
end
