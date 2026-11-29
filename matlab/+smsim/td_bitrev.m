function rev = td_bitrev(nn)
%TD_BITREV  0-based bit-reversal permutation of nn = 2^b points (the first loop of four1 and FORK).
%   Helper of smsim.four1 and smsim.fork; the Fortran loops swap elements, the result is this permutation.
bits = round(log2(nn));
idx = (0:nn - 1).';
rev = zeros(nn, 1);
for b = 0:bits - 1
    rev = rev + bitshift(bitand(bitshift(idx, -b), 1), bits - 1 - b);
end
end
