function [a_out, b_out] = sort2(arr, brr, nstack, is_sort)
%SORT2  Sort arr ascending and apply the same order to brr (single copies). Ports sort2 (Numerical Recipes).
%   The quicksort statement for statement: insertion sort for partitions shorter than M = 7, median of three,
%   an explicit stack of NSTACK = 50 pairs (Fortran pauses when it overflows: smsim.fpause throws
%   smsim:FortranStop:Runtime). It is not stable, so equal values of arr give the same order of brr as in Fortran.
%   nstack (default 50) exists so that the overflow branch can be tested with a small stack, as test_sort2_nstack.
M = 7;
if nargin < 3 || isempty(nstack), nstack = 50; end
if nargin < 4, is_sort = false; end
shape = size(arr);
a = single(arr(:));
b = single(brr(:));
n = numel(a);
istack = zeros(nstack + 1, 1);
jstack = 0;
l = 1;
ir = n;
while true
    if ir - l < M   % insertion sort of the small sub-array
        for j = l + 1:ir
            av = a(j);
            bv = b(j);
            i = j - 1;
            while i >= l
                if a(i) <= av, break, end
                a(i + 1) = a(i);
                b(i + 1) = b(i);
                i = i - 1;
            end
            a(i + 1) = av;
            b(i + 1) = bv;
        end
        if jstack == 0, break, end
        ir = istack(jstack);
        l = istack(jstack - 1);
        jstack = jstack - 2;
    else
        k = floor((l + ir) / 2);
        [a, b] = swap(a, b, k, l + 1);
        if a(l) > a(ir), [a, b] = swap(a, b, l, ir); end
        if a(l + 1) > a(ir), [a, b] = swap(a, b, l + 1, ir); end
        if a(l) > a(l + 1), [a, b] = swap(a, b, l, l + 1); end
        i = l + 1;
        j = ir;
        av = a(l + 1);
        bv = b(l + 1);
        while true
            i = i + 1;
            while a(i) < av, i = i + 1; end
            j = j - 1;
            while a(j) > av, j = j - 1; end
            if j < i, break, end
            [a, b] = swap(a, b, i, j);
        end
        a(l + 1) = a(j);
        a(j) = av;
        b(l + 1) = b(j);
        b(j) = bv;
        jstack = jstack + 2;
        if jstack > nstack
            if is_sort
                smsim.fstop({' NSTACK too small in sort; QUIT!!!'}, 'runtime');
            end
            smsim.fpause('NSTACK too small in sort2');
        end
        if ir - i + 1 >= j - l
            istack(jstack) = ir;
            istack(jstack - 1) = i;
            ir = j - 1;
        else
            istack(jstack) = j - 1;
            istack(jstack - 1) = l;
            l = i;
        end
    end
end
a_out = reshape(a, shape);
b_out = reshape(b, size(brr));
end

function [a, b] = swap(a, b, i, j)
t = a(i); a(i) = a(j); a(j) = t;
t = b(i); b(i) = b(j); b(j) = t;
end
