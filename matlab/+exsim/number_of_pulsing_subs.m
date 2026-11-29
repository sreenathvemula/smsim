function n = number_of_pulsing_subs(i0, j0, i, j, nl, nw, no_of_effective_subfaults)
%NUMBER_OF_PULSING_SUBS  Number of subfaults on the same square rings around the hypocentre as the ones that pulse with (i, j).
%   A subfault (ii, jj) has ring number r = max(|ii - i0| + 1, |jj - j0| + 1). The ring of (i, j) is rmax. The function
%   counts the subfaults with rmin < r <= rmax, rmin = max(rmax - no_of_effective_subfaults, 0) (an INTEGER, truncated
%   if a REAL is passed). Ports NumberOfPulsingSubs.
rmax = max(abs(i - i0) + 1, abs(j - j0) + 1);
rmin = double(fix(single(rmax) - single(no_of_effective_subfaults)));
if rmin < 0, rmin = 0; end
ii = (1:nl)';
jj = 1:nw;
r = max(abs(ii - i0) + 1, abs(jj - j0) + 1);
n = nnz(r > rmin & r <= rmax);
end
