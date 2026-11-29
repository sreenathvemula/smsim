function z = sq(x)
%SQ  (fast, double precision) Square root in double precision, NaN for a negative argument (MATLAB would return a complex number).
z = sqrt(max(x, 0));
z(x < 0) = NaN;
z(isnan(x)) = NaN;
end
