function z = lg10(x)
%LG10  (fast, double precision) log10 in double precision, -Infinity for 0 and NaN for a negative argument (not a complex number).
z = log10(max(x, 0));
z(x < 0) = NaN;
z(isnan(x)) = NaN;
end
