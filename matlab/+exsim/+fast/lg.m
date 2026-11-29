function z = lg(x)
%LG  (fast, double precision) Natural logarithm in double precision, -Infinity for 0 and NaN for a negative argument (not a complex number).
z = log(max(x, 0));
z(x < 0) = NaN;
z(isnan(x)) = NaN;
end
