function z = f32_atan2(y, x)
%F32_ATAN2  atan2(y, x) of two REALs: the double result rounded once to single. Ports f32math.atan2.
z = single(atan2(double(single(y)), double(single(x))));
end
