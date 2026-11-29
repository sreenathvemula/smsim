function dt = time_diff(time_start, time_stop)
%TIME_DIFF  Seconds from time_start to time_stop, strings 'hhmmss.sss' (DATE_AND_TIME). Ports time_diff.
%   Only the first 10 characters are read, with format (i2,i2,f6.3). Result in single with the Fortran order of
%   operations. A change of day is not handled (as in Fortran).
[ihb, imb, secb] = parse(time_start);
[ihe, ime, sece] = parse(time_stop);
dt = single(single(3600) * single(ihe - ihb) + single(60) * single(ime - imb) + sece - secb);
end

function [ih, im, sec] = parse(s)
s = char(s);
s = s(1:min(10, numel(s)));
s = [s repmat(' ', 1, 10 - numel(s))];
ih = smsim.read_i(s(1:2), 2);
im = smsim.read_i(s(3:4), 2);
sec = smsim.read_f(s(5:10), 6, 3);
end
