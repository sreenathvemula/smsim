function r = ratio_row(a, b)
%RATIO_ROW  f1/f2, f2/f1 and their squares for one pair of records, in REAL arithmetic. Ports the ratio statements of
%   ratios_of_loop_program_output. a.y and b.y are the intensity measures of the two records. Returns [f1/f2 f2/f1
%   (f1/f2)^2 (f2/f1)^2] (doubles that hold singles), or -999 four times when a.y < 0.
F = @single;
if a.y < 0
    r = [-999 -999 -999 -999];
    return
end
y1 = F(a.y); y2 = F(b.y);
q12 = y1 / y2; q21 = y2 / y1;
r = double([q12 q21 q12 * q12 q21 * q21]);
end
