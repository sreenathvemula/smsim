function s = qmidpnt(func, a, b)
%QMIDPNT  Integral of func from a to b by repeated midpoint refinement in REAL arithmetic (EPS = 1e-6, JMAX = 12).
%   Ports qmidpnt. func(x) takes a single scalar and returns a REAL. Too many steps prints the Fortran message and stops.
F = @single;
EPS = F(1.0e-6); JMAX = 12;
olds = F(-1.0e30);
s = F(0.0);
for j = 1:JMAX
    s = F(smsim.midpnt(func, a, b, s, j));
    if j > 5
        if abs(s - olds) < EPS * abs(olds) || (s == 0.0 && olds == 0.0)
            s = double(s);
            return
        end
    end
    olds = s;
end
smsim.error(' too many steps in qmidpnt');
end
