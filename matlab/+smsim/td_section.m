function s = td_section(s, np2, fact, b1, b2, kind, backward)
%TD_SECTION  One second-order recursive section over s(1:np2), forward or backward, in double with single storage.
%   Helper of smsim.locut, hicut and band (the loops of those Fortran routines): kind 1 is the low-cut section
%   yp = fact*(xp - 2*x1 + x2) - b1*y1 - b2*y2, kind 2 the high-cut section with xp + 2*x1 + x2, kind 3 the band
%   section with fact*(xp - x2). The recursion state is double, the stored output s(j) = yp is single, as in the
%   real*8 Fortran sections with a REAL series. s is a single column.
x = double(s(1:np2));
yo = zeros(np2, 1);
x1 = 0; x2 = 0; y1 = 0; y2 = 0;
if backward, idx = np2:-1:1; else, idx = 1:np2; end
if kind == 1
    for jj = 1:np2
        j = idx(jj);
        xp = x(j);
        yp = fact * (xp - 2.0 * x1 + x2) - b1 * y1 - b2 * y2;
        yo(j) = yp; y2 = y1; y1 = yp; x2 = x1; x1 = xp;
    end
elseif kind == 2
    for jj = 1:np2
        j = idx(jj);
        xp = x(j);
        yp = fact * (xp + 2.0 * x1 + x2) - b1 * y1 - b2 * y2;
        yo(j) = yp; y2 = y1; y1 = yp; x2 = x1; x1 = xp;
    end
else
    for jj = 1:np2
        j = idx(jj);
        xp = x(j);
        yp = fact * (xp - x2) - b1 * y1 - b2 * y2;
        yo(j) = yp; y2 = y1; y1 = yp; x2 = x1; x1 = xp;
    end
end
s(1:np2) = single(yo);
end
