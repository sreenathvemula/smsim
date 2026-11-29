function s = ld_line(varargin)
%LD_LINE  A list-directed record. double and single items are REAL, integer classes are INTEGER, logical is
%   LOGICAL and char or string is CHARACTER. Every item is preceded by one blank. Returns the line without a
%   line terminator. Ports fortran_io.ld_line.
s = '';
for k = 1:nargin
    v = varargin{k};
    if islogical(v)
        if v, s = [s ' T']; else, s = [s ' F']; end
    elseif ischar(v) || isstring(v)
        s = [s smsim.ld_str(v)];
    elseif isinteger(v)
        s = [s smsim.ld_int(v)];
    else
        s = [s smsim.ld_real(v)];
    end
end
end
