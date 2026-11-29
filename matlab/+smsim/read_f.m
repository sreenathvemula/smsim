function v = read_f(text, w, d)
%READ_F  Internal read of text with format Fw.d (blanks ignored, short record padded with blanks). Returns single.
%   Only the first w characters are read (default 15, d default 0). A blank field gives 0. A field with no decimal
%   point and no exponent has its last d digits as the fraction. Throws smsim:read_f:bad where Fortran raises a read
%   error (the err= branch of RCF). Ports fortran_io.read_f.
if nargin < 2, w = 15; end
if nargin < 3, d = 0; end
text = char(text);
s = text(1:min(w, numel(text)));
s = strrep(s, ' ', '');
if isempty(s), v = single(0); return, end
nf = regexp(s, '^([+-]?)(inf|infinity|nan)$', 'tokens', 'once', 'ignorecase');
if ~isempty(nf)
    if strcmpi(nf{2}, 'nan'), v = single(NaN); else, v = single(Inf); end
    if strcmp(nf{1}, '-'), v = -v; end
    return
end
[tok, ext] = regexp(s, '^[+-]?(\d*\.?\d*)([eEdDqQ][+-]?\d+|[+-]\d+)?$', 'tokens', 'tokenExtents', 'once');
if isempty(tok)
    error('smsim:read_f:bad', 'bad real %s', text);
end
if numel(tok) >= 2 && ~isempty(tok{2})
    % libgfortran accumulates the exponent in a 32-bit int and rejects it when it exceeds 9999 after any digit.
    % A wrap to a negative value passes the test and reads as exponent 0.
    digs = regexprep(tok{2}, '^[eEdDqQ]?[+-]?', '');
    e = 0;
    for ch = digs
        e = mod(10 * e + (ch - '0') + 2^31, 2^32) - 2^31;
        if e > 9999
            error('smsim:read_f:bad', 'bad real %s', text);
        end
    end
    if e < 0
        s = [s(1:ext(2, 1) - 1) 'e0'];
    end
end
if d > 0 && ~isempty(regexp(s, '^[+-]?\d+$', 'once'))
    sg = '';
    if any(s(1) == '+-'), sg = s(1); end
    digits = s;
    if ~isempty(sg), digits = s(2:end); end
    if numel(digits) < d + 1, digits = [repmat('0', 1, d + 1 - numel(digits)) digits]; end
    s = [sg digits(1:end-d) '.' digits(end-d+1:end)];
end
v = smsim.strtof(s);
end
