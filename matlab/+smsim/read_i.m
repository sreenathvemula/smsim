function v = read_i(text, w)
%READ_I  Internal read of text with format Iw (blanks ignored). Returns a double that holds the integer.
%   Throws smsim:read_i:bad on a bad integer or one outside the 32-bit range. Ports fortran_io.read_i.
if nargin < 2, w = 12; end
text = char(text);
s = strrep(text(1:min(w, numel(text))), ' ', '');
if isempty(s), v = 0; return, end
if isempty(regexp(s, '^[+-]?\d+$', 'once'))
    error('smsim:read_i:bad', 'bad integer %s', text);
end
v = str2double(s);
if ~(v >= -2147483648 && v <= 2147483647)
    error('smsim:read_i:bad', 'bad integer %s', text);
end
end
