function fstop(lines, kind)
%FSTOP  Write the lines to the screen as Fortran does, then stop by throwing an MException.
%   fstop(lines) with lines a char or cellstr. kind is 'value' (default, an invalid option or value), 'runtime'
%   (the error subroutine or a numerical failure), 'params' or 'parsfile' (get_params). The identifier is
%   smsim:FortranStop:Value, :Runtime, :Params or :ParsFileMissing, and the message is the lines joined by newlines.
%   Ports fortran_io.fstop (the STOP statement after a message).
if nargin < 2, kind = 'value'; end
if ischar(lines), lines = {lines}; end
lines = cellstr(lines);
for i = 1:numel(lines), fprintf('%s\n', lines{i}); end
switch kind
    case 'value', id = 'smsim:FortranStop:Value';
    case 'runtime', id = 'smsim:FortranStop:Runtime';
    case 'params', id = 'smsim:FortranStop:Params';
    case 'parsfile', id = 'smsim:FortranStop:ParsFileMissing';
    otherwise, id = 'smsim:FortranStop';
end
msg = strjoin(lines, newline);
throw(MException(id, '%s', msg));
end
