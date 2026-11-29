function s = fmt_(fmt, varargin)
%FMT_  smsim.ffmt of the format with its blanks removed (they carry no meaning outside quotes; none of these formats has a quote).
%   Integer values must be integer classes (int32), REAL values single, CHARACTER values char.
s = smsim.ffmt(strrep(fmt, ' ', ''), varargin{:});
end
