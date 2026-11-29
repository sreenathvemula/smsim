function s = get_time(width, now_, style)
%GET_TIME  Current time text, padded with blanks or cut to width. Ports get_time (DATETIME.FOR).
%   style 'microsoft' (default) writes hh:mm:ss.cc, style 'lahey' hh:mm:ss (see smsim.get_date).
%   now_ is a datetime (default: now). Nothing in SMSIM calls it.
if nargin < 1 || isempty(width), width = 11; end
if nargin < 2 || isempty(now_), now_ = datetime('now'); end
if nargin < 3, style = 'microsoft'; end
sec = second(now_);
whole = floor(sec + 1e-9);
switch style
    case 'microsoft'
        cc = floor((sec - floor(sec)) * 100 + 1e-7);
        s = sprintf('%02d:%02d:%02d.%02d', hour(now_), minute(now_), whole, cc);
    case 'lahey'
        s = sprintf('%02d:%02d:%02d', hour(now_), minute(now_), whole);
    otherwise
        error('smsim:get_time:style', 'unknown style %s', style);
end
s = s(1:min(width, numel(s)));
s = [s repmat(' ', 1, width - numel(s))];
end
