function s = get_date(width, now_, style)
%GET_DATE  Current date text, padded with blanks or cut to width. Ports get_date (DATETIME.FOR).
%   style 'microsoft' (default) writes mm/dd/yyyy, the layout of the commented-out Microsoft version of the file
%   (a Fortran driver tests it). style 'lahey' writes mm/dd/yy, an assumption with no Fortran test of the Lahey
%   DATE routine itself. now_ is a datetime (default: now). Nothing in SMSIM calls it.
if nargin < 1 || isempty(width), width = 10; end
if nargin < 2 || isempty(now_), now_ = datetime('now'); end
if nargin < 3, style = 'microsoft'; end
switch style
    case 'microsoft', s = sprintf('%02d/%02d/%04d', month(now_), day(now_), year(now_));
    case 'lahey', s = sprintf('%02d/%02d/%02d', month(now_), day(now_), mod(year(now_), 100));
    otherwise, error('smsim:get_date:style', 'unknown style %s', style);
end
s = s(1:min(width, numel(s)));
s = [s repmat(' ', 1, width - numel(s))];
end
