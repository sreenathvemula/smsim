function [d, t] = date_and_time(now_)
%DATE_AND_TIME  The two strings of the Fortran 90 intrinsic DATE_AND_TIME: 'CCYYMMDD' and 'hhmmss.sss'.
%   now_ is a datetime (default: the current time). Ports util.date_and_time.
if nargin < 1, now_ = datetime('now'); end
d = sprintf('%04d%02d%02d', year(now_), month(now_), day(now_));
sec = second(now_);
ms = floor((sec - floor(sec)) * 1000 + 1e-6);
t = sprintf('%02d%02d%02d.%03d', hour(now_), minute(now_), floor(sec + 1e-9), ms);
end
