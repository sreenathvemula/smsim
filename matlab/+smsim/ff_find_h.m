function [h, icase] = ff_find_h(rx, rz, w1, w2, s1, s2, h_in, icase_in)
%FF_FIND_H  find_h of ff_subprograms.for. The code is that of smsim.find_h (only the declarations differ), so this
%   calls it. See smsim.find_h.
if nargin < 7, h_in = 0; end
if nargin < 8, icase_in = 0; end
[h, icase] = smsim.find_h(rx, rz, w1, w2, s1, s2, h_in, icase_in);
end
