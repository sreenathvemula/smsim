function s = td_pad_check(s, nd, np2)
%TD_PAD_CHECK  Zero the pad s(nd+1:np2) of an acausal filter. Fortran needs room in the array; a shorter array is an error here.
s = single(s(:));
if numel(s) < np2
    error('smsim:tdfilter:short', 'series of length %d is too short for nd + npad = %d', numel(s), np2);
end
s(nd + 1:np2) = single(0);
end
