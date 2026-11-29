function a = sort(arr, nstack)
%SORT  Sort arr ascending (single copy). Ports sort, the one-array form of the same quicksort as smsim.sort2.
%   On stack overflow it stops with the message of the one-array routine. Call it as smsim.sort(arr).
if nargin < 2, nstack = 50; end
a = smsim.sort2(arr, arr, nstack, true);
end
