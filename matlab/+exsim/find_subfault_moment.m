function m = find_subfault_moment(slip_weights, total_moment)
%FIND_SUBFAULT_MOMENT  Seismic moment (dyne-cm) of each subfault: the total moment shared in proportion to the slip weights.
%   slip_weights is an nl by nw matrix. The weights are summed in single precision in the order of the Fortran loops
%   (i outer, j inner). Returns an nl by nw single matrix. Ports findSubFaultMoment.
sw = single(slip_weights);
t = sw.';
c = cumsum(t(:));
total = c(end);
elem = single(total_moment) / total;
m = sw * elem;
end
