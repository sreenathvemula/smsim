function d = subfault_distances(R, h, fault_strike, fi2, fault_dip, dl, dw, nl, nw)
%SUBFAULT_DISTANCES  Distance from the site to the centre of every subfault, an nl by nw single matrix.
%   Element (i, j) equals exsim.find_subfault_distance(R, h, fault_strike, fi2, fault_dip, dl, dw, i, j).
d = exsim.find_subfault_distance(R, h, fault_strike, fi2, fault_dip, dl, dw, (1:nl)', 1:nw);
end
