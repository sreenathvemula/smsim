function d = ff_dist_3df(cartesian_coordinates, n_sta, e_sta, n_ref, e_ref, h_ref, strike_f, dip_f, w1, w2, s1, s2, h_min_c)
%FF_DIST_3DF  dist_3df of ff_subprograms.for: the station and reference point are km north and east (cartesian_coordinates
%   true) or latitude and longitude in degrees (false). Besides the distances of smsim.dist_3df it returns rx_nga (distance
%   perpendicular to strike, positive on the hanging wall) and ry0_nga (the distance along strike beyond the fault ends),
%   the quantities of Abrahamson et al. (2014). It writes two DEBUG lines to the screen at every call:
%   ' In dist_3df, icase_jb, rx_jb, s2_jb, s1_jb, ry0_nga, rx_nga = ' and the list-directed line of the six values.
%   Returns a struct with d_jb, az_jb, rx_nga, ry0_nga, d_cd2f, az_cd2f, d_c, az_c, d_sta_n, d_sta_e (doubles that hold
%   singles) and icase_cd2f, icase_c, icase_jb. Names as in Fortran.
F = @single;
n_sta = F(n_sta); e_sta = F(e_sta); n_ref = F(n_ref); e_ref = F(e_ref);
if cartesian_coordinates
    dn = n_sta - n_ref;
    de = e_sta - e_ref;
else
    [dn, de] = smsim.deg2km_f(n_sta, e_sta, n_ref, e_ref);
end
r = smsim.misc_dist_3df_core(dn, de, h_ref, strike_f, dip_f, w1, w2, s1, s2, h_min_c);
rx_nga = r.rz_jb - r.w1_jb;
if any(r.icase_jb == [2 3])
    ry0_nga = r.rx_jb - r.s2_jb;
elseif any(r.icase_jb == [8 9])
    ry0_nga = abs(r.rx_jb - r.s1_jb);
else
    ry0_nga = F(0);
end
fprintf(' In dist_3df, icase_jb, rx_jb, s2_jb, s1_jb, ry0_nga, rx_nga = \n');
fprintf('%s\n', smsim.ld_line(int32(r.icase_jb), r.rx_jb, r.s2_jb, r.s1_jb, ry0_nga, rx_nga));
d = struct('d_jb', r.d_jb, 'az_jb', r.az_jb, 'rx_nga', double(rx_nga), 'ry0_nga', double(ry0_nga), ...
    'd_cd2f', r.d_cd2f, 'az_cd2f', r.az_cd2f, 'd_c', r.d_c, 'az_c', r.az_c, 'd_sta_n', double(dn), ...
    'd_sta_e', double(de), 'icase_cd2f', r.icase_cd2f, 'icase_c', r.icase_c, 'icase_jb', r.icase_jb);
end
