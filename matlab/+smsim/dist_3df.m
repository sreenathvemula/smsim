function d = dist_3df(alat_sta, along_sta, alat_ref, along_ref, h_ref, strike_f, dip_f, w1, w2, s1, s2, h_min_c)
%DIST_3DF  Joyner-Boore, closest (cd2f) and Campbell distances from a station to a rectangular fault. Ports dist_3df
%   (reff_included_subprograms.for). The reference point (alat_ref, along_ref) of the fault is at depth h_ref (km),
%   strike_f and dip_f are in degrees, w1, w2 (along dip) and s1, s2 (along strike) are km from the reference point
%   and h_min_c is Campbell's minimum depth (3 km). Returns a struct with d_jb, az_jb, d_cd2f, az_cd2f, d_c, az_c,
%   d_sta_n, d_sta_e (doubles that hold singles) and icase_cd2f, icase_c, icase_jb. az_cd2f and az_c are 999.9 (not
%   implemented in Fortran). Throws smsim:FortranStop:Value where Fortran stops (icase_jb outside 1 to 9).
[dn, de] = smsim.deg2km_f(alat_sta, along_sta, alat_ref, along_ref);
r = smsim.misc_dist_3df_core(dn, de, h_ref, strike_f, dip_f, w1, w2, s1, s2, h_min_c);
d = struct('d_jb', r.d_jb, 'az_jb', r.az_jb, 'd_cd2f', r.d_cd2f, 'az_cd2f', r.az_cd2f, 'd_c', r.d_c, ...
    'az_c', r.az_c, 'd_sta_n', dn, 'd_sta_e', de, 'icase_cd2f', r.icase_cd2f, 'icase_c', r.icase_c, ...
    'icase_jb', r.icase_jb);
end
