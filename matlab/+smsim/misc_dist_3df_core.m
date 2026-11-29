function r = misc_dist_3df_core(dn, de, h_ref, strike_f, dip_f, w1, w2, s1, s2, h_min_c)
%MISC_DIST_3DF_CORE  The part of dist_3df that both versions share, from the station offsets dn, de (km north and east
%   of the reference point). Returns a struct with d_jb, az_jb, d_cd2f, az_cd2f, d_c, az_c, icase_cd2f, icase_c,
%   icase_jb (doubles that hold singles or integers) and rx_jb, rz_jb, w1_jb, s1_jb, s2_jb (single). REAL arithmetic
%   with sinf, cosf, atan2f of the C runtime. Throws smsim:FortranStop:Value after the Fortran message when
%   icase_jb is outside 1 to 9. Helper of smsim.dist_3df and smsim.ff_dist_3df.
F = @single;
dn = F(dn); de = F(de);
dtor = smsim.f32_pi() / F(180);
fstrike = dtor * F(strike_f);
fdip = dtor * F(dip_f);
h_ref = F(h_ref); w1 = F(w1); w2 = F(w2); s1 = F(s1); s2 = F(s2); h_min_c = F(h_min_c);
cs = smsim.cosf(fstrike); ss = smsim.sinf(fstrike); cd = smsim.cosf(fdip); sd = smsim.sinf(fdip);
ix = [cs, ss, F(0)];
iy = [-ss * sd, cs * sd, -cd];
iz = [-ss * cd, cs * cd, sd];
dist_sta = [dn, de, -h_ref];
rx = F(0); ry = F(0); rz = F(0);
for i = 1:3
    rx = rx + dist_sta(i) * ix(i);
    ry = ry + dist_sta(i) * iy(i);
    rz = rz + dist_sta(i) * iz(i);
end
[h_cd2f, icase_cd2f] = smsim.find_h(rx, rz, w1, w2, s1, s2);
h_cd2f = F(h_cd2f);
d2top_c = h_min_c;
d2top = h_ref + w1 * iz(3);
if d2top < d2top_c && iz(3) ~= 0
    w1_c = (d2top_c - h_ref) / iz(3);
else
    w1_c = w1;
end
[h_c, icase_c] = smsim.find_h(rx, rz, w1_c, w2, s1, s2);
h_c = F(h_c);
az_cd2f = F(999.9);
az_c = F(999.9);
s1_jb = s1; s2_jb = s2;
w1_jb = w1 * cd;
w2_jb = w2 * cd;
rx_jb = rx;
rz_jb = -ss * dist_sta(1) + cs * dist_sta(2);
[h_jb, icase_jb] = smsim.find_h(rx_jb, rz_jb, w1_jb, w2_jb, s1_jb, s2_jb);
d_cd2f = smsim.sqrtf(h_cd2f * h_cd2f + ry * ry);
d_c = smsim.sqrtf(h_c * h_c + ry * ry);
d_jb = F(h_jb);
if any(icase_jb == [1 2 3])
    az_jb = smsim.misc_atan2f(rz_jb - w1_jb, rx_jb - s2_jb) / dtor;
elseif icase_jb == 4
    az_jb = F(-90);
elseif any(icase_jb == [5 6])
    az_jb = F(90);
elseif any(icase_jb == [7 8 9])
    az_jb = smsim.misc_atan2f(rz_jb - w1_jb, rx_jb - s1_jb) / dtor;
else
    smsim.fstop(smsim.ld_line(' Computing az_jb in dist_3df, icase_jb /= 1-9; QUIT!'), 'value');
end
r = struct('d_jb', double(d_jb), 'az_jb', double(az_jb), 'd_cd2f', double(d_cd2f), 'az_cd2f', double(az_cd2f), ...
    'd_c', double(d_c), 'az_c', double(az_c), 'icase_cd2f', icase_cd2f, 'icase_c', icase_c, 'icase_jb', icase_jb, ...
    'rx_jb', rx_jb, 'rz_jb', rz_jb, 'w1_jb', w1_jb, 's1_jb', s1_jb, 's2_jb', s2_jb);
end
