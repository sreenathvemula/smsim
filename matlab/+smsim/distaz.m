function [rdeg, rkm, az, baz] = distaz(wlongsign, alat, along, blat, blong)
%DISTAZ  Distance and azimuths between two points (formulas of Bruce Julian). Ports distaz.
%   Angles in degrees, west longitude positive when wlongsign = +1 (use -1 for east positive). Returns the arc
%   distance in degrees and km (111.19 km per degree), azimuth from a to b and back azimuth, both in [0, 360).
%   Colocated points give zeros. Computed in single precision (returned as single).
alat = single(alat); along = single(along); blat = single(blat); blong = single(blong);
wlongsign = single(wlongsign);
if alat == blat && along == blong
    rdeg = single(0); rkm = single(0); az = single(0); baz = single(0);
    return
end
pi_ = smsim.f32_pi();
dtor = pi_ / single(180);
alatr = dtor * alat;
alongr = -(dtor * along * wlongsign);
blatr = dtor * blat;
blongr = -(dtor * blong * wlongsign);
alatr = smsim.f32_atan(single(0.993305) * smsim.f32_tan(alatr));
blatr = smsim.f32_atan(single(0.993305) * smsim.f32_tan(blatr));
ca = smsim.f32_cos(alatr); cb = smsim.f32_cos(blatr);
sa = smsim.f32_sin(alatr); sb = smsim.f32_sin(blatr);
a = cb * smsim.f32_sin(blongr - alongr);
b = ca * sb - sa * cb * smsim.f32_cos(blongr - alongr);
cd = ca * cb * smsim.f32_cos(blongr - alongr) + sa * sb;
sd = smsim.f32_sqrt(a * a + b * b);
rdeg = smsim.f32_atan2(sd, cd) / dtor;
rkm = single(111.19) * rdeg;
az = smsim.f32_atan2(a, b) / dtor;
if az < 0, az = az + single(360); end
a = ca * smsim.f32_sin(alongr - blongr);
b = cb * sa - sb * ca * smsim.f32_cos(alongr - blongr);
baz = smsim.f32_atan2(a, b) / dtor;
if baz < 0, baz = baz + single(360); end
end
