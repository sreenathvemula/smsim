function [vlat_out, vlong_out] = km2deg_f(vn_in, ve_in, alat_ref_in, along_ref_in)
%KM2DEG_F  Latitude and longitude (degrees) of the point vn km north and ve km east of a reference point.
%   Ports km2deg_f. Valid for reference latitudes 0 to 70 degrees: outside, the Fortran table index is out of range
%   (undefined) and this throws smsim:reff:undefined. Mixed precision as in Fortran: the routine works in double
%   precision on REAL literal tables, while b, a, dphi and dlambda are implicit REAL (single). Returns doubles that
%   hold singles.
vn = double(single(vn_in)); ve = double(single(ve_in));
alat_ref = double(single(alat_ref_in)); along_ref = double(single(along_ref_in));
if ~(alat_ref >= 0 && alat_ref <= 70)
    error('smsim:reff:undefined', 'km2deg_f: reference latitude outside 0 to 70 degrees');
end
[b32, a32, ~] = smsim.misc_km_tables();
bt = double(b32); at = double(a32); alat = (0:70)';
d2r = smsim.f32_pi() / single(180);
j = smsim.locate_d(alat, alat_ref);
dl = alat(j + 1) - alat(j);
b = single(bt(j) + (alat_ref - alat(j)) * (bt(j + 1) - bt(j)) / dl);
adcoslat = single(at(j) + (alat_ref - alat(j)) * (at(j + 1) - at(j)) / dl);
a = single(double(adcoslat) * cos(double(d2r) * alat_ref));
dlambda = single(+ve / double(a));
dphi = single(vn / double(b));
dlambda = dlambda / single(60);
dphi = dphi / single(60);
vlat = alat_ref + double(dphi);
vlong = along_ref + double(dlambda);
vlat_out = double(single(vlat));
vlong_out = double(single(vlong));
end
