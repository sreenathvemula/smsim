function [d_sta_n, d_sta_e] = deg2km_f(alat_sta, along_sta, alat_ref, along_ref)
%DEG2KM_F  Kilometres north and east of the reference point (alat_ref, along_ref) of a station (degrees). Ports deg2km_f.
%   REAL arithmetic with cosf of the C runtime. Valid for absolute reference latitudes up to 70 degrees: beyond, the
%   Fortran table index is out of range (undefined) and this throws smsim:reff:undefined. Returns doubles that hold singles.
F = @single;
alat_sta = F(alat_sta); along_sta = F(along_sta); alat_ref = F(alat_ref); along_ref = F(along_ref);
d2r = smsim.f32_pi() / F(180);
alat_abs = abs(alat_ref);
if ~(alat_abs <= 70)
    error('smsim:reff:undefined', 'deg2km_f: reference latitude beyond 70 degrees');
end
[bt, at, alat] = smsim.misc_km_tables();
j = smsim.locate_d(alat, alat_abs);
dl = alat(j + 1) - alat(j);
b = bt(j) + (alat_abs - alat(j)) * (bt(j + 1) - bt(j)) / dl;
adcoslat = at(j) + (alat_abs - alat(j)) * (at(j + 1) - at(j)) / dl;
a = adcoslat * smsim.cosf(d2r * alat_abs);
dphi = alat_sta - alat_ref;
dlambda = along_sta - along_ref;
dlambda = dlambda * F(60);
dphi = dphi * F(60);
d_sta_n = double(b * dphi);
d_sta_e = double(a * dlambda);
end
