function [lat, lon] = site_coords_in_degrees(fault_lat, fault_lon, site_lat, site_lon, isitecoordflag)
%SITE_COORDS_IN_DEGREES  Site latitude and longitude in degrees from the coordinates of the params file, single. Ports site_coords_in_degrees.
%   isitecoordflag 1: degrees already. 2: distance and azimuth. Otherwise km north and east of the fault origin.
F = @single;
site_lat = F(site_lat); site_lon = F(site_lon);
dtor = smsim.f32_pi() / F(180);
if isitecoordflag == 1
    lat = site_lat; lon = site_lon;
    return
end
if isitecoordflag == 2
    xn = site_lat * smsim.cosf(dtor * site_lon);
    xe = site_lat * smsim.sinf(dtor * site_lon);
else
    xn = site_lat; xe = site_lon;
end
[lat, lon] = smsim.km2deg_f(xn, xe, fault_lat, fault_lon);
lat = F(lat); lon = F(lon);
end
