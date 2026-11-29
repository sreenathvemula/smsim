function [site_lat_degrees, site_lon_degrees] = site_coords_in_degrees(fault_lat, fault_lon, site_lat, site_lon, isitecoordflag)
%SITE_COORDS_IN_DEGREES  Site latitude and longitude in degrees from the coordinates of the control file. Ports
%   site_coords_in_degrees (reff.for). isitecoordflag 1: already degrees. 2: distance and azimuth. Otherwise north and east
%   km. Returns doubles that hold singles.
F = @single;
site_lat = F(site_lat); site_lon = F(site_lon);
dtor = smsim.f32_pi() / F(180);
if isitecoordflag == 1
    site_lat_degrees = double(site_lat); site_lon_degrees = double(site_lon);
    return
elseif isitecoordflag == 2
    xn = site_lat * smsim.cosf(dtor * site_lon);
    xe = site_lat * smsim.sinf(dtor * site_lon);
else
    xn = site_lat; xe = site_lon;
end
[site_lat_degrees, site_lon_degrees] = smsim.km2deg_f(xn, xe, fault_lat, fault_lon);
end
