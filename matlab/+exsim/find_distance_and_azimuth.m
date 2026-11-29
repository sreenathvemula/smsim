function [epi, azi] = find_distance_and_azimuth(fault_lat, fault_lon, site_lat, site_lon, isitecoordflag)
%FIND_DISTANCE_AND_AZIMUTH  Distance (km) and azimuth (degrees) of the site from the fault origin, single. Ports findDistanceAndAzimuth.
%   isitecoordflag 1: latitude and longitude, 2: distance and azimuth (returned as is), otherwise north and east km.
%   The squares are powf(x, 2.0) and the functions are those of the C runtime, as in the Fortran.
F = @single;
fault_lat = F(fault_lat); fault_lon = F(fault_lon); site_lat = F(site_lat); site_lon = F(site_lon);
pi_ = smsim.f32_pi();
d2r = pi_ / F(180);
two = F(2);
if isitecoordflag == 1
    re = F(6371);
    alat = (fault_lat + site_lat) / two;
    alat_radians = d2r * alat;
    dlat = site_lat - fault_lat;
    dlon = site_lon - fault_lon;
    r1 = d2r * re * (site_lat - fault_lat);
    epi = d2r * re * smsim.sqrtf(smsim.powf(dlat, two) + smsim.powf(smsim.cosf(alat_radians), two) * smsim.powf(dlon, two));
    if r1 >= epi
        azi_radians = pi_;
    else
        azi_radians = smsim.misc_acosf(r1 / epi);
    end
    if dlon <= 0
        azi_radians = two * pi_ - azi_radians;
    end
    azi = azi_radians / d2r;
elseif isitecoordflag == 2
    epi = site_lat; azi = site_lon;
else
    xn = site_lat; xe = site_lon;
    epi = smsim.sqrtf(xn * xn + xe * xe);   % xn**2 is an integer power: a product
    azi = F(180) * smsim.misc_atan2f(xe, xn) / pi_;
    if azi < 0, azi = F(360) + azi; end
end
epi = F(epi); azi = F(azi);
end
