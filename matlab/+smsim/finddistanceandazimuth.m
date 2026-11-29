function [epi, azi] = finddistanceandazimuth(fault_lat, fault_lon, site_lat, site_lon, isitecoordflag)
%FINDDISTANCEANDAZIMUTH  Distance epi (km) and azimuth azi (degrees) of the site from the fault origin. Ports
%   findDistanceAndAzimuth (reff.for). isitecoordflag 1: the site is given as latitude and longitude (degrees), 2: as
%   distance and azimuth (returned as given), anything else: as km north and east. REAL arithmetic; x**2. with a REAL
%   exponent is powf of the C runtime, as gfortran compiles it. Returns doubles that hold singles.
F = @single;
fault_lat = F(fault_lat); fault_lon = F(fault_lon); site_lat = F(site_lat); site_lon = F(site_lon);
pi_ = smsim.f32_pi();
d2r = pi_ / F(180);
if isitecoordflag == 1
    re = F(6371);
    alat = (fault_lat + site_lat) / F(2);
    alat_radians = d2r * alat;
    dlat = site_lat - fault_lat;
    dlon = site_lon - fault_lon;
    r1 = d2r * re * (site_lat - fault_lat);
    two = F(2);
    epi = d2r * re * smsim.sqrtf(smsim.powf(dlat, two) + smsim.powf(smsim.cosf(alat_radians), two) * smsim.powf(dlon, two));
    if r1 >= epi
        azi_radians = pi_;
    else
        azi_radians = smsim.misc_acosf(r1 / epi);
    end
    if dlon <= 0
        azi_radians = F(2) * pi_ - azi_radians;
    end
    azi = azi_radians / d2r;
elseif isitecoordflag == 2
    epi = site_lat;
    azi = site_lon;
else
    xn = site_lat; xe = site_lon;
    epi = smsim.sqrtf(xn * xn + xe * xe);
    azi = F(180) * smsim.misc_atan2f(xe, xn) / pi_;
    if azi < 0
        azi = F(360) + azi;
    end
end
epi = double(F(epi)); azi = double(F(azi));
end
