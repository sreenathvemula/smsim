function d = compute_distances(fault_lat, fault_lon, fault_length, fault_width, fault_strike, fault_dip, h, ...
    site_lat, site_lon, isitecoordflag, dl, dw, nl, nw, fr1, qr1, s1, ft1, ft2, fr2, qr2, s2, c_q, fq, ...
    r_ref, nsprd_segs, rlow, a_s, b_s, m_s, amag)
%COMPUTE_DISTANCES  Joyner-Boore distance, closest distance and effective distance of one site. Ports compute_distances
%   (reff.for). Reff solves gsprd_q(Reff) = rms over the nl x nw subfaults of gsprd_q(distance to the subfault),
%   with gsprd_q = spreading times exp(-pi rmod fq/(c_q Q(fq))). zbrent searches between 1 and 2000 km with the
%   tolerance 0.001 km. Returns a struct with site_lat_degrees, site_lon_degrees, d_jb, d_cd2f and reff (doubles that
%   hold singles). Throws smsim:FortranStop:Runtime where zbrent pauses.
F = @single;
qf = smsim.q_f_setup(fr1, qr1, s1, ft1, ft2, fr2, qr2, s2, c_q);
q_fq = smsim.q_f(qf, fq);
gq = smsim.gsprd_q_f_setup(r_ref, nsprd_segs, rlow, a_s, b_s, m_s, amag, q_fq, c_q, fq);
[lat_deg, lon_deg] = smsim.site_coords_in_degrees(fault_lat, fault_lon, site_lat, site_lon, isitecoordflag);
h_min_c = F(3);
d3 = smsim.dist_3df(lat_deg, lon_deg, fault_lat, fault_lon, h, fault_strike, fault_dip, F(0), fault_width, F(0), ...
    fault_length, h_min_c);
% Fortran sets fi2 = 0 and then passes it as the azimuth output of findDistanceAndAzimuth, so fi2 is the azimuth
% of the site from the fault origin
[r, fi2] = smsim.finddistanceandazimuth(fault_lat, fault_lon, site_lat, site_lon, isitecoordflag);
cum_gsprdq = F(0);
nsubfaults = 0;
two = F(2);
for i = 1:nl
    for j = 1:nw
        nsubfaults = nsubfaults + 1;
        dist = smsim.findsubfaultdistance(r, h, fault_strike, fi2, fault_dip, dl, dw, i, j);
        g = F(smsim.gsprd_q_f(gq, dist));
        cum_gsprdq = cum_gsprdq + smsim.powf(g, two);
    end
end
gsprdq_avg = smsim.sqrtf(cum_gsprdq / F(nsubfaults));
avg = smsim.gsprd_q_avg_f_setup(r_ref, nsprd_segs, rlow, a_s, b_s, m_s, amag, q_fq, c_q, fq, gsprdq_avg);
reff = smsim.zbrent(@(x) smsim.gsprd_q_avg_f(avg, x), F(1), F(2000), F(0.001));
smsim.gsprd_deallocate(avg);
smsim.gsprd_deallocate(gq);
d = struct('site_lat_degrees', lat_deg, 'site_lon_degrees', lon_deg, 'd_jb', d3.d_jb, 'd_cd2f', d3.d_cd2f, ...
    'reff', reff);
end
