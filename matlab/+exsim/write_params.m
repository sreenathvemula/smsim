function write_params(fid, p, iseed)
%WRITE_PARAMS  Write the modeling parameters to the open file fid in the layout of writePar. Ports writePar.
%   exsim.write_params(fid, p, iseed). iseed defaults to p.iseed, the generator state when read_params returned. The
%   Fortran program prints the current iseed, which differs once ran1 has been called again.
if nargin < 3 || isempty(iseed), iseed = p.iseed; end
DASH = '-----------------------------------------------';
w = @(t) fprintf(fid, '%s\n', t);
ft1 = p.fault_type(1:min(1, numel(p.fault_type)));
if isempty(ft1), ft1 = ' '; end
w('         modeling parameters     ');
w(['Fault Strike              = ' smsim.f_(8, 2, p.FaultStrike)]);
w(['Fault dip                 = ' smsim.f_(8, 2, p.FaultDip)]);
w(['Fault depth to upper edge = ' smsim.f_(8, 2, p.h)]);
if ~p.specify_length
    w([' Fault length from Wells and Coppersmith for fault type ' ft1 ', using a reference stress of ' ' ' smsim.f_(6, 1, p.stress_ref)]);
end
w(['Fault Length              = ' smsim.f_(9, 3, p.FaultLength)]);
if ~p.specify_width
    w([' Fault width from Wells and Coppersmith for fault type ' ft1 ', using a reference stress of ' ' ' smsim.f_(6, 1, p.stress_ref)]);
end
w(['Fault Width               = ' smsim.f_(9, 3, p.FaultWidth)]);
w(['ratio of rupture to s-wave velocity = ' smsim.f_(8, 2, p.vrup_beta)]);
w(['FaultLat                  = ' smsim.f_(8, 2, p.FaultLat)]);
w(['FaultLon                  = ' smsim.f_(8, 2, p.FaultLon)]);
w(['No.of subs along strike   = ' smsim.i_(8, p.nl)]);
w(['No.of subs along dip      = ' smsim.i_(8, p.nw)]);
w(['subfault length           = ' smsim.f_(8, 2, p.dl)]);
w(['subfault width            = ' smsim.f_(8, 2, p.dw)]);
w(['i_rise_time (1=orig,2=1/f0) = ' smsim.i_(2, p.i_rise_time)]);
w(['iseed, nsims = ' ' ' smsim.i_(11, iseed) ' ' smsim.i_(4, p.nsims)]);
w(DASH);
w(['input hypocenter at position    = ' ' ' smsim.es_(10, 3, p.hyp_loc_fl) ' ' smsim.es_(10, 3, p.hyp_loc_fw)]);
w(['input hypocenter at subfault    = ' smsim.i_(4, p.i0_in) smsim.i_(4, p.j0_in)]);
w(['n_hypocenters    = ' smsim.i_(4, p.n_hypocenters)]);
w(['Mag.                      = ' smsim.f_(8, 2, p.amag)]);
w(DASH);
w(['dt (sec)                  = ' smsim.f_(8, 4, p.dt)]);
w(['beta (km/s)               = ' smsim.f_(8, 2, p.beta)]);
w(['density (rho), gr/cm3     = ' smsim.f_(8, 2, p.rho)]);
w(['prtitn                    = ' smsim.f_(8, 2, p.prtitn)]);
w(['rtp                       = ' smsim.f_(8, 2, p.rtp)]);
w(['fs                        = ' smsim.f_(8, 2, p.fs)]);
w(['pulsing Percentage        = ' smsim.f_(8, 2, p.pulsingPercent)]);
w(['iflagscalefactor (1=vel^2; 2=acc^2;  3=asymptotic acc^2 (dmb)) = ' smsim.i_(1, p.iflagscalefactor)]);
w(['flocut, nslope            = ' ' ' smsim.f_(6, 3, p.flocut) ' ' smsim.i_(2, p.nslope)]);
w(['iflagfas_avg              = ' smsim.i_(1, p.iflagfas_avg)]);
w(['iflagpsa_avg_over_hypos   = ' smsim.i_(1, p.iflagpsa_avg_over_hypos)]);
w(['iflagpsa_avg_over_sims   = ' smsim.i_(1, p.iflagpsa_avg_over_sims)]);
w(['stress parameter (bars)   = ' smsim.f_(8, 2, p.stress)]);
w(['fmax                      = ' smsim.f_(8, 2, p.fmax)]);
w(['kappa                     = ' smsim.f_(8, 4, p.akappa)]);
w(DASH);
w('         Corner Frequency    ');
if p.iDynamicFlag == 1
    w(['Dynamic Corner Frequency Flag is  ON = ' smsim.i_(4, p.iDynamicFlag)]);
else
    w(['Dynamic Corner Frequency Flag is  OFF = ' smsim.i_(4, p.iDynamicFlag)]);
    w('Corner Frequency is static');
end
w(DASH);
w(' fr1, qr1, s1q, ft1, ft2, fr2, qr2, s2q, c_q, qt1, stq  = ');
w(smsim.ld_line(p.fr1, p.qr1, p.s1q, p.ft1, p.ft2, p.fr2, p.qr2, p.s2q, p.c_q, p.qt1, p.stq));
w(' Path duration: ndur_hinges, rpathdur, pathdur, durslope: ');
w([' ' smsim.i_(2, p.ndur_hinges)]);
for i = 1:p.ndur_hinges
    w([' ' smsim.f_(5, 1, p.rpathdur(i)) ' ' smsim.f_(6, 2, p.pathdur(i))]);
end
w([' ' smsim.f_(6, 3, p.durslope)]);
w(' gspread: i, nsprd_segs, r_ref, rlow, a_s, b_s, m_s');
for i = 1:p.nsprd_segs
    w(smsim.ld_line(int32(i), int32(p.nsprd_segs), p.r_ref, p.rlow(i), p.a_s(i), p.b_s(i), p.m_s(i)));
end
w(DASH);
if p.iwind == 0
    w('window applied               = tapered boxcar');
end
if p.iwind == 1
    w('window applied               = Saragoni-Hart');
end
w(DASH);
w([' Crustal amps from file ' p.f_crustal_amps]);
w('    freq     amp');
for i = 1:p.n_crustal_amps
    w([' ' smsim.f_(7, 3, p.freq_crustal_amps(i)) ' ' smsim.f_(7, 3, p.amp_crustal_amps(i))]);
end
w(DASH);
w([' site amps from file ' p.f_site_amps]);
w('    freq     amp');
for i = 1:p.n_site_amps
    w([' ' smsim.f_(7, 3, p.freq_site_amps(i)) ' ' smsim.f_(7, 3, p.amp_site_amps(i))]);
end
w(DASH);
w(DASH);
w('         Analytical Pulse parameters     ');
w(DASH);
if p.iPapaFlag == 1
    w(['Analytical Flag is  ON   = ' smsim.i_(4, p.iPapaFlag)]);
    w(['Analytical Gama          = ' smsim.f_(8, 3, p.PapaGama)]);
    w(['Analytical Nu            = ' smsim.f_(8, 3, p.PapaNu)]);
    w(['Analytical T0            = ' smsim.f_(8, 3, p.PapaT0)]);
    w(['Analytical Peak          = ' smsim.f_(8, 3, p.PapaPeak)]);
else
    w(['Analytical Flag is  OFF   =  ' smsim.i_(4, p.iPapaFlag)]);
end
w('');
w(['tpadl, tpadt, dt(sec)                     :' ' ' smsim.f_(9, 3, p.tpadl) ' ' smsim.f_(9, 3, p.tpadt) ' ' smsim.f_(9, 3, p.dt)]);
for i = 1:p.numberOfSites
    w(['For site' ' ' smsim.i_(exsim.site_w(3, i), i) ' ' 'siteLocation coordinates 1&2 = ' ' ' ...
        smsim.f_(8, 2, p.siteLocation(i, 1)) ' ' smsim.f_(8, 2, p.siteLocation(i, 2))]);
end
if p.move_site
    w('Site may have been moved to midpoint or end of surface projection of upper edge of fault');
end
end
