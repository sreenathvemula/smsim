function amag = writepsa_fa(fid, freq, average_pga, average_pgv, min_pga, max_pga, average_psa, nfreq, nsims, damp, amag, isitecoordflag, site_lat, site_lon, depth, r, azimuth, fault_distance, average_fa, isite, hypo_distance, n_hypocenters, fpar, nl, nw) %#ok<INUSD>
%WRITEPSA_FA  Average PSA and Fourier spectrum file of one site. Ports writePSA_FA.
%   Returns amag rounded to one decimal, which Fortran stores back in the caller's variable (amag = anint(amag*10)/10) and
%   the main program goes on to use. hypo_distance, nl and nw are arguments that the Fortran routine does not use.
F = @single;
twopi = F(2) * smsim.f32_pi();
w = @(t) fprintf(fid, '%s\n', t);
w('**********************************************');
w(exsim.fmt_('(a, 1x,i5, a, 1x,i4, a)', '*******  Average PSA and Fourier spectrum over ', int32(nsims), ...
    ' simulations and ', int32(n_hypocenters), ' hypocenters *******'));
w(['*******     Site #' smsim.i_(exsim.site_w(4, isite), isite)]);
w(['damping: ' smsim.i_(3, smsim.ifix(F(damp))) '%']);
w([smsim.i_(4, nfreq) ' samples']);
amag = exsim.anint10(amag);
w(['Mag.                               = ' smsim.f_(8, 2, amag)]);
w(['Type of site location (1=lat,long; 2=R,Az; 3=N,E): ' smsim.i_(1, isitecoordflag)]);
w(exsim.fmt_('(a,2(1x,es10.3))', 'Site coordinates: ', F(site_lat), F(site_lon)));
w(['depth                              = ' smsim.f_(8, 2, depth)]);
w(['distance from fault origin to site = ' smsim.f_(8, 2, r)]);
w(['azimuth from fault origin to site  = ' smsim.f_(8, 2, azimuth)]);
w(['fault Dis.(km)                     = ' smsim.f_(8, 2, fault_distance)]);
w(['Input Parameters file =  ' exsim.fpar_(fpar)]);
w(' data format: (1x,f10.3, 1p, 1x,e11.4, 5x,e11.4, 2x,e11.4, 1x,e11.4)');
w(exsim.fmt_('(3x,a, 5x,a, 1x,a, 1x,a, 1x,a, 3x,a, 8x,a, 8x,a)', 'freq(Hz)', 'per(s)', 'FAS(cm/sec)', ...
    'avgPSA(cm/s**2)', 'avgPSV(cm/s)', 'avgSD(cm)', 'minY', 'maxY'));
w(exsim.fmt_('(1x,f10.3, 8x,a3, 9x,a3, 1p, 13x,a3, 2x,e11.4, 9x,a3)', F(-1), 'NaN', 'NaN', 'NaN', F(average_pgv), 'NaN'));
w(exsim.fmt_('(1x,f10.3, 1x,f10.3, 9x,a3, 5x,es11.4, 10x,a3, 9x,a3, 1x,es11.4, 1x,es11.4)', F(999.9), F(0), 'NaN', ...
    F(average_pga), 'NaN', 'NaN', F(min_pga), F(max_pga)));
for i = 1:nfreq
    omega = twopi * F(freq(i));
    omega_sq = smsim.powf(omega, F(2));   % omega**2.0 is powf
    per = F(1) / F(freq(i));
    psa = F(average_psa(i));
    if average_fa(i) > 0
        w(exsim.fmt_('(1x,f10.3, 1x,f10.3, 1p, 1x,e11.4, 5x,e11.4, 2x,e11.4, 1x,e11.4)', F(freq(i)), per, ...
            F(average_fa(i)), psa, F(psa / omega), F(psa / omega_sq)));
    else
        w(exsim.fmt_('(1x,f10.3, 1x,f10.3, 9x,a3, 1p, 5x,e11.4, 1x,e11.4, 1x,e11.4)', F(freq(i)), per, 'NaN', ...
            psa, F(psa / omega), F(psa / omega_sq)));
    end
end
fprintf(fid, '\n\n');
end
