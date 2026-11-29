function writeacc(fid, total_wave, npts, peak_value, isim, isite, hypo_distance, fault_distance, fpar, dt)
%WRITEACC  Acceleration time series file. Ports writeAcc. fid is open for text writing, dt (s) the COMMON value (single).
F = @single;
dt = F(dt);
w = @(t) fprintf(fid, '%s\n', t);
w('**********************************************');
w('*******  Acceleration Time Series ************');
w(['*** Site #' smsim.i_(exsim.site_w(4, isite), isite)]);
w(['*** trial ' smsim.i_(4, isim)]);
w(['Input Parameters file =  ' exsim.fpar_(fpar)]);
w([smsim.i_(6, npts) ' samples']);
w(['dt: ' smsim.f_(6, 3, dt) ' sec']);
w('data format: (1x,f8.3,1p,2x,e11.4)');
w(['maximum absolute acceleration:' smsim.f_(7, 2, peak_value)]);
w(['fault Dis.(km)=' smsim.f_(8, 2, fault_distance)]);
w(['Hypo  Dis.(km)=' smsim.f_(8, 2, hypo_distance)]);
w('  time(s) acc(cm/s**2)');
t = F((0:npts - 1)') * dt;
v = F(total_wave(1:npts));
lines = cell(npts, 1);
for k = 1:npts
    lines{k} = [' ' smsim.f_(8, 3, t(k)) '  ' smsim.es_(11, 4, v(k))];
end
if npts > 0, fprintf(fid, '%s\n', lines{:}); end
end
