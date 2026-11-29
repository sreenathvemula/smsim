function grid = get_npts_for_td_calcs(p, run)
%GET_NPTS_FOR_TD_CALCS  Number of samples, noise extent, window time scale and taper for one M and R. Ports get_npts_for_td_calcs.
%   grid = smsim.get_npts_for_td_calcs(p, run). The noise lasts durex (box window) or tw = f_te_xtnd*f_tb2te*durex
%   (exponential window), starts at tshift (at least the low-cut filter pad tfpad) and the series is padded to a power
%   of two of at least dur_fctr times the motion duration plus the start time and the pad. p is the Params, run the
%   struct of smsim.setup_run. grid has nstart, nstop, npw2 (1-based, the noise occupies samples nstart ... nstop of a
%   series of npw2 samples), te (s, 0 for the box window), ntaper, nmotion, tshift (s, the start time used), dursource,
%   durpath, durex. The index computations are in single and truncated to integers as in Fortran. p is not changed
%   (Fortran overwrites tshift in COMMON).
dt = single(p.dt);
[ds, dp, ~] = smsim.durex(p, run.scale, run.rmod);
ds = single(ds); dp = single(dp);
dex = ds + dp;
ntaper = 0;
if p.indxwind == 0
    if dex < dt
        smsim.fstop([smsim.ld_str(' durex (= ') smsim.ld_real(dex) smsim.ld_str(') < dt (= ') smsim.ld_real(dt) smsim.ld_str('); QUIT!!!')]);
    end
    nmotion = smsim.ifix(dex / dt);
    ntaper = smsim.ifix(single(p.taper) * single(nmotion));
    nmotion = smsim.wrap32(nmotion + ntaper);
    te = single(0);
else
    tb = dex;
    te = single(p.f_tb2te) * tb;
    tw = single(p.f_te_xtnd) * te;
    if tw < dt
        smsim.fstop([smsim.ld_str(' tw (= ') smsim.ld_real(tw) smsim.ld_str(') < dt (= ') smsim.ld_real(dt) smsim.ld_str('); QUIT!!!')]);
    end
    nmotion = smsim.ifix(tw / dt);
end
if p.fcut == 0
    tfpad = single(0);
else
    tfpad = single(1.5) * single(fix(p.norder / 2)) / single(p.fcut);   % Converse, USGS OFR 92-296A
end
tshift = single(p.tshift);
if tfpad > tshift, tshift = tfpad; end
nstart = smsim.ifix(tshift / dt + single(1));
nstop = smsim.wrap32(nstart + nmotion);
tsimdur = single(single(single(nstart) * dt + single(p.dur_fctr) * single(nmotion) * dt) + tfpad);
expo = smsim.ifix(smsim.log10f(tsimdur / dt + single(1)) / single(log10(2)));
npw2 = smsim.ifix(single(2 ^ expo));
if single(smsim.wrap32(npw2 - 1)) * dt < tsimdur
    npw2 = smsim.wrap32(2 * npw2);
end
grid = struct('nstart', nstart, 'nstop', nstop, 'npw2', npw2, 'te', double(te), 'ntaper', ntaper, ...
    'nmotion', nmotion, 'tshift', double(tshift), 'dursource', double(ds), 'durpath', double(dp), 'durex', double(dex));
end
