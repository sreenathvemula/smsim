function a = rv_spect_double(f, run)
%RV_SPECT_DOUBLE  Fourier spectral amplitude A(f) of spect_amp in double precision, vectorised over f (Hz).
%   Product of the double factors of smsim.components and the instrument term of smsim.instrument_response. No
%   single-precision emulation and no C-runtime calls per element. Same quantity as smsim.spect_amp (agreement 1e-6).
c = smsim.constants();
f = double(f);
cc = smsim.components(f, run);
[h, idva] = smsim.instrument_response(f, run.iaorins, run.idva, run.fosc, run.damp, false);
a = h .* (c.TWOPI * f) .^ idva .* run.gs.freq_indep_factor .* cc.buttrlcf .* cc.high_cut_filter .* cc.spect_shape ...
    .* cc.crustal_amp_factor .* cc.dimin .* cc.gsprd_freq;
end
