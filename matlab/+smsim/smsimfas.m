function a = smsimfas(freq, run)
%SMSIMFAS  Spectrum on a frequency array. Ports SMSIMFAS (spect_scale and const_am0_gsprd are in smsim.setup_run).
%   a = smsim.smsimfas(freq, run) is smsim.spect_amp on the array freq (Hz).
a = smsim.spect_amp(double(freq), run);
end
