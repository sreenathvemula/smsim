function fk = rv_break_freqs(run)
%RV_BREAK_FREQS  Frequencies (Hz) at which a factor of the spectrum has a kink besides the table knots and corner frequencies: the
%   transitions of the spreading and of Q (as python/smsim/fast/spectrum.py break_frequencies). run is a smsim.setup_run struct.
p = run.params;
fk = [];
opt = p.i_gsprd_option;
if opt == 2
    fk = [p.ft1_dmb_gsprd p.ft2_dmb_gsprd];
elseif opt == 1
    fk = [1.0 3.162];
elseif opt == 3
    fk = [2.0, 2.0 * 10.0 ^ (40.0 / 57.2)];
    if 30.0 < run.rmod && run.rmod < 70.0, fk(end + 1) = 2.0 * 10.0 ^ ((70.0 - run.rmod) / 57.2); end
elseif opt == 4 || opt == 5
    fk = [1.0, 10.0 ^ (1.0 / 1.429)];
end
if p.fr1 >= 0.0, fk = [fk p.ft1 p.ft2]; end
end
