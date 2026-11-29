function y = rv_bt12osc_eval_eq(per_dex, damp, c1, c2, c3, c4, c5, c6, c7, twopi)
%RV_BT12OSC_EVAL_EQ  Drms/Dex = F * bt12osc for eta = per_dex, in REAL arithmetic as in Fortran. Ports bt12osc_eval_eq.
%   Same quantity as smsim.bt12osc_eval_eq, but every operation is single in the Fortran order and the powers use
%   powf of the C runtime, so the value equals the Fortran value bit for bit. Returns a single.
F = @single;
eta = F(per_dex); damp = F(damp); twopi = F(twopi);
c1 = F(c1); c2 = F(c2); c3 = F(c3); c4 = F(c4); c5 = F(c5); c6 = F(c6); c7 = F(c7);
p3 = smsim.powf(eta, c3);
f = c1 + c2 * (F(1.0) - p3) / (F(1.0) + p3);
bt12osc = F(1.0) + c4 * (F(1.0) / (twopi * damp)) * smsim.powf(eta / (F(1.0) + c5 * smsim.powf(eta, c6)), c7);
y = f * bt12osc;
end
