function y = bt12osc_eval_eq(per_dex, damp, c1, c2, c3, c4, c5, c6, c7, twopi)
%BT12OSC_EVAL_EQ  Drms/Dex = F * bt12osc for eta = per_dex = oscillator period / Dex. Ports bt12osc_eval_eq.
%   c1 = A, c2 = B, c3 = 2, c4 = eps, c5 = alpha, c6 = n, c7 = delta (Boore and Thompson 2012). REAL arithmetic in the
%   Fortran order with powf of the C runtime (smsim.rv_bt12osc_eval_eq); damping 0 gives an infinite factor. Returns a
%   double that holds the single. twopi defaults to the smsim.fi value.
if nargin < 10, c = smsim.constants(); twopi = c.TWOPI; end
y = double(smsim.rv_bt12osc_eval_eq(per_dex, damp, c1, c2, c3, c4, c5, c6, c7, twopi));
end
