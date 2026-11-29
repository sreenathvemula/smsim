function res = get_motion(run, fup, perosc, common, dur4n_block)
%GET_MOTION  Peak ground motion or oscillator response by random-vibration theory. Ports get_motion.
%   res = smsim.get_motion(run, fup, perosc, common, dur4n_block). run is the struct of smsim.setup_run with iaorins,
%   idva, fosc and damp set. perosc is the oscillator period (s, default 0). common is an smsim.RvCommon that keeps the
%   values Fortran leaves in COMMON between calls (default none). dur4n_block false runs the Fortran as shipped
%   (iflag = 0, the dur4n fields are ynull), true runs the block that iflag = 0 switches off. The four spectral moments
%   (smsim.amom_rv) come from odeint; the rest is smsim.motion_from_moments. res has the fields of smsim.rv_result.
if nargin < 3 || isempty(perosc), perosc = 0.0; end
if nargin < 4, common = []; end
if nargin < 5, dur4n_block = false; end
p = run.params;
moments = zeros(1, 4);
orders = [0 1 2 4];
for k = 1:4
    moments(k) = smsim.amom_rv(orders(k), run, fup, p.eps_int);
end
res = smsim.motion_from_moments(run, perosc, moments(1), moments(2), moments(3), moments(4), common, dur4n_block);
end
