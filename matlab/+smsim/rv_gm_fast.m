function [res, run] = rv_gm_fast(run, fup, perosc, common)
%RV_GM_FAST  gm_rv with vectorised double-precision moments (smsim.rv_moments_fast) and peak factors (rv_cl68_fast,
%   rv_pf_fast): the fast path. Same inputs, outputs and Fortran side effects as smsim.gm_rv.
if nargin < 3 || isempty(perosc), perosc = 0.0; end
if nargin < 4, common = []; end
fosc = 1.0;
if run.iaorins == 2, fosc = 1 / perosc; elseif run.iaorins == 3, fosc = 0.5 * (1 / 1 + 1 / 0.75); end
idva = run.idva; if run.iaorins > 1, idva = 0; end
run2 = run; run2.fosc = fosc; run2.idva = idva;
m = smsim.rv_moments_fast(run2, fup);
res = smsim.motion_from_moments(run2, perosc, m(1), m(2), m(3), m(4), common, false, true);
run = smsim.gsprd_freq_side_effects(run);
end
