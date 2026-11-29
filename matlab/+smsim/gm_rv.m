function [res, run] = gm_rv(run, fup, perosc, common, dur4n_block)
%GM_RV  Motion measure set by run.iaorins and run.idva (1: PGD/PGV/PGA, 2: oscillator). Ports gm_rv.
%   [res, run] = smsim.gm_rv(run, fup, perosc, common, dur4n_block). Sets fosc = 1/perosc for iaorins 2, the WWSSN
%   value for iaorins 3, 1 otherwise, and idva = 0 for iaorins > 1, then calls smsim.get_motion. spect_scale and
%   const_am0_gsprd are already done in smsim.setup_run. res.gmsim is the DK80 peak value (cm, cm/s, cm/s^2, or the
%   pseudo-velocity cm/s for an oscillator).
%   The spectrum calls inside get_motion overwrite r_ref (gsprd option 2) or r1_dmb_gsprd (option 1) in the
%   parameters, as gsprd_freq does to COMMON in Fortran. MATLAB structs are values, so the second output is the run
%   with those parameters updated: take p = run.params from it where Python keeps using the same Params object.
%   The second output keeps the iaorins, idva and fosc that the caller passed in.
if nargin < 3 || isempty(perosc), perosc = 0.0; end
if nargin < 4, common = []; end
if nargin < 5, dur4n_block = false; end
fosc = 1.0;
if run.iaorins == 2
    fosc = double(single(1.0) / single(perosc));   % perosc = 0 gives an infinite frequency
elseif run.iaorins == 3
    fosc = 0.5 * (1.0 / 1.0 + 1.0 / 0.75);
end
idva = run.idva;
if run.iaorins > 1, idva = 0; end
run2 = run; run2.fosc = fosc; run2.idva = idva;
res = smsim.get_motion(run2, fup, perosc, common, dur4n_block);
run = smsim.gsprd_freq_side_effects(run);
end
