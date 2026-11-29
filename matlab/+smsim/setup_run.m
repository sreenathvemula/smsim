function run = setup_run(p, amag, r, varargin)
%SETUP_RUN  Compute the per-run state: rmod and f_ff, source scaling and the frequency-independent factor.
%   run = smsim.setup_run(p, amag, r, Name, Value, ...). Follows the driver order: rmod_calc, spect_scale,
%   const_am0_gsprd. Options (Name-Value, defaults as in spectrum.setup_run): 'rjb' (default r), 'rrup' (default r),
%   'h4rjb2rrup' (0), 'iaorins' (1), 'idva' (2), 'fosc' (0), 'damp' (0), 'prev_stress' (0, the stress left in COMMON
%   by the previous run, only used when istress_model has no branch). The defaults iaorins = 1, idva = 2 are the
%   a_ts_drvr values (acceleration of ground motion). gm_rv_drvr uses iaorins = 2 with idva = 0.
%   The RunState struct replaces the COMMON values: params, amag, r, rjb, h4rjb2rrup, rrup, f_ff, rmod,
%   scale (SourceScale), gs (const, freq_indep_factor, gsprd, slope), iaorins, idva, fosc, damp.
%   Fortran drivers set r (the distance the params file expects, usually Rrup). a_ts_drvr and gm_rv_drvr never set
%   rrup, so rrup is 0 there (pass 'rrup', 0); rrup defaults to r here. rrup matters only for i_gsprd_option 7 and
%   for fr1 = -1. Ports spectrum.setup_run.
opt = struct('rjb', [], 'rrup', [], 'h4rjb2rrup', 0.0, 'iaorins', 1, 'idva', 2, 'fosc', 0.0, 'damp', 0.0, 'prev_stress', 0.0);
for k = 1:2:numel(varargin)
    if ~isfield(opt, varargin{k}), error('smsim:setup_run:option', 'unknown option %s', varargin{k}); end
    opt.(varargin{k}) = varargin{k + 1};
end
if isempty(opt.rjb), opt.rjb = r; end
if isempty(opt.rrup), opt.rrup = r; end
[rmod, f_ff] = smsim.rmod_calc(r, amag, p);
scale = smsim.spect_scale(p, amag, opt.prev_stress);
gs = smsim.const_am0_gsprd(p, scale.am0, amag, rmod, opt.rrup);
run = struct('params', p, 'amag', amag, 'r', r, 'rjb', opt.rjb, 'h4rjb2rrup', opt.h4rjb2rrup, 'rrup', opt.rrup, ...
    'f_ff', f_ff, 'rmod', rmod, 'scale', scale, 'gs', gs, 'iaorins', opt.iaorins, 'idva', opt.idva, ...
    'fosc', opt.fosc, 'damp', opt.damp);
end
