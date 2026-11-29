function p = read_params(path, tdflag)
%READ_PARAMS  Read an SMSIM params file into a Params struct. Ports get_params(f_params, tdflag).
%   tdflag true (default) reads the time-domain window and timing lines. tdflag false skips them and, when
%   osc_crrctn is 3 to 5, also loads the two Trms4osc pars files named in the params file (found as named, or
%   relative to the folder of the params file). Where Fortran stops with a message (wrong file date, bad nlines_f_ff
%   or itype_hcfilt, missing pars file) this prints the message and throws smsim:FortranStop:Params (or
%   :ParsFileMissing). An nslope that is not a multiple of 4 is reset with a printed message and a warning with
%   identifier smsim:read_params:nslope.
if nargin < 2, tdflag = true; end
path_in = char(path);
rd = smsim.Records.from_file(path_in);
p = smsim.Params();
date_correct = '02/25/21';

rd.skipcmnt();
date_in = smsim.trim_text(rd.read_a(20));
if ~strcmp(date_in, date_correct)
    smsim.fstop({' The program is stopping because you are using an outdated *.params file.', ...
        [' The parameters file you specified (' path_in ') has the date ' date_in], ...
        ['  The proper date is ' date_correct]}, 'params');
end

rd.skipcmnt();
p.title = deblank(rd.read_a(70));

rd.skipcmnt();
v = rd.read_numbers('rrrrr');
p.rho = v(1); p.beta = v(2); p.prtitn = v(3); p.rtp = v(4); p.fs = v(5);

rd.skipcmnt();
v = rd.read_numbers('irrrr');
p.numsource = v(1); p.pf_a = v(2); p.pd_a = v(3); p.pf_b = v(4); p.pd_b = v(5);

rd.skipcmnt();
v = rd.read_numbers('irrrrr');
p.istress_model = v(1); p.scoeff01 = v(2); p.scoeff02 = v(3); p.scoeff03 = v(4); p.scoeff04 = v(5); p.scoeff05 = v(6);
if p.istress_model == 1
    p.stressc = p.scoeff01; p.dlsdm = p.scoeff02; p.amagc = p.scoeff03; p.fbdfa = p.scoeff04;
end

rd.skipcmnt();
v = rd.read_numbers('rrrrrr');
p.c1_fa = v(1); p.c2_fa = v(2); p.amagc4fa = v(3); p.c1_eps = v(4); p.c2_eps = v(5); p.amagc4eps = v(6);
if p.numsource == 12
    if p.c2_eps == 0, p.mag4eps1 = -9.9; else, p.mag4eps1 = -p.c1_eps / p.c2_eps; end
end
if p.numsource >= 3 && p.numsource <= 10   % these sources do not use stress
    p.stressc = 0;
    p.dlsdm = 0;
end

% Finite-fault factor. mh_f_ff is the magnitude where the two log10(f_ff) lines intersect.
rd.skipcmnt();
v = rd.read_numbers('iirrrrr');
p.iflag_f_ff = v(1); p.nlines_f_ff = v(2); p.c1_log10_f_ff = v(3); p.c2_log10_f_ff = v(4);
p.c3_log10_f_ff = v(5); p.c4_log10_f_ff = v(6); p.dm_f_ff = v(7);
p = f_ff_transition(p);

rd.skipcmnt();
v = rd.read_numbers('i');
p.i_gsprd_option = v(1);

rd.skipcmnt();
v = rd.read_numbers('rrrrrr');
p.r1_dmb_gsprd = v(1); p.pgsprd_r_le_r1_lf = v(2); p.pgsprd_r_le_r1_hf = v(3); p.pgsprd_r_gt_r1 = v(4);
p.ft1_dmb_gsprd = v(5); p.ft2_dmb_gsprd = v(6);

rd.skipcmnt();
v = rd.read_numbers('r');
p.r_ref = v(1);
v = rd.read_numbers('i');
p.nsprd_segs = v(1);
if p.i_gsprd_option == 6
    v = rd.read_numbers('rrrr');
    p.g1_gsprd = v(1); p.rt_gsprd = v(2); p.g2_gsprd = v(3); p.grat_gsprd = v(4);
    % xi_gsprd is REAL: (g2 - g1)*alog(2.0)/alog(grat), alog(2.0) folded by the compiler, alog(grat) from the C runtime
    p.xi_gsprd = double((single(p.g2_gsprd) - single(p.g1_gsprd)) * single(log(2)) / smsim.logf(single(p.grat_gsprd)));
elseif p.i_gsprd_option == 7
    v = rd.read_numbers('rrr');
    p.g1_gsprd = v(1); p.rt_gsprd = v(2); p.g2_gsprd = v(3);
else
    seg = zeros(p.nsprd_segs, 4);
    for k = 1:p.nsprd_segs, seg(k, :) = rd.read_numbers('rrrr'); end
    p.rlow = seg(:, 1); p.a_s = seg(:, 2); p.b_s = seg(:, 3); p.m_s = seg(:, 4);
end

rd.skipcmnt();
v = rd.read_numbers(repmat('r', 1, 9));
p.fr1 = v(1); p.qr1 = v(2); p.s1 = v(3); p.ft1 = v(4); p.ft2 = v(5); p.fr2 = v(6); p.qr2 = v(7); p.s2 = v(8); p.c_q = v(9);

rd.skipcmnt();
v = rd.read_numbers('rr');
p.w_fa = v(1); p.w_fb = v(2);

rd.skipcmnt();
v = rd.read_numbers('i');
p.nknots = v(1);
knots = zeros(p.nknots, 2);
for k = 1:p.nknots, knots(k, :) = rd.read_numbers('rr'); end
p.rdur = knots(:, 1); p.dur = knots(:, 2);
v = rd.read_numbers('r');
p.slast = v(1);

rd.skipcmnt();
v = rd.read_numbers('i');
p.namps = v(1);
amps = zeros(p.namps, 2);
for k = 1:p.namps, amps(k, :) = rd.read_numbers('rr'); end
p.famp = amps(:, 1); p.amp = amps(:, 2);

rd.skipcmnt();
v = rd.read_numbers('rrrr');
p.fm = v(1); p.akappa = v(2); p.dkappadmag = v(3); p.amagkref = v(4);

% Low-cut filter: nslope is forced to 4, 8, 12, ... (acausal filter, two passes of order nslope/2).
rd.skipcmnt();
v = rd.read_numbers('ri');
p.fcut = v(1);
nslope_in = v(2);
if nslope_in < 4
    p.nslope = 4;
    fprintf(' !!! nslope < 4; resetting it to 4\n');
    warning('smsim:read_params:nslope', 'nslope < 4; resetting it to 4');
else
    p.nslope = 4 * fix(nslope_in / 4);
    if p.nslope ~= nslope_in
        fprintf(' !!! nslope not 4, 8, 12, etc; resetting to  %2d\n', p.nslope);
        warning('smsim:read_params:nslope', 'nslope not 4, 8, 12, etc; resetting to %d', p.nslope);
    end
end
p.norder = floor(p.nslope / 2);

rd.skipcmnt();
v = rd.read_numbers('irrr');
p.itype_hcfilt = v(1); p.fhc1 = v(2); p.fhc2 = v(3); p.eta_hcfilt = v(4);
if ~any(p.itype_hcfilt == [0 1 2])
    smsim.fstop({' ERROR: itype_hcfilt /= 0, 1, or 2; QUITTING!!'}, 'params');
end

rd.skipcmnt();
v = rd.read_numbers('rrri');
p.zup = v(1); p.eps_int = v(2); p.amp_cutoff = v(3); p.osc_crrctn = v(4);

% Names of the Trms4osc pars files: character*200, read with '(a)' and trimmed.
rd.skipcmnt();
p.wna_trms4osc_pars_file_name = smsim.trim_text(rd.read_a(200));
rd.skipcmnt();
p.ena_trms4osc_pars_file_name = smsim.trim_text(rd.read_a(200));

if ~tdflag && p.osc_crrctn >= 3 && p.osc_crrctn <= 5
    params_dir = fileparts(path_in);
    whichs = {'wna', 'ena'};
    for k = 1:2
        name = p.([whichs{k} '_trms4osc_pars_file_name']);
        f = resolve_pars_file(name, params_dir);
        if isempty(f)
            smsim.fstop({[' ******* ' upper(whichs{k}) ' Trms4Osc Coefficient file ' name ' DOES NOT EXIST, QUIT!!!!!!!']}, 'parsfile');
        end
        p.(['bt12' whichs{k}]) = smsim.read_bt12(f);
    end
end

if tdflag
    rd.skipcmnt();
    v = rd.read_numbers('irrrrr');
    p.indxwind = v(1); p.taper = v(2); p.eps_w = v(3); p.eta_w = v(4); p.f_tb2te = v(5); p.f_te_xtnd = v(6);
    rd.skipcmnt();
    v = rd.read_numbers('rrrrii');
    p.dur_fctr = v(1); p.dt = v(2); p.tshift = v(3); p.seed = v(4); p.nsims = v(5); p.iran_type = v(6);
end
end

function f = resolve_pars_file(name, params_dir)
% Fortran opens the name as given (relative to the current folder). Also try the folder of the params file,
% so a run does not depend on the working directory.
f = '';
if isfile(name)
    f = name;
elseif isempty(regexp(name, '^([A-Za-z]:|[\\/])', 'once')) && ~isempty(params_dir) && isfile(fullfile(params_dir, name))
    f = fullfile(params_dir, name);
end
end

function p = f_ff_transition(p)
% Set mh_f_ff and the transition coefficients that follow from nlines_f_ff, in single precision in the order of the
% Fortran statements: c3t_f_ff is a difference of nearly equal terms (about 5e-9), so its printed value depends on the
% rounding of each step.
S = @single;
c1 = S(p.c1_log10_f_ff); c2 = S(p.c2_log10_f_ff); c3 = S(p.c3_log10_f_ff); c4 = S(p.c4_log10_f_ff); dm = S(p.dm_f_ff);
n = p.nlines_f_ff;
if n == 0
    p.mh_f_ff = 0;   % no f_ff
elseif n == 1
    p.mh_f_ff = double(S(99.9));
elseif n == 2 || n == 3 || n == 999
    mh = (c1 - c3) / (c4 - c2);
    p.mh_f_ff = double(mh);
    if n == 3
        % Cubic transition over magnitude range dm centred on mh_f_ff.
        half = S(0.5);
        m1t = mh - half * dm;
        m2t = mh + half * dm;
        c1mod = c1 + c2 * m1t;
        c3mod = c3 + c4 * m2t;
        delta_a = c3mod - c1mod;
        delta_b = c4 - c2;
        two = S(2);
        dm2 = dm * dm;   % dm_f_ff**2.0
        p.m1t_f_ff = double(m1t); p.m2t_f_ff = double(m2t);
        p.c0t_f_ff = double(c1mod);
        p.c1t_f_ff = double(c2);
        p.c2t_f_ff = double(two * delta_a / dm2 - half * (S(3) * c2 + c4) / dm);
        p.c3t_f_ff = double(half * (delta_b - two * (delta_a / dm - c2)) / dm2);
    elseif n == 999
        p.m1t_f_ff = double(dm);   % actually hrat for this case (see rmod_calc)
    end
elseif n == 1000
    p.mh_f_ff = double(dm);
else
    smsim.fstop({[' nlines_f_ff =  ' sprintf('%4d', n) ' is not a valid entry; QUITTING!!!']}, 'params');
end
end
