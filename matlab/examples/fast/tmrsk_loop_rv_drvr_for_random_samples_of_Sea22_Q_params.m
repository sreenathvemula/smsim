function tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params(ctl_name, workdir)
%TMRSK_LOOP_RV_DRVR_FOR_RANDOM_SAMPLES_OF_SEA22_Q_PARAMS  MATLAB equivalent of
%   FAST VERSION of examples/tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params.m: the loop core calls smsim.rv_gm_fast (smsim.fast.RvLoop), the text output is the exact code.
%   Same inputs and output files. Put matlab/examples/fast on the path before matlab/examples (or cd into it) to use it.
%   tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params.for: the random-vibration loop driver for the Stafford et al.
%   (Sea22) Q model, run for many samples of the Q parameters.
%   tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params(ctl_name, workdir) with the control file ctl_name (default
%   'tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params.ctl') in the folder workdir (default '.'). The control file
%   is that of tmrsk_loop_rv_drvr (revision date 03/03/23) with two changes. A line with the name of the sample file and a
%   line with the number of samples follow the name of the column file, and the line with the CY14 mechanism is absent
%   (the Fortran program never sets it, so it is zero and the strike-slip Ztor equation is used). The sample file is a csv
%   file with a header line and one line per sample, Q0, eta_a, eta_b, eta_g. For each period, magnitude, distance, k0
%   and stress the program computes the motion once per sample, with fr1 = -1, qr1 = Q0, s1 = eta_a, ft1 = eta_b,
%   ft2 = eta_g and fr2 = qr2 = s2 = 0, and writes one column line per sample. A stress from the params file leaves
%   stress_in at zero in the SKMRT lines of the summary file, as in Fortran. Where Fortran STOPs, the message is printed
%   and an MException with identifier smsim:FortranStop:Value is thrown after the files are closed.
if nargin < 1 || isempty(ctl_name), ctl_name = 'tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params.ctl'; end
if nargin < 2 || isempty(workdir), workdir = '.'; end
DATE_CTL_CORRECT = '03/03/23';
f_ctl = smsim.trim_text(char(ctl_name));
if is_abs(f_ctl), ctl_path = f_ctl; else, ctl_path = fullfile(workdir, f_ctl); end
if ~isfile(ctl_path)
    smsim.fstop(' ******* FILE DOES NOT EXIST, ENTER A VALID FILE NAME ******* ');
end
ctl = smsim.Records.from_file(ctl_path);
files = smsim.rv_Files();
cleanup = onCleanup(@() files.closeall()); %#ok<NASGU>
    function fid = openw(name)
        fid = files.open(fullfile(workdir, name));
    end
wr = @(fid, t) fprintf(fid, '%s\n', t);
ld = @(fid, varargin) fprintf(fid, '%s\n', smsim.ld_line(varargin{:}));
S = @single;

ctl.skipcmnt();
date_in = smsim.trim_text(ctl.read_a(30));
if ~strcmp(date_in, DATE_CTL_CORRECT)
    smsim.fstop([' The control file has the wrong date (' date_in '); the proper date is ' DATE_CTL_CORRECT newline ' STOP!']);
end
ctl.skipcmnt();
f_sum = smsim.trim_text(ctl.read_a(200));
ctl.skipcmnt();
message = smsim.trim_text(ctl.read_a(80));
ctl.skipcmnt();
f_params = smsim.trim_text(ctl.read_a(200));
if ~isfile(fullfile(workdir, f_params))
    smsim.fstop([' ******* PARAMS FILE ' f_params ' DOES NOT EXIST, QUITTING !!! ******* ']);
end
if strcmp(upper(f_sum), upper(f_params)), f_sum = [f_sum '.sum']; end %#ok<STCI>
nu_sum = openw(f_sum);
smsim.banner(nu_sum);
wr(nu_sum, [' Summary file: ' f_sum]);
wr(nu_sum, [' Control file: ' f_ctl]);
wr(nu_sum, message);
wr(nu_sum, [' Parameter file: ' f_params]);

ctl.skipcmnt();
f_col = smsim.trim_text(ctl.read_a(200));
if strcmp(upper(f_col), upper(f_params)), f_col = [f_col '.col']; end %#ok<STCI>

ctl.skipcmnt();
f_samples = smsim.trim_text(ctl.read_a(200));
if ~isfile(fullfile(workdir, f_samples))
    smsim.fstop([' ******* SAMPLES FILE ' f_samples ' DOES NOT EXIST, QUITTING !!! ******* ']);
end
sam = smsim.Records.from_file(fullfile(workdir, f_samples));
ctl.skipcmnt();
v = ctl.read_list('i'); nsamples = v{1};
sam.skip(1);
samples = zeros(nsamples, 4);
for k = 1:nsamples
    v = sam.read_list('ffff');
    samples(k, :) = [v{:}];
end

ctl.skipcmnt();
less_output = upper1(smsim.trim_text(ctl.read_a(200))) == 'Y';

ctl.skipcmnt();
tag_out = smsim.td_driver_text('tag_out_of', smsim.trim_text(ctl.read_a(10)));

ctl.skipcmnt();
v = ctl.read_list('f'); damp = v{1};

ctl.skipcmnt();
loop_order = smsim.trim_text(upper(ctl.read_a(10)));

ctl.skipcmnt();
v = ctl.read_list('i'); iperflag = v{1};
ctl.skipcmnt();
compute_pgv_pga = upper1(smsim.trim_text(ctl.read_a(200))) == 'Y';

if iperflag == 0
    ctl.skipcmnt();
    v = ctl.read_list('iff'); nper = v{1}; per_start = v{2}; per_stop = v{3};
    if per_start <= 0.0
        smsim.fstop(' per_start <= 0.0, which is not allowed for log-spaced periods. QUITTING');
    end
    per = smsim.td_logspace(per_start, per_stop, nper);
    if compute_pgv_pga
        per = [S(-1.0) S(0.0) per(:).'];
        nper = nper + 2;
    end
else
    ctl.skipcmnt();
    [nper, per] = ctl.read_count_list();
end
per = S(per(:)).';

ctl.skipcmnt();
v = ctl.read_list('i'); imagflag = v{1};
ctl.skipcmnt();
if imagflag == 1
    [nmag, amag_in] = ctl.read_count_list();
else
    v = ctl.read_list('fff');
    [nmag, amag_in] = smsim.td_linspace_m(v{1}, v{2}, v{3});
end
amag_in = S(amag_in(:)).';
wr(nu_sum, ' nmag, amag_in(1:nmag) = ');
c_ = num2cell(amag_in);
ld(nu_sum, int32(nmag), c_{:});

ctl.skipcmnt();
v = ctl.read_list('i'); ik0flag = v{1};
wr(nu_sum, smsim.ffmt('(a,1x,i4)', ' ik0flag = ', int32(ik0flag)));

wr(nu_sum, '');
ctl.skipcmnt();
if ik0flag < 0
    use_k0_from_params_file = true;
    nk0 = 1;
    ctl.skip(1);
    k0_in = [];
elseif ik0flag == 0
    v = ctl.read_list('iff'); nk0 = v{1}; k0_start = v{2}; k0_stop = v{3};
    wr(nu_sum, '');
    wr(nu_sum, ' log_spaced_k0, nk0, k0_start, k0_stop:');
    ld(nu_sum, true, int32(nk0), S(k0_start), S(k0_stop));
    if k0_start <= 0.0
        smsim.fstop(' k0_start <= 0.0, which is not allowed ; QUITTING');
    end
    use_k0_from_params_file = false;
    k0_in = smsim.td_logspace(k0_start, k0_stop, nk0);
else
    [nk0, k0_in] = ctl.read_count_list();
    wr(nu_sum, '');
    wr(nu_sum, ' nk0, (k0_in(ik0), ik0 = 1, nk0):');
    c_ = num2cell(S(k0_in(:)).');
    ld(nu_sum, int32(nk0), c_{:});
    wr(nu_sum, '');
    use_k0_from_params_file = false;
end

ctl.skipcmnt();
v = ctl.read_list('i'); idistflag = v{1};
if idistflag == 0
    ctl.skipcmnt();
    v = ctl.read_list('iff'); nr = v{1}; r_start = v{2}; r_stop = v{3};
    if r_start <= 0.0
        smsim.fstop(' r_start = 0.0, which is not allowed;  use a small nonzero number instead; QUITTING');
    end
    r_in = smsim.td_logspace(r_start, r_stop, nr);
else
    ctl.skipcmnt();
    [nr, r_in] = ctl.read_count_list();
end
r_in = S(r_in(:)).';

ctl.skipcmnt();
v = ctl.read_list('i'); case_h4 = v{1};
wr(nu_sum, '');
wr(nu_sum, smsim.ffmt('(a, 1x,i2)', ' case_h4rjb2rrup = ', int32(case_h4)));
wr(nu_sum, '');

mech = 0.0;   % never set in this program
ctl.skipcmnt();
v = ctl.read_list('fffffff'); m1 = v{1}; h1 = v{2}; c1 = v{3}; c2 = v{4}; c3 = v{5}; m2 = v{6}; h2 = v{7};
wr(nu_sum, '');
wr(nu_sum, smsim.ffmt('(a, 7(1x,es10.3))', ' m1, h1, c1, c2, c3, m2, h2 = ', m1, h1, c1, c2, c3, m2, h2));
wr(nu_sum, '');

ctl.skipcmnt();
v = ctl.read_list('i'); istressflag = v{1};
ctl.skipcmnt();
stress_start = 0.0; stress_stop = 0.0;
if istressflag < 0
    use_stress_from_params_file = true;
    nstress = 1;
    stress_in = 0.0;   % never set in this program (zero in Fortran)
elseif istressflag == 0
    v = ctl.read_list('iff'); nstress = v{1}; stress_start = v{2}; stress_stop = v{3};
    if stress_start <= 0.0
        smsim.fstop(' stress_start <= 0.0, which is not allowed ; QUITTING');
    end
    stress_in = [];
    use_stress_from_params_file = false;
else
    [nstress, stress_in] = ctl.read_count_list();
    wr(nu_sum, '');
    wr(nu_sum, ' DEBUG: nstress, stress_in:');
    for i = 1:nstress
        ld(nu_sum, int32(nstress), S(stress_in(i)));
    end
    wr(nu_sum, '');
    use_stress_from_params_file = false;
end

wr(nu_sum, ' *** Results computed using tmrsk_loop_rv_drvr ***');
[date, time_start] = smsim.date_and_time();
dl = smsim.td_driver_text('date_lines', date, time_start);
wr(nu_sum, '');
wr(nu_sum, dl{1});
wr(nu_sum, dl{2});
wr(nu_sum, '');
t_begin = tic;

p = smsim.read_params(fullfile(workdir, f_params), false);
smsim.write_params(nu_sum, p, false);

if use_k0_from_params_file
    nk0 = 1;
    k0_in = S(p.akappa);
    wr(nu_sum, smsim.ffmt('(1x,a, 1x,i3, 1x,f6.4)', ' Obtain k0 from params file; nk0, k0 = ', int32(nk0), k0_in(1)));
end

wr(nu_sum, '');
wr(nu_sum, ' DEBUG: After call get_params: numsource, stressc = ');
ld(nu_sum, int32(p.numsource), p.stressc);
if ~use_stress_from_params_file
    wr(nu_sum, ' DEBUG: nstress, stress_in:');
    for i = 1:nstress
        ld(nu_sum, int32(nstress), S(stress_in(i)));
    end
end
wr(nu_sum, '');

wr(nu_sum, smsim.ffmt('(a, 1x,l1)', ' use_stress_from_params_file = ', use_stress_from_params_file));

if ~use_stress_from_params_file
    if 2 < p.numsource && p.numsource < 11
        smsim.fstop(smsim.ffmt('(a,1x,i2,a)', ' Cannot specify stress for source number ', int32(p.numsource), '; QUITTING'));
    elseif istressflag == 0
        stress_in = smsim.td_logspace(stress_start, stress_stop, nstress);
    else
        wr(nu_sum, ' stressc /= 0.0, istressflag /= 0,  so stress_in has been entered from the control file.');
    end
    wr(nu_sum, '');
    wr(nu_sum, smsim.ffmt('(3x,a, 4x,a)', 'i', 'stress_in'));
    for i = 1:nstress
        wr(nu_sum, smsim.ffmt('(1x,i3, 1x,es12.5)', int32(i), S(stress_in(i))));
    end
    wr(nu_sum, '');
end

nu_col = openw(f_col);
wr(nu_col, [' Parameter file: ' f_params]);
smsim.td_loop_helpers('write_case_h4', nu_col, case_h4, m1, h1, c1, c2, c3, m2, h2);
smsim.rv_write_col_header(nu_col, tag_out, less_output, true);

wr(nu_sum, '');
wr(nu_sum, 'nper, nmag, nr, nstress, nk0 =');
ld(nu_sum, int32(nper), int32(nmag), int32(nr), int32(nstress), int32(nk0));

st = smsim.fast.RvLoop(p, damp, less_output, nu_col, nu_sum, samples);

    function set_k0(ik0_)
        st.p.akappa = double(k0_in(ik0_));
        st.p.dkappadmag = 0.0;
        st.p.amagkref = 0.0;
        st.fup = smsim.rv_get_fup_write(nu_sum, st.p.fm, st.p.akappa, st.p.amp_cutoff);
    end
    function set_stress(is_)
        if ~use_stress_from_params_file
            st.p = smsim.td_loop_helpers('stress_from_control', st.p, stress_in(is_));
        end
    end
    function hh_ = h_of(am_, rj_)
        hh_ = double(S(smsim.h4rjb2rrup_f(S(rj_), S(am_), case_h4, mech, m1, h1, m2, h2, c1, c2, c3)));
        wr(nu_sum, '');
        wr(nu_sum, ' case_h4rjb2rrup, h4rjb2rrup = ');
        ld(nu_sum, int32(case_h4), hh_);
    end
    function [am_, rj_, hh_] = point(imag_, ir_, skmrt_, extra_c_)
        am_ = amag_in(imag_); rj_ = r_in(ir_);
        hh_ = h_of(am_, rj_);
        if skmrt_, wr(nu_sum, ''); end
        st.prepare(am_, rj_, hh_);
        if extra_c_
            wr(nu_sum, 'c1_log10_f_ff, c2_log10_f_ff, mh_f_ff, c3_log10_f_ff, c4_log10_f_ff');
            ld(nu_sum, st.p.c1_log10_f_ff, st.p.c2_log10_f_ff, st.p.mh_f_ff, st.p.c3_log10_f_ff, st.p.c4_log10_f_ff);
        end
    end
    function run_core(ip_, am_, is_, before_after_)
        po_ = per(ip_);
        if before_after_
            wr(nu_sum, '');
            wr(nu_sum, ' Before call to core: perosc, amag, rmod, stress_in, stressc, akappa, fup = ');
            ld(nu_sum, po_, am_, st.rmod, stress_in(is_), st.p.stressc, st.p.akappa, st.fup);
        else
            wr(nu_sum, ' perosc, amag, rmod, stressc, akappa, fup = ');
            ld(nu_sum, po_, am_, st.rmod, st.p.stressc, st.p.akappa, st.fup);
        end
        st.point(po_);
        if before_after_
            wr(nu_sum, '');
            wr(nu_sum, ' After call to core: perosc, amag, rmod, stress_in, stressc, akappa, fup = ');
            ld(nu_sum, po_, am_, st.rmod, stress_in(is_), st.p.stressc, st.p.akappa, st.fup);
        end
    end

    function ok = run_block(ip1_, ip2_, am_, is_)
        %RUN_BLOCK  run_core for the periods ip1_ to ip2_ at once (SKMRT order): the same summary lines, from the values that
        %   every point shares, and the column lines of st.block. false, with nothing written, if st.block declines.
        ok = false;
        blk_ = st.block(per(ip1_:ip2_));
        if isempty(blk_), return, end
        c1_ = smsim.ld_line(am_, st.rmod, stress_in(is_), st.p.stressc, st.p.akappa, st.fup);
        c2_ = smsim.ld_line(st.amag, st.rjb, st.rrup, st.rrup, st.f_ff, st.rmod, blk_.stress);
        ldd_ = smsim.ld_real(st.damp);
        nb_ = ip2_ - ip1_ + 1;
        out_ = cell(1, nb_);
        for k_ = 1:nb_
            lp_ = smsim.ld_real(per(ip1_ + k_ - 1));
            out_{k_} = [newline ' Before call to core: perosc, amag, rmod, stress_in, stressc, akappa, fup = ' newline lp_ c1_ newline ...
                newline ' damp, perosc, amag, rjb, rrup, r, f_ff, rmod, stress = ' newline ldd_ lp_ c2_ newline ...
                newline ' After call to core: perosc, amag, rmod, stress_in, stressc, akappa, fup = ' newline lp_ c1_ newline];
        end
        fprintf(nu_sum, '%s', [out_{:}]);
        st.commit(blk_);
        ok = true;
    end

switch loop_order
    case 'KTMRS'
        for ik0 = 1:nk0
            set_k0(ik0);
            for ip = 1:nper
                for imag = 1:nmag
                    for ir = 1:nr
                        [amag, rjb, h] = point(imag, ir, false, false);
                        for istress = 1:nstress
                            set_stress(istress);
                            st.prepare(amag, rjb, h);
                            run_core(ip, amag, istress, false);
                        end
                    end
                end
            end
        end
    case 'SKTMR'
        for istress = 1:nstress
            set_stress(istress);
            for ik0 = 1:nk0
                set_k0(ik0);
                for ip = 1:nper
                    for imag = 1:nmag
                        for ir = 1:nr
                            amag = point(imag, ir, false, false);
                            run_core(ip, amag, istress, false);
                        end
                    end
                end
            end
        end
    case 'SKTRM'
        for istress = 1:nstress
            set_stress(istress);
            for ik0 = 1:nk0
                set_k0(ik0);
                for ip = 1:nper
                    for ir = 1:nr
                        for imag = 1:nmag
                            amag = point(imag, ir, false, true);
                            run_core(ip, amag, istress, false);
                        end
                    end
                end
            end
        end
    case 'STKMR'
        for istress = 1:nstress
            set_stress(istress);
            for ip = 1:nper
                for ik0 = 1:nk0
                    set_k0(ik0);
                    for imag = 1:nmag
                        for ir = 1:nr
                            amag = point(imag, ir, false, false);
                            run_core(ip, amag, istress, false);
                        end
                    end
                end
            end
        end
    case 'SKMRT'
        wr(nu_sum, '');
        wr(nu_sum, ' Start SKMRT loop');
        wr(nu_sum, '');
        for istress = 1:nstress
            set_stress(istress);
            for ik0 = 1:nk0
                set_k0(ik0);
                for imag = 1:nmag
                    for ir = 1:nr
                        amag = amag_in(imag); rjb = r_in(ir);
                        h = h_of(amag, rjb);
                        wr(nu_sum, '');
                        st.prepare(amag, rjb, h);
                        ip = 1;
                        while ip <= nper
                            ie = ip;   % the run of oscillator periods from ip: computed at once when the batch code accepts them
                            if per(ip) >= -1 && per(ip) < Inf   % an oscillator, PGV or PGA
                                while ie < nper && per(ie + 1) >= -1 && per(ie + 1) < Inf, ie = ie + 1; end
                                if run_block(ip, ie, amag, istress), ip = ie + 1; continue, end
                                % the first point may change the parameters (stress, gsprd): run it, then try the rest once more
                                run_core(ip, amag, istress, true); ip = ip + 1;
                                if ip <= ie && run_block(ip, ie, amag, istress), ip = ie + 1; continue, end
                            end
                            for ipp = ip:ie, run_core(ipp, amag, istress, true); end
                            ip = ie + 1;
                        end
                    end
                end
            end
        end
    otherwise
        smsim.fstop([' Loop order string ' loop_order ' not valid; QUITTING']);
end

wr(nu_sum, '');
wr(nu_sum, smsim.ffmt('(a,1x,1pe10.3)', ' Total elapsed time (sec): ', toc(t_begin)));
end

function tf = is_abs(f)
tf = ~isempty(f) && (f(1) == '/' || f(1) == '\' || (numel(f) > 1 && f(2) == ':'));
end

function c = upper1(s)
if isempty(s), c = ' '; else, c = upper(s(1)); end
end
