function TSKfromLoop_MRfromFile_rv_drvr(ctl_name, workdir)
%TSKFROMLOOP_MRFROMFILE_RV_DRVR  MATLAB equivalent of TSKfromLoop.MRfromFile.rv_drvr.for: PGV, PGA and response spectra by
%   FAST VERSION of examples/TSKfromLoop_MRfromFile_rv_drvr.m: the loop core calls smsim.rv_gm_fast (smsim.fast.RvLoop), the text output is the exact code.
%   Same inputs and output files. Put matlab/examples/fast on the path before matlab/examples (or cd into it) to use it.
%   random-vibration theory, with the magnitude and distance pairs read from a file and loops over period, kappa_0 and stress.
%   TSKfromLoop_MRfromFile_rv_drvr(ctl_name, workdir) with the control file ctl_name (default
%   'TSKfromLoop.MRfromFile.rv_drvr.ctl') in the folder workdir (default '.'). The control file is that of the Fortran
%   program (revision date 03/02/23): the summary file name, a comment, the params file, the column file, the subset-output
%   flag, the column tag, damping, the file with M and R (a header line, then one M R pair per record), the loop order (KST,
%   KTS, SKT, STK, TKS or TSK), periods, k0 values, the Rjb-to-Rrup case and the stress values. File names in it are
%   relative to workdir. The program writes the summary file (with the write_params echo of the params file) and the column
%   file in the Fortran formats. Where Fortran STOPs, the message is printed and an MException with identifier
%   smsim:FortranStop:Value is thrown after the files are closed. A missing M and R file is created empty, as Fortran's
%   open(status='unknown') does, and the read of its header line then fails with smsim:Records:eof (a Fortran run-time
%   error). The function has an underscore in its name because the Fortran name has dots.
if nargin < 1 || isempty(ctl_name), ctl_name = 'TSKfromLoop.MRfromFile.rv_drvr.ctl'; end
if nargin < 2 || isempty(workdir), workdir = '.'; end
DATE_CTL_CORRECT = '03/02/23';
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
less_output = upper1(smsim.trim_text(ctl.read_a(200))) == 'Y';

ctl.skipcmnt();
tag_out = smsim.td_driver_text('tag_out_of', smsim.trim_text(ctl.read_a(10)));

ctl.skipcmnt();
v = ctl.read_list('f'); damp = v{1};

ctl.skipcmnt();
mr_file = smsim.trim_text(ctl.read_a(200));
wr(nu_sum, [' MRfile: ' mr_file]);

ctl.skipcmnt();
loop_order = smsim.trim_text(upper(ctl.read_a(10)));

ctl.skipcmnt();
v = ctl.read_list('i'); iperflag = v{1};
wr(nu_sum, smsim.ffmt('(a,1x,i4)', ' iperflag = ', int32(iperflag)));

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
wr(nu_sum, smsim.ffmt('(a,1x,i4)', ' nper = ', int32(nper)));
for iper = 1:nper
    ld(nu_sum, int32(iper), per(iper));
end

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
v = ctl.read_list('i'); case_h4 = v{1};
wr(nu_sum, '');
wr(nu_sum, smsim.ffmt('(a, 1x,i2)', ' case_h4rjb2rrup = ', int32(case_h4)));
wr(nu_sum, '');

ctl.skipcmnt();
v = ctl.read_list('f'); mech = v{1};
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
    stress_in = S(-99.9);
    wr(nu_sum, '');
    wr(nu_sum, ' DEBUG: In read ctl, istressflag, nstress:');
    ld(nu_sum, int32(istressflag), int32(nstress));
    wr(nu_sum, '');
elseif istressflag == 0
    v = ctl.read_list('iff'); nstress = v{1}; stress_start = v{2}; stress_stop = v{3};
    wr(nu_sum, ' nstress, stress_start, stress_stop=');
    ld(nu_sum, int32(nstress), S(stress_start), S(stress_stop));
    if stress_start <= 0.0
        smsim.fstop(' stress_start <= 0.0, which is not allowed ; QUITTING');
    end
    stress_in = smsim.td_logspace(stress_start, stress_stop, nstress);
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

wr(nu_sum, ' *** Results computed using TSKfromLoop.MRfromFile.rv_drvr ***');
[date, time_start] = smsim.date_and_time();
dl = smsim.td_driver_text('date_lines', date, time_start);
wr(nu_sum, '');
wr(nu_sum, dl{1});
wr(nu_sum, dl{2});
wr(nu_sum, '');
t_begin = tic;

% open(unit=nu_MRfile, file=MRfile, status='unknown') creates an empty file if there is none
mr_path = fullfile(workdir, mr_file);
if ~isfile(mr_path), fclose(fopen(mr_path, 'w')); end
mr = smsim.Records.from_file(mr_path);

p = smsim.read_params(fullfile(workdir, f_params), false);
smsim.write_params(nu_sum, p, false);

if use_k0_from_params_file
    nk0 = 1;
    k0_in = S(p.akappa);
    wr(nu_sum, '');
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
smsim.rv_write_col_header(nu_col, tag_out, less_output, false);

wr(nu_sum, '');
wr(nu_sum, 'nper, nstress, nk0 =');
ld(nu_sum, int32(nper), int32(nstress), int32(nk0));

st = smsim.fast.RvLoop(p, damp, less_output, nu_col, nu_sum, []);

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
    function h4_block(am_, rj_)
        % The statements at the head of the period loop: h4rjb2rrup, rrup, rmod.
        hh_ = double(S(smsim.h4rjb2rrup_f(S(rj_), S(am_), case_h4, mech, m1, h1, m2, h2, c1, c2, c3)));
        wr(nu_sum, '');
        wr(nu_sum, ' case_h4rjb2rrup, h4rjb2rrup = ');
        ld(nu_sum, int32(case_h4), hh_);
        st.prepare(am_, rj_, hh_);
    end
    function core(po_, am_)
        wr(nu_sum, ' perosc, amag, rmod, stressc, akappa, fup = ');
        ld(nu_sum, po_, am_, st.rmod, st.p.stressc, st.p.akappa, st.fup);
        st.point(po_);
    end

    function run_periods(am_, rj_)
        %RUN_PERIODS  h4_block and core for every period at one M, R (T innermost). Runs of oscillator, PGV and PGA periods are
        %   computed at once by tsk_block, the others one at a time.
        ip_ = 1;
        while ip_ <= nper
            ie_ = ip_;
            if per(ip_) >= -1 && per(ip_) < Inf
                while ie_ < nper && per(ie_ + 1) >= -1 && per(ie_ + 1) < Inf, ie_ = ie_ + 1; end
                if tsk_block(ip_, ie_, am_, rj_), ip_ = ie_ + 1; continue, end
                % the first point may change the parameters (stress, gsprd): run it, then try the rest once more
                h4_block(am_, rj_); core(per(ip_), am_); ip_ = ip_ + 1;
                if ip_ <= ie_ && tsk_block(ip_, ie_, am_, rj_), ip_ = ie_ + 1; continue, end
            end
            for k_ = ip_:ie_, h4_block(am_, rj_); core(per(k_), am_); end
            ip_ = ie_ + 1;
        end
    end
    function ok = tsk_block(ip1_, ip2_, am_, rj_)
        %TSK_BLOCK  h4_block and core for the periods ip1_ to ip2_ at once: the same summary lines, from the values every point
        %   shares, and the column lines of st.block. false, with nothing written, if st.block declines.
        ok = false;
        hh_ = double(S(smsim.h4rjb2rrup_f(S(rj_), S(am_), case_h4, mech, m1, h1, m2, h2, c1, c2, c3)));
        st.prepare(am_, rj_, hh_);
        blk_ = st.block(per(ip1_:ip2_));
        if isempty(blk_), return, end
        c0_ = smsim.ld_line(int32(case_h4), hh_);
        c1_ = smsim.ld_line(am_, st.rmod, st.p.stressc, st.p.akappa, st.fup);
        c2_ = smsim.ld_line(st.amag, st.rjb, st.rrup, st.rrup, st.f_ff, st.rmod, blk_.stress);
        ldd_ = smsim.ld_real(st.damp);
        out_ = cell(1, ip2_ - ip1_ + 1);
        for k_ = 1:numel(out_)
            lp_ = smsim.ld_real(per(ip1_ + k_ - 1));
            out_{k_} = [newline ' case_h4rjb2rrup, h4rjb2rrup = ' newline c0_ newline ...
                ' perosc, amag, rmod, stressc, akappa, fup = ' newline lp_ c1_ newline ...
                newline ' damp, perosc, amag, rjb, rrup, r, f_ff, rmod, stress = ' newline ldd_ lp_ c2_ newline];
        end
        fprintf(nu_sum, '%s', [out_{:}]);
        st.commit(blk_);
        ok = true;
    end

mr.skip(1);   % the header line of the M, R file
while true
    % read(nu_MRfile, *, iostat=istatus) amag, rjb: any failure, such as the end of the file, ends the loop
    try
        v = mr.read_list('ff'); amag = v{1}; rjb = v{2};
    catch
        break
    end
    switch loop_order
        case 'KST'
            for ik0 = 1:nk0
                set_k0(ik0);
                for istress = 1:nstress
                    set_stress(istress);
                    run_periods(amag, rjb);
                end
            end
        case 'KTS'
            for ik0 = 1:nk0
                set_k0(ik0);
                for ip = 1:nper
                    h4_block(amag, rjb);
                    for istress = 1:nstress
                        set_stress(istress);
                        core(per(ip), amag);
                    end
                end
            end
        case 'SKT'
            for istress = 1:nstress
                set_stress(istress);
                for ik0 = 1:nk0
                    set_k0(ik0);
                    run_periods(amag, rjb);
                end
            end
        case 'STK'
            for istress = 1:nstress
                set_stress(istress);
                for ip = 1:nper
                    h4_block(amag, rjb);
                    for ik0 = 1:nk0
                        set_k0(ik0);
                        core(per(ip), amag);
                    end
                end
            end
        case 'TKS'
            for ip = 1:nper
                h4_block(amag, rjb);
                for ik0 = 1:nk0
                    set_k0(ik0);
                    for istress = 1:nstress
                        set_stress(istress);
                        core(per(ip), amag);
                    end
                end
            end
        case 'TSK'
            for ip = 1:nper
                h4_block(amag, rjb);
                for istress = 1:nstress
                    set_stress(istress);
                    for ik0 = 1:nk0
                        set_k0(ik0);
                        core(per(ip), amag);
                    end
                end
            end
        otherwise
            smsim.fstop([' Loop order string ' loop_order ' not valid; QUITTING']);
    end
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
