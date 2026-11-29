function T = bench_fast(varargin)
%BENCH_FAST  Wall time of the gfortran executable, the exact MATLAB program and the fast MATLAB program, as
%   python/benchmarks/bench_fast.py does for Python.
%   T = bench_fast() runs a_ts_drvr (100 simulations of 131072 samples, ENA at M 6, R 20 km), gm_rv_drvr (100 periods),
%   tmrsk_loop_rv_drvr (27 periods, 3 magnitudes, 3 distances = 243 points), tbl_rv_drvr (90 points), the Tsk and Sea22 loops (232
%   points each), gm_td_drvr and fas_td_drvr (100 simulations,
%   91 periods; the exact MATLAB time is scaled from 2 simulations) and returns a table. Options (name, value): 'reps' (default
%   2, the best time is reported), 'cases' (cellstr of case names), 'exact' (false skips the exact MATLAB runs).
%   The gfortran executables are the -O2 builds of python/benchmarks/build (built by python/benchmarks/bench_fast.py), run with
%   gfortran's folder on the path. The time of an executable is that of the whole process, started with cmd (about 30 to 60 ms
%   on this machine, measured with the empty program empty.exe and printed). The MATLAB times are for one call of the program
%   after a warm-up call, so MATLAB start-up is excluded. Both include the reading of the inputs and the writing of the files.
%   The inputs are those of python/benchmarks/bench_programs.py (reference/data/smsim_inputs/run_ena/ena.params: dt = 0.001 s,
%   800 simulations in the file, the control file asks for the number given here).
p = inputParser;
addParameter(p, 'reps', 2);
addParameter(p, 'cases', {'a_ts_drvr 100 sims', 'a_ts_drvr 1 sim', 'gm_rv_drvr 100 periods', 'tmrsk_loop_rv_drvr 243 points', ...
    'gm_td_drvr 100 sims 91 periods', 'fas_td_drvr 100 sims 91 periods', 'tbl_rv_drvr 90 points', ...
    'TSKfromLoop_MRfromFile_rv_drvr 232 points', 'Sea22 loop 232 points'});
addParameter(p, 'exact', true);
parse(p, varargin{:});
reps = p.Results.reps;
here = fileparts(mfilename('fullpath'));
root = strrep(fileparts(fileparts(here)), '\', '/');
addpath([root '/matlab']);
addpath([root '/matlab/examples']);
ref = [root '/reference/data'];
harness = [root '/reference/harness'];
build = [root '/python/benchmarks/build'];
gf = strrep(fileparts(char(strtrim(strtok(evalc_where_gfortran(), newline)))), '/', '\');
if isempty(gf), error('bench_fast:gfortran', 'gfortran not found: set the environment variable GFORTRAN to its path'); end
fastdir = [root '/matlab/examples/fast'];

names = {}; t_exe = []; t_exact = []; t_fast = []; notes = {};
floor_t = best_exe([build '/empty.exe'], '', '', gf, 5);
fprintf('process start of a gfortran executable (empty program): %.3f s\n', floor_t);
for c = p.Results.cases
    c = c{1};
    switch c
        case 'a_ts_drvr 100 sims', n = 100;
        case 'a_ts_drvr 1 sim', n = 1;
        otherwise, n = 0;
    end
    tmp = tempname(); mkdir(tmp);
    cl = onCleanup(@() rmdir_quiet(tmp));
    switch c
        case {'a_ts_drvr 100 sims', 'a_ts_drvr 1 sim'}
            stage_ena(ref, tmp);
            write_text(fullfile(tmp, 'a_ts.ctl'), a_ts_ctl(n));
            exe = [build '/a_ts_drvr.exe'];
            te = best_exe(exe, tmp, 'a_ts.ctl', gf, reps);
            run_ex = @() a_ts_drvr(fullfile(tmp, 'a_ts.ctl'), tmp);
            run_fa = @() call_fast('a_ts_drvr', fastdir, fullfile(tmp, 'a_ts.ctl'), tmp);
            scale = 1; warm = @() warm_ats(ref, tmp);
        case 'gm_rv_drvr 100 periods'
            stage_ena(ref, tmp);
            text = sprintf('bench\nena.params\nrv100.sum\ny\nn\nn\n0.05 0.02 10.0 100\n6.0\n20.0\nrv100.col\nn\nn\n');
            exe = [build '/gm_rv_drvr.exe'];
            te = best_exe(exe, tmp, text, gf, reps);
            lines = regexp(text, '\n', 'split'); lines = lines(1:end - 1);
            run_ex = @() gm_rv_drvr(lines, tmp, false);
            run_fa = @() call_fast('gm_rv_drvr', fastdir, lines, tmp, false);
            scale = 1; warm = [];
        case 'tmrsk_loop_rv_drvr 243 points'
            copy_all([harness '/loops_ctl/inputs'], tmp);
            stage_ena(ref, tmp);
            write_text(fullfile(tmp, 'loop.ctl'), loop_ctl());
            exe = [build '/tmrsk_loop_rv_drvr.exe'];
            te = best_exe(exe, tmp, 'loop.ctl', gf, reps);
            run_ex = @() tmrsk_loop_rv_drvr('loop.ctl', tmp);
            run_fa = @() call_fast('tmrsk_loop_rv_drvr', fastdir, 'loop.ctl', tmp);
            scale = 1; warm = [];
        case 'tbl_rv_drvr 90 points'
            % pga_pgv_psa of the tests: 3 magnitudes, 5 distances, pgv, pga and 4 periods; the control file name is the default
            copy_all([ref '/drv1_params'], tmp);
            copy_all([ref '/smsim_inputs/run_ena'], tmp);
            copyfile([harness '/tbl_rv_drvr_ctl/pga_pgv_psa.ctl'], [tmp '/tbl_rv_drvr.ctl']);
            exe = [build '/tbl_rv_drvr.exe'];
            te = best_exe(exe, tmp, newline, gf, reps);
            run_ex = @() tbl_rv_drvr({''}, tmp, false);
            run_fa = @() call_fast('tbl_rv_drvr', fastdir, {''}, tmp, false);
            scale = 1; warm = [];
        case {'TSKfromLoop_MRfromFile_rv_drvr 232 points', 'Sea22 loop 232 points'}
            % the control files of the tests (tsk_skt, sea_skmrt) with 27 log-spaced periods, PGV and PGA, k0 and stress as in the
            % tests: 2 M-R pairs x 2 k0 x 2 stresses x 29 periods = 232 points (Sea22: 2 magnitudes x 2 distances x 2 samples x 29)
            copy_all([harness '/loops_ctl/inputs'], tmp);
            if strncmp(c, 'TSK', 3)
                prog = 'TSKfromLoop_MRfromFile_rv_drvr'; base = fileread([harness '/loops_ctl/tsk/tsk_skt.ctl']);
            else
                prog = 'tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params'; base = fileread([harness '/loops_ctl/sea22/sea_skmrt.ctl']);
            end
            write_text(fullfile(tmp, 'loop.ctl'), log_periods(base));
            exe = [build '/' prog '.exe'];
            te = best_exe(exe, tmp, 'loop.ctl', gf, reps);
            run_ex = @() feval(prog, 'loop.ctl', tmp);
            run_fa = @() call_fast(prog, fastdir, 'loop.ctl', tmp);
            scale = 1; warm = [];
        case {'gm_td_drvr 100 sims 91 periods', 'fas_td_drvr 100 sims 91 periods'}
            prog = strtok(c, ' ');
            stage_ena(ref, tmp);
            % the params file of the tests (dt = 0.01 s) with 100 simulations, as ena_bench.params
            txt = fileread([ref '/drv1_params/ena.params']);
            txt = strrep(txt, '123.0 3 0', '123.0 100 0');
            write_text(fullfile(tmp, 'ena_bench.params'), txt);
            ctl = fileread([harness '/' prog '_ctl/std91_pavd.ctl']);
            ctl = strrep(ctl, 'ena.params', 'ena_bench.params');
            write_text(fullfile(tmp, 'in.txt'), ctl);
            exe = [build '/' prog '.exe'];
            te = best_exe(exe, tmp, ctl, gf, reps);
            lines = regexp(ctl, '\r?\n', 'split'); if isempty(lines{end}), lines(end) = []; end
            run_fa = @() call_fast(prog, fastdir, lines, tmp, false);
            % the exact program on 2 simulations, scaled to 100
            txt2 = strrep(txt, '123.0 100 0', '123.0 2 0');
            write_text(fullfile(tmp, 'ena_bench2.params'), txt2);
            lines2 = strrep(lines, 'ena_bench.params', 'ena_bench2.params');
            run_ex = @() feval(prog, lines2, tmp, false);
            scale = 50; warm = [];
    end
    if ~isempty(warm), warm(); end
    tf = best_matlab(run_fa, reps, true);
    if p.Results.exact
        tx = best_matlab(run_ex, 1, false) * scale;
    else
        tx = NaN;
    end
    names{end + 1, 1} = c; t_exe(end + 1, 1) = te; t_exact(end + 1, 1) = tx; t_fast(end + 1, 1) = tf; %#ok<AGROW>
    notes{end + 1, 1} = ''; if scale > 1, notes{end} = 'exact time scaled from 2 simulations'; end %#ok<AGROW>
    fprintf('%-34s gfortran %7.3f s   exact MATLAB %8.3f s   fast MATLAB %7.3f s\n', c, te, tx, tf);
end
T = table(names, t_exe, t_exact, t_fast, notes, 'VariableNames', {'case', 'gfortran_O2_s', 'exact_MATLAB_s', 'fast_MATLAB_s', 'note'});
end

function s = evalc_where_gfortran()
% the executable named by the environment variable GFORTRAN, else the first gfortran on the path
s = getenv('GFORTRAN');
if ~isempty(s), return, end
[st, s] = system('where gfortran');
if st ~= 0, s = ''; end
end

function t = best_exe(exe, folder, stdin_or_file, gf, reps)
% best wall time of the whole process; stdin_or_file is the text of standard input, or the name of a file holding it
if isempty(folder), folder = tempdir; end
inp = fullfile(folder, 'stdin_bench.txt');
if isfile(fullfile(folder, stdin_or_file)) && ~isempty(stdin_or_file)
    text = [stdin_or_file newline];
else
    text = stdin_or_file;
end
write_text(inp, text);
cmd = sprintf('cd /d "%s" && set "PATH=%s;%%PATH%%" && "%s" < stdin_bench.txt > nul 2>&1', folder, gf, strrep(exe, '/', '\'));
t = inf;
for k = 1:reps
    tic; system(cmd); t = min(t, toc);
end
end

function t = best_matlab(f, reps, warm)
if warm, evalc('f();'); end
t = inf;
for k = 1:reps
    tic; evalc('f();'); t = min(t, toc);
end
end

function call_fast(name, fastdir, varargin)
old = cd(fastdir);
cl = onCleanup(@() cd(old));
feval(name, varargin{:});
end

function warm_ats(ref, tmp) %#ok<INUSD>
end

function stage_ena(ref, tmp)
copy_all([ref '/smsim_inputs/run_ena'], tmp);
end

function copy_all(src, dst)
f = dir(src);
for i = 1:numel(f)
    if ~f(i).isdir, copyfile(fullfile(src, f(i).name), dst); end
end
end

function write_text(path, text)
fid = fopen(path, 'w'); fwrite(fid, text); fclose(fid);
end

function rmdir_quiet(d)
try, rmdir(d, 's'); catch, end %#ok<NOCOM>
end

function t = log_periods(ctl)
% the control file with 27 log-spaced periods from 0.02 to 10 s and PGV and PGA, whatever period list it had
ctl = strrep(ctl, sprintf('\r'), '');
pat = 'individual periods \(1\):\n\d+\n!! compute pgv and pga also if log-spaced\? \(Y/N\):\n[YNyn]\n!! periods:\n[^\n]*';
[a, b] = regexp(ctl, pat, 'once');
if isempty(a), error('bench_fast:ctl', 'period lines of the control file not found'); end
t = [ctl(1:a - 1) sprintf('individual periods (1):\n0\n!! compute pgv and pga also if log-spaced? (Y/N):\nY\n!! periods:\n27 0.02 10.0') ctl(b + 1:end)];
end

function t = a_ts_ctl(n)
t = sprintf(['!Control file for program A_TS_DRVR\n!Comment:\n bench\n!Name of Summary File:\n a_ts.sum\n' ...
    '!Name of File with Input Parameters:\n ena.params\n!Stem name for smc files.\n  bench_\n! M, R:\n 6.0 20.0\n' ...
    '!Total number\n %d 1 1\n'], n);
end

function t = loop_ctl()
t = sprintf(['!! Control file for program tmrsk_loop_rv_drvr\n!! Revision date of the control file:\n   03/03/23\n' ...
    '!! Name of Summary File:\nloop.sum\n!! Comment:\n<comment>\n!! Name of file with SMSIM input parameters:\nena.params\n' ...
    '!! Name of Output Column File:\nloop.col\n!! Write a subset of usual output information:\nY\n!! Character tag:\nab\n' ...
    '!! Fractional damping:\n0.05\n!! Order of loops:\nSKMRT\n!! log-spaced periods (0) or individual periods (1):\n0\n' ...
    '!! compute pgv and pga also if log-spaced? (Y/N):\nY\n!! periods:\n27 0.02 10.0\n' ...
    '!! magnitudes: individual (1) or linearly spaced (0):\n1\n!! magnitudes:\n3 5.0 6.0 7.0\n' ...
    '!! k0 from params (-1), log (0), individual (1):\n-1\n!! k0 line:\n0.0\n!! log-spaced distances (0) or individual (1):\n1\n' ...
    '!! distances:\n3 10.0 50.0 150.0\n!! case h4rjb2rrup:\n0\n!! mech:\n0\n!! case 1 parameters:\n3.75  0.0\n 0.0 0.0 0.0\n 7.50  0.0\n' ...
    '!! stress from params (-1), log (0), individual (1):\n-1\n!! stress line:\n0.0\n\nStop\n']);
end
