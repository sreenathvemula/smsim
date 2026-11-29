function exsim_dmb(params_file, outdir, stdin_lines)
%EXSIM_DMB  MATLAB equivalent of EXSIM_DMB (D. M. Boore's version of the finite-fault stochastic simulation EXSIM).
%   exsim_dmb(params_file, outdir, stdin_lines). Run it from the folder that holds the params file and the files it
%   names, as for the Fortran program. params_file is the 08/16/24 version of exsim_dmb.params. With no params_file the
%   program prompts for the name, as the Fortran program does (the name is read from the next element of the cellstr
%   stdin_lines if given, otherwise from the keyboard with input; Enter alone means exsim_dmb.params, and a name that
%   does not exist is asked for again). outdir is the folder for the output files (default: the working folder).
%   The files written, named after the output stem of the params file, are listed in exsim.run_exsim:
%   <stem>_parameters.out, _h_f0.out, _hypo_info_dur_75_05.out, _distances_psa.out and, if requested in the params
%   file, _times_sNNN.out, _acc_sNNN.out, _husid_sNNN.out and _psa_fs_sNNN.out for each site. The files agree token by
%   token with those of the Fortran program apart from the date and elapsed-time values. Difference from the Fortran
%   program: with a params_file argument the prompt is not shown.
if nargin < 2 || isempty(outdir), outdir = '.'; end
if nargin < 1 || isempty(params_file)
    if nargin < 3, stdin_lines = {}; end
    params_file = ask_params_name_(stdin_lines);
end
p = exsim.read_params(params_file, '', false);   % run_exsim reads the amplification files after its first screen line
exsim.run_exsim(p, outdir);
end

function name = ask_params_name_(lines)
% Prompt as the Fortran program does until the named params file exists.
k = 0;
while true
    fprintf('%s\n', ' Enter name of input parameter file (Enter = exsim_dmb.params): ');
    if k < numel(lines)
        k = k + 1;
        line = char(lines{k});
    else
        line = input('', 's');
    end
    line = regexprep(line, '[\r\n]+$', '');
    name = strtrim(line(1:min(200, numel(line))));
    if numel(strtrim(name(1:min(4, numel(name))))) == 0
        name = 'exsim_dmb.params';
    end
    if isfile(name) || isfolder(name), return, end
    fprintf('%s\n', [' ******* FILE ' name ' DOES NOT EXIST ******* ']);
end
end
