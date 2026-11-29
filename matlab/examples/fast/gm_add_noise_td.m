function [res, out] = gm_add_noise_td(ctl_path, outdir)
%GM_ADD_NOISE_TD  Run smsim.gm_add_noise_td from a small control file and write a results file.
%   FAST VERSION of examples/gm_add_noise_td.m: smsim.fast.gm_add_noise_td (series from smsim.fast.TdSim).
%   Same inputs and output files. Put matlab/examples/fast on the path before matlab/examples (or cd into it) to use it.
%   [res, out] = gm_add_noise_td(ctl_path, outdir). There is no Fortran main program for gm_add_noise_td.for (a
%   subroutine with no caller in Boore's source folder), so this program has no Fortran counterpart to match. Its inputs
%   and outputs are of its own design (the same as the Python example). The control file has one `key = value` per line,
%   `!` starts a comment. Keys (defaults in brackets):
%     params       params file (time-domain format)                              [required]
%     mag, dist    M and R (km)                                                  [required]
%     per          periods in s, blank or comma separated; -2 = WA, -3 = WWSSN-SP [0.1 0.5 1.0]
%     damp         oscillator damping                                            [0.05]
%     seed2        noise seed, iseed2 = -abs(seed2)                              [31]
%     white        white-noise amplitude (cm/s^2)                                [0]
%     spike_freq, spike_amp   spike frequencies (Hz) and amplitudes, equal counts [none]
%     itype_mean   0 none, -1 spec_mean, 1 mean over t4_start..t4_stop          [0]
%     t4_start, t4_stop, spec_mean                                               [1.0, 6.0, 0.0]
%     flc, fhc, nslope_lc, nslope_hc, icaus, taper_beginning, taper_end          [0, 0, 0, 0, 0, 0, 0]
%     save_fas     Y to write the Fourier spectrum                               [N]
%     nfreq_fas    number of frequencies of the spectrum                         [100]
%     nacc_save    simulation whose acc, vel, dis are written (0 = none)         [0]
%     out          results file name                                             [gm_add_noise_td.out]
%   The results file lists the peak values, durations, Arias intensities, response spectra, and (if requested) the
%   Fourier spectrum and the saved series, as `name values` lines. res is the result struct of smsim.gm_add_noise_td and
%   out the path of the results file.
if nargin < 2 || isempty(outdir), outdir = '.'; end
c = read_control(ctl_path);
pfile = c.params;
if ~isfile(pfile), pfile = fullfile(fileparts(ctl_path), c.params); end
p = smsim.read_params(pfile, true);
run_ = smsim.setup_run(p, str2double(c.mag), str2double(c.dist), 'rrup', 0);
grid = smsim.get_npts_for_td_calcs(p, run_);
per = floats(c.per);
[res, ~] = smsim.fast.gm_add_noise_td(p, run_, grid, smsim.Rng(smsim.iseed_from_seed(p.seed)), per, str2double(c.damp), ...
    -abs(round(str2double(c.seed2))), str2double(c.white), floats(c.spike_freq), floats(c.spike_amp), c.save_fas, ...
    round(str2double(c.nfreq_fas)), round(str2double(c.nacc_save)), round(str2double(c.itype_mean)), ...
    str2double(c.t4_start), str2double(c.t4_stop), str2double(c.spec_mean), str2double(c.flc), ...
    round(str2double(c.nslope_lc)), str2double(c.fhc), round(str2double(c.nslope_hc)), round(str2double(c.icaus)), ...
    str2double(c.taper_beginning), str2double(c.taper_end));
out = fullfile(outdir, c.out);
lines = {sprintf('npw2 %d', grid.npw2), ['psvcalc ' res.psvcalc]};
for k = {'pgasim', 'pgasim_std', 'pgvsim', 'pgvsim_std', 'pgdsim', 'pgdsim_std', 'arias', 'arias_std', 'pgasimgm', ...
        'pgasimgm_std', 'pgvsimgm', 'pgvsimgm_std', 'pgdsimgm', 'pgdsimgm_std', 'ariasgm', 'ariasgm_std', ...
        'dur_75_05', 'dur_75_05gm'}
    lines{end + 1} = line_of(k{1}, double(res.(k{1}))); %#ok<AGROW>
end
if res.psvcalc == 'Y'
    n = numel(per);
    for k = {'psvsim', 'psvsim_std', 'psvsimgm', 'psvsimgm_std'}
        v = double(res.(k{1}));
        lines{end + 1} = line_of(k{1}, v(1:n)); %#ok<AGROW>
    end
end
if round(str2double(c.nacc_save)) > 0
    for k = {'acc_save', 'vel_save', 'dis_save'}
        lines{end + 1} = line_of(k{1}, double(res.(k{1}))); %#ok<AGROW>
    end
end
if ~isempty(c.save_fas) && c.save_fas(1) == 'Y'
    lines{end + 1} = line_of('freq_fas_sim', double(res.freq_fas_sim));
    lines{end + 1} = line_of('fas_sim', double(res.fas_sim));
end
fid = fopen(out, 'wt');
fprintf(fid, '%s\n', lines{:});
fclose(fid);
end

function c = read_control(path)
c = struct('per', '0.1 0.5 1.0', 'damp', '0.05', 'seed2', '31', 'white', '0', 'spike_freq', '', 'spike_amp', '', ...
    'itype_mean', '0', 't4_start', '1.0', 't4_stop', '6.0', 'spec_mean', '0.0', 'flc', '0', 'fhc', '0', ...
    'nslope_lc', '0', 'nslope_hc', '0', 'icaus', '0', 'taper_beginning', '0', 'taper_end', '0', 'save_fas', 'N', ...
    'nfreq_fas', '100', 'nacc_save', '0', 'out', 'gm_add_noise_td.out');
ls = regexp(fileread(path), '\r?\n', 'split');
for i = 1:numel(ls)
    ln = ls{i};
    k = find(ln == '!', 1);
    if ~isempty(k), ln = ln(1:k - 1); end
    ln = strtrim(ln);
    if isempty(ln), continue, end
    e = find(ln == '=', 1);
    c.(strtrim(ln(1:e - 1))) = strtrim(ln(e + 1:end));
end
for k = {'params', 'mag', 'dist'}
    if ~isfield(c, k{1}), error('smsim:gm_add_noise_td:control', 'control file lacks %s', k{1}); end
end
end

function v = floats(s)
s = strrep(s, ',', ' ');
v = sscanf(s, '%f').';
if isempty(v), v = zeros(1, 0); end
end

function t = line_of(name, vals)
t = name;
for k = 1:numel(vals), t = [t ' ' smsim.td_fortran_es(vals(k), 16, 8, 2)]; end %#ok<AGROW>
end
