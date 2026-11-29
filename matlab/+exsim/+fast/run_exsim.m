function run_exsim(p, outdir, stages)
%RUN_EXSIM  (fast, double precision) The EXSIM_DMB main program as a function: finite-fault stochastic simulation at a list of sites. Ports EXSIM_DMB.
%    exsim.fast.run_exsim(p, outdir, stages). p is the struct of exsim.read_params, outdir the folder for the output files
%    (default: the working folder), stages an optional exsim.Stages that receives the values of the stage tests, in the order
%    of the Fortran dumps of make_exsim_stage_src.py: f0, nact, smom, rise, sdep, sdist, dpath, dsub, ravg, hyp, hypt, tarr,
%    dely, noise, avamp, scal, wave, ints, stut, total, total2, husid, simsc, psa, fa, accum, nnfa, avgpsa, avgfa, avgpg,
%    avgavgpsa, avgavgfas, avgavgpsa_out, avgavgfas_out, site1.
%    Files written, named after the output stem p.f_stem:
%      <stem>_parameters.out           echo of the parameters, then one elapsed-time line per site
%      <stem>_h_f0.out                 one line per subfault of the first simulation of each hypocentre
%      <stem>_hypo_info_dur_75_05.out  hypocentre, 75%-5% duration and Arias intensity
%      <stem>_distances_psa.out        one line per site: distances and average FAS and PSA
%      <stem>_times_sNNN.out           arrival times of the subfaults, first hypocentre (write_site_files)
%      <stem>_acc_sNNN.out, _husid_sNNN.out   first simulation of the first hypocentre
%      <stem>_psa_fs_sNNN.out          average PSA and FAS of the site
%    Screen output goes to the command window as in Fortran. If p was read with read_amps false, the amplification files
%    are read after the first screen line, where the main program calls getAmps.
%    Fortran behaviours reproduced (they look like bugs, but they decide the output): NumberOfActiveSubs is computed
%    before the hypocentre loop with i0 = j0 = 0 (the zero-initialised static variables), so the corner frequencies do
%    not depend on the hypocentre; risetime_max is set to 0 for each hypocentre and never updated, so nptsTotalWave
%    excludes the rise time; computeResponse zeroes the last 5 s of totalWave, which computeFACCN then transforms;
%    writePSA_FA rounds amag to one decimal in the caller (only when site files are written), so the pulse of later
%    sites uses the rounded value; the rms and geometric averages of the FAS use only the frequencies where FA > 0.
%    NoOfEffectiveSubfaults is an INTEGER by the implicit typing rule. REAL arithmetic is repeated in single precision in
%    the order of the Fortran statements.
if nargin < 2 || isempty(outdir), outdir = '.'; end
if nargin < 3, stages = []; end
F = @single;
I = @(x) int32(x);
st = stages;
stage = @(tag, varargin) add_stage_(st, tag, varargin{:});

rng = p.rng;
nl = p.nl; nw = p.nw; nsims = p.nsims; nfreq = p.nfreq; nfout = p.nfout;
dt = F(p.dt);
pi_ = F(p.pi);
beta = F(p.beta);
amag = F(p.amag);   % writePSA_FA rounds this copy as Fortran rounds the main program's amag
stem = p.f_stem;
fpar = [stem '_parameters.out'];
one = F(1);
third = F(1) / F(3);
freq_out = F(p.freq_out(:));

fprintf('%s\n', smsim.ld_line(' amag, stress = ', amag, F(p.stress)));
if ~p.amps_read   % read_params(read_amps=false): getAmps comes after this line in the main program
    p = exsim.get_amps(p);
end
vrup = F(p.vrup_beta) * beta;
sub_fault_radius = smsim.sqrtf(F(p.dl) * F(p.dw) / pi_);
rise_time_original = F(sub_fault_radius / vrup);

files = exsim.FileList();
cleaner = onCleanup(@() files.closeall()); %#ok<NASGU>
opened = @(path) files.open(path);


fh_par = opened(fullfile_(outdir, fpar));
exsim.write_params(fh_par, p, rng.idum);

gsprd = exsim.gsprd_f_params(p);   % gsprd_f_setup: the magnitude is amag as read
npadl = smsim.ifix(F(p.tpadl) / dt);
npadt = smsim.ifix(F(p.tpadt) / dt);

fh_h = opened(fullfile_(outdir, [stem '_h_f0.out']));
exsim.write_h_f0_header(fh_h);
fh_dur = opened(fullfile_(outdir, [stem '_hypo_info_dur_75_05.out']));
exsim.write_dur_header(fh_dur);

% logarithmically spaced frequencies
freq = zeros(max(nfreq, 1), 1, 'single');
freq(1) = F(p.freq1);
if nfreq >= 2
    frinc = smsim.logf(F(p.freq2) / F(p.freq1)) / F(nfreq - 1);
    freq(2:nfreq) = F(p.freq1) * smsim.expf(F((1:nfreq - 1)') * frinc);
end

no_effective = exsim.no_of_effective_subfaults(nl, p.pulsingPercent);
total_moment = smsim.powf(F(10), F(1.5) * amag + F(16.05));
p.totalMoment = total_moment;
avg_sub_moment = total_moment / F(nw * nl);
stress = F(p.stress);
first_element_f0 = F(4.906e6) * beta * smsim.powf(stress / avg_sub_moment, third);
f0main = F(4.906e6) * beta * smsim.powf(stress / total_moment, third);
weighted_moment = exsim.find_subfault_moment(p.slipWeights, total_moment);

fh_dist = opened(fullfile_(outdir, [stem '_distances_psa.out']));
exsim.write_dist_psa_header(fh_dist, nsims, p.n_hypocenters, p.RandomHypocenters, p.isitecoordflag_reset, freq_out, nfout);
fprintf(fh_par, '\n');

sub_depth = exsim.find_subfault_depth((1:nw)', p.dw, p.FaultDip, p.h);
sub_moment = weighted_moment;
% NumberOfPulsingSubs is called here with i0 = j0 = 0 (see the help text)
n_active = ones(nl, nw);
if p.iDynamicFlag ~= 0
    for i = 1:nl
        for j = 1:nw
            k = exsim.number_of_pulsing_subs(0, 0, i, j, nl, nw, no_effective);
            if k == 0, n_active(i, j) = 1; else, n_active(i, j) = k; end
        end
    end
end
f0 = F(first_element_f0 * smsim.powf(F(n_active), -third));
x3 = f0 / (F(4.906e6) * beta);
stress_param = F(sub_moment .* (x3 .* x3 .* x3));
if p.i_rise_time == 1
    risetime = repmat(rise_time_original, nl, nw);
elseif p.i_rise_time == 2
    risetime = F(one ./ f0);
else
    smsim.fstop(smsim.ld_line(' ERROR: invalid value of i_rise_time, = ', I(p.i_rise_time)));
end

stage('f0', f0(:)); stage('nact', n_active(:)); stage('smom', sub_moment(:));
stage('rise', risetime(:)); stage('sdep', sub_depth);

nsubfaults = nl * nw;
write_site_files = p.write_site_files;
iflag_sims = p.iflagpsa_avg_over_sims;
iflag_fas = p.iflagfas_avg;

spectra = @(f, dist, const, scaling, moment, f0_sub, c4taper, fc4taper) exsim.fast.source_spectra(f, dist, const, scaling, ...
    moment, f0_sub, p, gsprd, c4taper, fc4taper);
sub_stages = [];
if ~isempty(st), sub_stages = exsim.Stages({'noise', 'avamp'}); end

% ------------------------------------------------------------------ loop over sites
for isite = 1:p.numberOfSites
    [~, time_start] = smsim.date_and_time();
    site_lat = F(p.siteLocation(isite, 1));
    site_lon = F(p.siteLocation(isite, 2));
    fprintf('%s\n', smsim.ld_line('Working on Site #', I(isite), site_lat, site_lon));

    [site_lat_degrees, site_lon_degrees] = exsim.site_coords_in_degrees(p.FaultLat, p.FaultLon, site_lat, site_lon, p.isitecoordflag);
    h_min_c = F(3);
    d3 = smsim.ff_dist_3df(false, site_lat_degrees, site_lon_degrees, p.FaultLat, p.FaultLon, p.h, ...
        p.FaultStrike, p.FaultDip, F(0), p.FaultWidth, F(0), p.FaultLength, h_min_c);
    d_jb = F(d3.d_jb); rx_nga = F(d3.rx_nga); ry_nga = F(d3.ry0_nga); d_cd2f = F(d3.d_cd2f);

    nn_fa = zeros(max(nfreq, 1), 1);
    [r_site, fi2] = exsim.find_distance_and_azimuth(p.FaultLat, p.FaultLon, site_lat, site_lon, p.isitecoordflag);
    alog_fas_sum = zeros(max(nfreq, 1), 1, 'single');
    alog_psa_sum = zeros(max(nfreq, 1), 1, 'single');
    n_fas_sum = zeros(max(nfreq, 1), 1);
    n_psa_sum = zeros(max(nfreq, 1), 1);
    alog_pga_sum = F(0);
    alog_pgv_sum = F(0);

    sub_distance = exsim.subfault_distances(r_site, p.h, p.FaultStrike, fi2, p.FaultDip, p.dl, p.dw, nl, nw);
    inv_rij_sq = F(one ./ (sub_distance .* sub_distance));
    dur_path = exsim.dur_path_cmp(sub_distance, p.rpathdur, p.pathdur, p.durslope, p.ndur_hinges);
    dur_sub = F(dur_path + risetime);
    stage('sdist', sub_distance(:)); stage('dpath', dur_path(:)); stage('dsub', dur_sub(:));
    tmp = inv_rij_sq.';
    avg_inv_rij_sq = F(smsim.avg_std(tmp(:), 1));
    ravg = one / smsim.sqrtf(avg_inv_rij_sq);
    stage('ravg', ravg, avg_inv_rij_sq, F(0));

    % -------------------------------------------------------------- loop over hypocentres
    hypo_distance = zeros(max(p.n_hypocenters, 1), 1, 'single');
    for ihypo = 1:p.n_hypocenters
        if p.RandomHypocenters
            [i0, j0] = exsim.locate_hypocentre_randomly(rng, nl, nw);
        else
            i0 = p.i0_in; j0 = p.j0_in;
        end
        fprintf('%s\n', smsim.ld_line(' Working on hypocenter # ', I(ihypo)));
        fprintf('%s\n', smsim.ld_line(' located at i0, j0 = ', I(i0), I(j0)));

        risetime_max = F(0);   % set here and never updated, as in Fortran
        ii = F((1:nl)') - F(i0);
        jj = F(1:nw) - F(j0);
        dist_hyp = smsim.sqrtf(smsim.powf(F(p.dl) * ii, F(2)) + smsim.powf(F(p.dw) * jj, F(2)));   % **2. is powf
        delay = F(dist_hyp / vrup);
        delay(~((ii ~= 0) | (jj ~= 0))) = F(0);
        t_arrive = F(delay + sub_distance / beta);
        % the Fortran loop tests t < t_arrive_min and t_end > t_end_max, which a NaN never passes
        t_arrive_min = min([t_arrive(:); F(10000)], [], 'omitnan');
        t_end = F(t_arrive + dur_sub);
        t_end_max = max([t_end(:); F(0)], [], 'omitnan');
        imax = 0; jmax = 0;   % not set by Fortran if no t_end is above 0 (every later use is then out of range)
        if t_end_max > 0
            tt = t_end.';   % first maximum in the i-outer, j-inner loop
            hit = find(tt(:) == t_end_max, 1);
            if ~isempty(hit)
                imax = floor((hit - 1) / nw) + 1; jmax = mod(hit - 1, nw) + 1;
            end
        end
        npts_total = smsim.ifix((((t_end_max - t_arrive_min + F(p.tpadl)) + F(p.tpadt)) + risetime_max) / dt);
        npw2_total = exsim.get_npw2(npts_total, 1.0);
        stage('hyp', isite, ihypo, i0, j0, npts_total, npw2_total);
        stage('hypt', t_arrive_min, t_end_max, risetime_max);
        stage('tarr', t_arrive(:)); stage('dely', delay(:));

        if write_site_files && ihypo == 1
            ft = opened(site_file_(outdir, stem, 'times', isite));
            exsim.write_times_header(ft, npts_total, npw2_total);
            for i = 1:nl
                for j = 1:nw
                    exsim.write_times_row(ft, ihypo, i0, j0, i, j, t_arrive(i0, j0), t_arrive_min, t_arrive(i, j), ...
                        risetime(i, j), risetime_max, dur_path(i, j), dur_sub(i, j), imax, jmax, ...
                        t_arrive(imax, jmax), dur_sub(imax, jmax), t_end_max);
                end
            end
            fclose(ft);
        end

        hypo_distance(ihypo) = exsim.find_subfault_distance(r_site, p.h, p.FaultStrike, fi2, p.FaultDip, p.dl, p.dw, i0, j0);

        accum_fas = zeros(max(nfreq, 1), 1, 'single');
        accum_psa = zeros(max(nfreq, 1), 1, 'single');
        average_psa = zeros(max(nfreq, 1), 1, 'single');
        average_fa = zeros(max(nfreq, 1), 1, 'single');
        nn_fa(:) = 0;
        accum_pga = F(0);
        accum_pgv = F(0);
        accum_dur_75_05 = F(0);
        accum_arias = F(0);
        min_pga = F(1.0e20);
        max_pga = F(0);

        for isim = 1:nsims
            total_wave = zeros(npw2_total, 1, 'double');
            for i = 1:nl
                for j = 1:nw
                    dsub = dur_sub(i, j);
                    nsubsource = smsim.ifix(F(F(npadl) + F(dsub / dt)) + F(npadt));
                    ifftsub = exsim.get_npw2(nsubsource, 1.0);
                    [wave, hij, c4taper, fc4taper] = exsim.fast.computestochasticwave(p, rng, npadl, sub_moment(i, j), ...
                        sub_distance(i, j), f0main, f0(i, j), dsub, p.iflagscalefactor, ifftsub, spectra, sub_stages);
                    forward_(st, sub_stages);
                    stage('scal', hij, c4taper, fc4taper);
                    p.c4taper = c4taper; p.fc4taper = fc4taper;
                    stage('wave', wave);

                    if isim == 1
                        exsim.write_h_f0_row(fh_h, isite, ihypo, i0, j0, i, j, nsubfaults, sub_depth(j), ...
                            p.slipWeights(i, j), sub_distance(i, j), F(t_arrive(i, j) - t_arrive(i0, j0)), F(no_effective), ...
                            F(n_active(i, j)), f0main, first_element_f0, f0(i, j), hij, ...
                            p.iflagscalefactor, rise_time_original, dsub, sub_moment(i, j), ...
                            F(total_moment / sub_moment(i, j)), stress_param(i, j));
                    end

                    % random delay of the subfault series ("stutter")
                    stutter = rng.ran1() * risetime(i, j);
                    ishift = smsim.ifix(((t_arrive(i, j) - t_arrive_min) + stutter) / dt);
                    nhigh = min(ifftsub, smsim.wrap32(npw2_total - ishift));
                    stage('ints', isite, ihypo, isim, i, j, nsubsource, ifftsub, ishift, nhigh);
                    stage('stut', F(stutter), t_arrive(i, j), delay(i, j), dsub);
                    if nhigh > 0
                        total_wave(ishift + 1:ishift + nhigh) = total_wave(ishift + 1:ishift + nhigh) + wave(1:nhigh);
                    end
                end
            end

            stage('total', total_wave);
            if p.iPapaFlag == 1
                total_wave = exsim.fast.mavropapa(total_wave, npw2_total, p.PapaGama, p.PapaNu, p.PapaT0, amag, ...
                    p.PapaPeak, dt);
            end
            stage('total2', total_wave);

            pga = exsim.fast.findpeakvalue(npw2_total, total_wave);
            min_pga = F(min(min_pga, pga));
            max_pga = F(max(max_pga, pga));
            accum_pga = exsim.sum4averagey(accum_pga, pga, iflag_sims);

            vel_total = exsim.fast.acc2v(total_wave, dt, false);
            pgv = exsim.fast.findpeakvalue(npw2_total, vel_total);
            accum_pgv = exsim.sum4averagey(accum_pgv, pgv, iflag_sims);

            husid = exsim.fast.accsqint(total_wave, dt);
            husid_end = husid(npw2_total);
            husid = husid / husid_end;
            j05 = smsim.locate(husid, F(0.05));
            j75 = smsim.locate(husid, F(0.75));
            stage('husid', husid);
            stage('simsc', pga, pgv, F(j05), F(j75), husid_end);
            dur_j = F(F(j75 - j05) * dt);
            accum_dur_75_05 = F(accum_dur_75_05 + smsim.log10f(dur_j));
            arias_sim = F(F(pi_ / F(F(2) * F(981))) * husid_end);
            accum_arias = F(accum_arias + smsim.log10f(arias_sim));

            if write_site_files && ihypo == 1 && isim == 1
                fa_ = opened(site_file_(outdir, stem, 'acc', isite));
                exsim.writeacc(fa_, total_wave, npw2_total, pga, isim, isite, hypo_distance(ihypo), d_cd2f, fpar, dt);
                fclose(fa_);
                fhus = opened(site_file_(outdir, stem, 'husid', isite));
                exsim.writehus(fhus, husid, npw2_total, arias_sim, dur_j, isim, isite, hypo_distance(ihypo), d_cd2f, fpar, dt);
                fclose(fhus);
            end

            dur = F(F(npw2_total - 1) * dt - F(5));
            [psa, total_wave] = exsim.fast.computeresponse(total_wave, dt, dur, p.damp, nfreq, freq);
            stage('psa', psa);
            for k = 1:nfreq
                accum_psa(k) = exsim.sum4averagey(accum_psa(k), psa(k), iflag_sims);
            end
            fa = exsim.fast.computefaccn(total_wave, npw2_total, dt, nfreq, freq);
            stage('fa', fa);
            [accum_fas, nn_fa] = exsim.sum4averagefa(accum_fas, fa, nfreq, nn_fa, iflag_fas);
            stage('accum', accum_fas(1:nfreq));
            stage('nnfa', nn_fa(1:nfreq));
        end
        % -------------------------------------------------------------- end of simulations

        average_pga = exsim.computeaveragey(accum_pga, nsims, iflag_sims);
        alog_pga_sum = F(alog_pga_sum + smsim.log10f(average_pga));
        average_pgv = exsim.computeaveragey(accum_pgv, nsims, iflag_sims);
        alog_pgv_sum = F(alog_pgv_sum + smsim.log10f(average_pgv));

        for k = 1:nfreq
            average_psa(k) = exsim.computeaveragey(accum_psa(k), nsims, iflag_sims);
            if iflag_fas == 2 && accum_fas(k) == 0
                average_fa(k) = F(-9.99);
            elseif iflag_fas == 1
                average_fa(k) = F(accum_fas(k) / F(nn_fa(k)));
            elseif iflag_fas == 2
                average_fa(k) = smsim.powf(F(10), F(accum_fas(k) / F(nn_fa(k))));
            elseif iflag_fas == 3
                average_fa(k) = smsim.sqrtf(accum_fas(k));
            else
                smsim.fstop(smsim.ld_line(' ERROR, iflagfas_avg not 1, 2, or 3; = ', I(iflag_fas)));
            end
            if average_psa(k) > 0
                alog_psa_sum(k) = F(alog_psa_sum(k) + smsim.log10f(average_psa(k)));
                n_psa_sum(k) = n_psa_sum(k) + 1;
            end
            if average_fa(k) > 0
                alog_fas_sum(k) = F(alog_fas_sum(k) + smsim.log10f(average_fa(k)));
                n_fas_sum(k) = n_fas_sum(k) + 1;
            end
        end
        stage('avgpsa', average_psa(1:nfreq));
        stage('avgfa', average_fa(1:nfreq));
        stage('avgpg', average_pga, average_pgv, accum_dur_75_05);

        dur_75_05 = smsim.powf(F(10), F(accum_dur_75_05 / F(nsims)));
        arias = smsim.powf(F(10), F(accum_arias / F(nsims)));
        exsim.write_dur_row(fh_dur, isite, ihypo, i0, j0, hypo_distance(ihypo), dur_75_05, arias);
    end
    % ------------------------------------------------------------------ end of hypocentres

    avgavg_pga = smsim.powf(F(10), F(alog_pga_sum / F(p.n_hypocenters)));
    avgavg_pgv = smsim.powf(F(10), F(alog_pgv_sum / F(p.n_hypocenters)));
    avgavg_psa = smsim.powf(F(10), alog_psa_sum(1:nfreq) ./ F(n_psa_sum(1:nfreq)));
    avgavg_fas = smsim.powf(F(10), alog_fas_sum(1:nfreq) ./ F(n_fas_sum(1:nfreq)));
    avgavg_psa_out = zeros(max(nfout, 1), 1, 'single');
    avgavg_fas_out = zeros(max(nfout, 1), 1, 'single');
    for i = 1:nfout
        if freq_out(i) == F(-1)   % pgv
            avgavg_psa_out(i) = avgavg_pgv;
            avgavg_fas_out(i) = F(-999);
        elseif freq_out(i) >= F(99)   % pga
            avgavg_psa_out(i) = avgavg_pga;
            avgavg_fas_out(i) = F(-999);
        else
            avgavg_psa_out(i) = exsim.yintrf(freq_out(i), freq(1:nfreq), avgavg_psa);
            avgavg_fas_out(i) = exsim.yintrf(freq_out(i), freq(1:nfreq), avgavg_fas);
        end
    end
    stage('avgavgpsa', avgavg_psa);
    stage('avgavgfas', avgavg_fas);
    stage('avgavgpsa_out', avgavg_psa_out(1:nfout));
    stage('avgavgfas_out', avgavg_fas_out(1:nfout));
    stage('site1', avgavg_pga, avgavg_pgv, r_site, fi2);

    if write_site_files
        fps = opened(site_file_(outdir, stem, 'psa_fs', isite));
        amag = exsim.writepsa_fa(fps, freq, avgavg_pga, avgavg_pgv, min_pga, max_pga, avgavg_psa, nfreq, ...
            nsims, p.damp, amag, p.isitecoordflag, site_lat, site_lon, p.h, r_site, ...
            fi2, d_cd2f, avgavg_fas, isite, hypo_distance, p.n_hypocenters, fpar, ...
            nl, nw);
        fclose(fps);
    end

    exsim.write_dist_psa_row(fh_dist, isite, site_lat, site_lon, p.isitecoordflag, site_lat_degrees, ...
        site_lon_degrees, rx_nga, ry_nga, d_jb, d_cd2f, ravg, freq_out, avgavg_fas_out, ...
        avgavg_psa_out, nfout);

    [~, time_stop] = smsim.date_and_time();
    exsim.write_site_elapsed(fh_par, isite, smsim.time_diff(time_start, time_stop));
end
end

function add_stage_(st, tag, varargin)
if ~isempty(st), st.add(tag, varargin{:}); end
end

function forward_(st, sub)
% Move what computestochasticwave recorded (noise, then avamp with two zeros) to the main stage list.
if isempty(st) || isempty(sub), return, end
for k = 1:numel(sub.rows)
    r = sub.rows{k};
    if strcmp(r{1}, 'avamp')
        st.add('avamp', r{2}, single(0), single(0));
    else
        st.add(r{1}, r{2:end});
    end
end
sub.rows = {};
end

function s = site_file_(outdir, stem, kind, isite)
% <stem>_<kind>_sNNN.out. Fortran writes isite with i3.3, which prints *** above 999, so the files of sites 1000 and above
% would all get one name. Here the number has as many digits as it needs (at least three).
s = fullfile_(outdir, sprintf('%s_%s_s%03d.out', stem, kind, isite));
end

function s = fullfile_(outdir, name)
if isempty(outdir) || strcmp(outdir, '.'), s = name; else, s = [char(outdir) '/' name]; end
end
