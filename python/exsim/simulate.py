"""The EXSIM_DMB main program as a function: finite-fault stochastic simulation at a list of sites.

Public API
    run_exsim(p, outdir=".", stages=None) -> None
        Run the simulation described by the Params p (exsim.params.read_params) and write the output files named after p.f_stem into outdir:
          <stem>_parameters.out                   echo of the parameters, then one elapsed-time line per site
          <stem>_h_f0.out                         one line per subfault of the first simulation of each hypocentre
          <stem>_hypo_info_dur_75_05.out          hypocentre, 75%-5% duration and Arias intensity
          <stem>_distances_psa.out                one line per site: distances and average FAS and PSA
          <stem>_times_sNNN.out                   arrival times of the subfaults, first hypocentre (write_site_files)
          <stem>_acc_sNNN.out, _husid_sNNN.out    first simulation of the first hypocentre
          <stem>_psa_fs_sNNN.out                  average PSA and FAS of the site
        Screen output goes to standard output as in Fortran. If p was made with read_amps=False, run_exsim
        reads the amplification files after its first screen line, where the Fortran main program calls getAmps, so
        that a missing or short file ends the run after the same text as in Fortran.
        stages: a list that receives (tag, values) tuples for the stage tests, in the order of the Fortran
        dumps of make_exsim_stage_src.py: site0, dist, hyp, noise, scal, wave, ints, total, ...

Fortran behaviours reproduced (they look like bugs, but they decide the output)
  - NumberOfActiveSubs is computed before the hypocentre loop, with i0 = j0 = 0, the zero-initialised
    static variables of the main program, so the corner frequencies do not depend on the hypocentre.
  - risetime_max is set to 0 at the start of each hypocentre and never updated, so nptsTotalWave
    does not include the rise time.
  - computeResponse zeroes the last 5 seconds of totalWave, which computeFACCN then transforms.
  - writePSA_FA rounds amag to one decimal in the caller (only when site files are written); the
    Mavroeidis and Papageorgiou pulse of later sites uses the rounded value.
  - The rms and geometric averages of the FAS use only the frequencies where FA > 0.
NoOfEffectiveSubfaults is an INTEGER by the implicit typing rule (see exsim.geometry).

Precision: REAL arithmetic is repeated in float32 in the order of the Fortran statements, so that the
integer sample counts and shifts equal those of the Fortran run.
"""

import os

import numpy as np

from smsim import ff_subs
from smsim.fortran_io import fstop, ld_line
from smsim.timedomain import accsqint
from smsim.util import date_and_time, locate, time_diff, avg_std

from . import _f32 as fm
from . import geometry as geo
from . import output as out
from .interp import yintrf
from .average import computeaveragey, sum4averagefa, sum4averagey
from .params import get_amps, write_params
from .path import dur_path_cmp, gsprd_f_params
from .pulse import mavropapa
from .response import computeresponse
from .source import source_spectra
from .timeseries import acc2v, computefaccn, computestochasticwave, findpeakvalue

F = np.float32


def _open(path):
    return open(path, "w", newline="\n", encoding="ascii")


def _site_file(outdir, stem, kind, isite):
    """<stem>_<kind>_sNNN.out. Fortran writes isite with i3.3, which prints *** above 999, so the files of sites 1000
    and above would all get one name. Here the number has as many digits as it needs (at least three)."""
    return os.path.join(outdir, f"{stem}_{kind}_s{isite:03d}.out")


def run_exsim(p, outdir=".", stages=None):
    """Run the whole simulation for p and write the output files. See the module docstring."""
    st = stages

    def stage(tag, *vals):
        if st is not None:
            st.append((tag,) + tuple(np.array(v, copy=True) if isinstance(v, np.ndarray) else v for v in vals))

    rng = p.rng
    nl, nw, nsims, nfreq, nfout = p.nl, p.nw, p.nsims, p.nfreq, p.nfout
    dt = F(p.dt)
    pi = F(p.pi)
    beta = F(p.beta)
    amag = F(p.amag)  # writePSA_FA rounds this copy as Fortran rounds the main program's amag
    stem = p.f_stem
    fpar = stem + "_parameters.out"
    one = F(1.0)
    third = F(1.0) / F(3.0)
    freq_out = np.asarray(p.freq_out, dtype=F)

    print(ld_line(" amag, stress = ", amag, F(p.stress)))
    if p.freq_crustal_amps is None:  # read_params(read_amps=False): getAmps comes after this line in the main program
        get_amps(p)
    vrup = F(p.vrup_beta) * beta
    sub_fault_radius = fm.sqrt(F(p.dl) * F(p.dw) / pi)
    rise_time_original = F(sub_fault_radius / vrup)

    files = []

    def opened(path):
        fh = _open(path)
        files.append(fh)
        return fh

    try:
        fh_par = opened(os.path.join(outdir, fpar))
        write_params(fh_par, p, iseed=rng.idum)

        gsprd = gsprd_f_params(p)  # gsprd_f_setup: the magnitude is amag as read
        npadl = fm.fint(F(p.tpadl) / dt)
        npadt = fm.fint(F(p.tpadt) / dt)

        fh_h = opened(os.path.join(outdir, stem + "_h_f0.out"))
        out.write_h_f0_header(fh_h)
        fh_dur = opened(os.path.join(outdir, stem + "_hypo_info_dur_75_05.out"))
        out.write_dur_header(fh_dur)

        # logarithmically spaced frequencies
        freq = np.zeros(max(nfreq, 1), dtype=F)
        freq[0] = F(p.freq1)
        if nfreq >= 2:
            frinc = fm.log(F(p.freq2) / F(p.freq1)) / F(nfreq - 1)
            freq[1:nfreq] = F(p.freq1) * fm.exp(np.arange(1, nfreq, dtype=F) * frinc)

        no_effective = geo.no_of_effective_subfaults(nl, p.pulsingPercent)
        total_moment = fm.power(F(10.0), F(1.5) * amag + F(16.05))
        p.totalMoment = total_moment
        avg_sub_moment = total_moment / F(nw * nl)
        stress = F(p.stress)
        first_element_f0 = F(4.906e6) * beta * fm.power(stress / avg_sub_moment, third)
        f0main = F(4.906e6) * beta * fm.power(stress / total_moment, third)
        weighted_moment = geo.find_subfault_moment(p.slipWeights, total_moment)

        fh_dist = opened(os.path.join(outdir, stem + "_distances_psa.out"))
        out.write_dist_psa_header(fh_dist, nsims, p.n_hypocenters, p.RandomHypocenters, p.isitecoordflag_reset,
                                  freq_out, nfout)
        fh_par.write("\n")

        sub_depth = geo.find_subfault_depth(np.arange(1, nw + 1), p.dw, p.FaultDip, p.h)
        sub_moment = weighted_moment
        # NumberOfPulsingSubs is called here with i0 = j0 = 0 (see the module docstring)
        n_active = np.ones((nl, nw), dtype=int)
        if p.iDynamicFlag != 0:
            for i in range(1, nl + 1):
                for j in range(1, nw + 1):
                    k = geo.number_of_pulsing_subs(0, 0, i, j, nl, nw, no_effective)
                    n_active[i - 1, j - 1] = 1 if k == 0 else k
        f0 = (first_element_f0 * fm.power(n_active.astype(F), -third)).astype(F)
        stress_param = (sub_moment * (lambda x: x * x * x)(f0 / (F(4.906e6) * beta))).astype(F)
        if p.i_rise_time == 1:
            risetime = np.full((nl, nw), rise_time_original, dtype=F)
        elif p.i_rise_time == 2:
            risetime = (one / f0).astype(F)
        else:
            fstop(ld_line(" ERROR: invalid value of i_rise_time, = ", p.i_rise_time))

        stage("f0", f0.ravel(order="F"))
        stage("nact", n_active.ravel(order="F"))
        stage("smom", sub_moment.ravel(order="F"))
        stage("rise", risetime.ravel(order="F"))
        stage("sdep", sub_depth)

        nsubfaults = nl * nw
        write_site_files = p.write_site_files
        iflag_sims = p.iflagpsa_avg_over_sims
        iflag_fas = p.iflagfas_avg

        def spectra(f, dist, const, scaling, moment, f0_sub, c4taper, fc4taper):
            return source_spectra(f, dist, const, scaling, moment, f0_sub, p, gsprd, c4taper, fc4taper)

        # ---------------------------------------------------------------- loop over sites
        for isite in range(1, p.numberOfSites + 1):
            _datx, time_start = date_and_time()
            site_lat = F(p.siteLocation[isite - 1, 0])
            site_lon = F(p.siteLocation[isite - 1, 1])
            print(ld_line("Working on Site #", isite, site_lat, site_lon))

            site_lat_degrees, site_lon_degrees = geo.site_coords_in_degrees(
                p.FaultLat, p.FaultLon, site_lat, site_lon, p.isitecoordflag)
            h_min_c = F(3.0)
            d3 = ff_subs.dist_3df(False, site_lat_degrees, site_lon_degrees, p.FaultLat, p.FaultLon, p.h,
                                  p.FaultStrike, p.FaultDip, F(0.0), p.FaultWidth, F(0.0), p.FaultLength, h_min_c)
            d_jb, rx_nga, ry_nga, d_cd2f = d3.d_jb, d3.rx_nga, d3.ry0_nga, d3.d_cd2f

            nn_fa = np.zeros(max(nfreq, 1), dtype=int)
            r_site, fi2 = geo.find_distance_and_azimuth(p.FaultLat, p.FaultLon, site_lat, site_lon,
                                                        p.isitecoordflag)
            alog_fas_sum = np.zeros(max(nfreq, 1), dtype=F)
            alog_psa_sum = np.zeros(max(nfreq, 1), dtype=F)
            n_fas_sum = np.zeros(max(nfreq, 1), dtype=int)
            n_psa_sum = np.zeros(max(nfreq, 1), dtype=int)
            alog_pga_sum = F(0.0)
            alog_pgv_sum = F(0.0)

            sub_distance = geo.subfault_distances(r_site, p.h, p.FaultStrike, fi2, p.FaultDip, p.dl, p.dw, nl, nw)
            inv_rij_sq = (one / (sub_distance * sub_distance)).astype(F)
            dur_path = dur_path_cmp(sub_distance, p.rpathdur, p.pathdur, p.durslope, p.ndur_hinges)
            dur_sub = (dur_path + risetime).astype(F)
            stage("sdist", sub_distance.ravel(order="F"))
            stage("dpath", dur_path.ravel(order="F"))
            stage("dsub", dur_sub.ravel(order="F"))
            avg_inv_rij_sq, _std = avg_std(inv_rij_sq.ravel(order="C"), 1)
            ravg = one / fm.sqrt(F(avg_inv_rij_sq))
            stage("ravg", ravg, F(avg_inv_rij_sq), F(0.0))

            # ------------------------------------------------------------ loop over hypocentres
            hypo_distance = np.zeros(max(p.n_hypocenters, 1), dtype=F)
            for ihypo in range(1, p.n_hypocenters + 1):
                if p.RandomHypocenters:
                    i0, j0 = geo.locate_hypocentre_randomly(rng, nl, nw)
                else:
                    i0, j0 = p.i0_in, p.j0_in
                print(ld_line(" Working on hypocenter # ", ihypo))
                print(ld_line(" located at i0, j0 = ", i0, j0))

                risetime_max = F(0.0)  # set here and never updated, as in Fortran
                ii = np.arange(1, nl + 1, dtype=F)[:, None] - F(i0)
                jj = np.arange(1, nw + 1, dtype=F)[None, :] - F(j0)
                with np.errstate(all="ignore"):
                    dist_hyp = fm.sqrt(fm.power(F(p.dl) * ii, F(2.0)) + fm.power(F(p.dw) * jj, F(2.0)))  # **2. is powf
                    delay = np.where((ii != 0) | (jj != 0), dist_hyp / vrup, F(0.0)).astype(F)
                t_arrive = (delay + sub_distance / beta).astype(F)
                # the Fortran loop tests t < t_arrive_min and t_end > t_end_max, which a NaN never passes
                t_arrive_min = F(np.fmin.reduce(t_arrive.ravel(), initial=F(10000.0)))
                t_end = (t_arrive + dur_sub).astype(F)
                t_end_max = F(np.fmax.reduce(t_end.ravel(), initial=F(0.0)))
                imax = jmax = 0  # not set by Fortran if no t_end is above 0 (every later use is then out of range)
                hit = np.flatnonzero(t_end.ravel(order="C") == t_end_max) if t_end_max > 0.0 else []
                if len(hit):  # first maximum in the i-outer, j-inner loop
                    imax, jmax = int(hit[0]) // nw + 1, int(hit[0]) % nw + 1
                npts_total = fm.fint((((t_end_max - t_arrive_min + F(p.tpadl)) + F(p.tpadt)) + risetime_max) / dt)
                npw2_total = fm.get_npw2(npts_total, 1.0)
                stage("hyp", isite, ihypo, i0, j0, npts_total, npw2_total)
                stage("hypt", t_arrive_min, t_end_max, risetime_max)
                stage("tarr", t_arrive.ravel(order="F"))
                stage("dely", delay.ravel(order="F"))

                if write_site_files and ihypo == 1:
                    with open(_site_file(outdir, stem, "times", isite), "w", newline="\n") as ft:
                        out.write_times_header(ft, npts_total, npw2_total)
                        for i in range(1, nl + 1):
                            for j in range(1, nw + 1):
                                out.write_times_row(
                                    ft, ihypo, i0, j0, i, j, t_arrive[i0 - 1, j0 - 1], t_arrive_min,
                                    t_arrive[i - 1, j - 1], risetime[i - 1, j - 1], risetime_max,
                                    dur_path[i - 1, j - 1], dur_sub[i - 1, j - 1], imax, jmax,
                                    t_arrive[imax - 1, jmax - 1], dur_sub[imax - 1, jmax - 1], t_end_max)

                hypo_distance[ihypo - 1] = geo.find_subfault_distance(r_site, p.h, p.FaultStrike, fi2,
                                                                      p.FaultDip, p.dl, p.dw, i0, j0)

                accum_fas = np.zeros(max(nfreq, 1), dtype=F)
                accum_psa = np.zeros(max(nfreq, 1), dtype=F)
                average_psa = np.zeros(max(nfreq, 1), dtype=F)
                average_fa = np.zeros(max(nfreq, 1), dtype=F)
                nn_fa[:] = 0
                accum_pga = F(0.0)
                accum_pgv = F(0.0)
                accum_dur_75_05 = F(0.0)
                accum_arias = F(0.0)
                min_pga = F(1.0e20)
                max_pga = F(0.0)

                for isim in range(1, nsims + 1):
                    total_wave = np.zeros(npw2_total, dtype=F)
                    for i in range(1, nl + 1):
                        for j in range(1, nw + 1):
                            dsub = dur_sub[i - 1, j - 1]
                            nsubsource = fm.fint(F(F(npadl) + F(dsub / dt)) + F(npadt))
                            ifftsub = fm.get_npw2(nsubsource, 1.0)
                            wave, hij, c4taper, fc4taper = computestochasticwave(
                                p, rng, npadl, sub_moment[i - 1, j - 1], sub_distance[i - 1, j - 1], f0main,
                                f0[i - 1, j - 1], dsub, p.iflagscalefactor, ifftsub, spectra,
                                stages=None if st is None else _SubStages(st))
                            stage("scal", hij, c4taper, fc4taper)
                            p.c4taper, p.fc4taper = c4taper, fc4taper
                            stage("wave", wave)

                            if isim == 1:
                                out.write_h_f0_row(
                                    fh_h, isite, ihypo, i0, j0, i, j, nsubfaults, sub_depth[j - 1],
                                    p.slipWeights[i - 1, j - 1], sub_distance[i - 1, j - 1],
                                    F(t_arrive[i - 1, j - 1] - t_arrive[i0 - 1, j0 - 1]), F(no_effective),
                                    F(n_active[i - 1, j - 1]), f0main, first_element_f0, f0[i - 1, j - 1], hij,
                                    p.iflagscalefactor, rise_time_original, dsub, sub_moment[i - 1, j - 1],
                                    F(total_moment / sub_moment[i - 1, j - 1]), stress_param[i - 1, j - 1])

                            # random delay of the subfault series ("stutter")
                            stutter = rng.ran1() * risetime[i - 1, j - 1]
                            ishift = fm.fint(((t_arrive[i - 1, j - 1] - t_arrive_min) + stutter) / dt)
                            nhigh = min(ifftsub, fm.wrap32(npw2_total - ishift))
                            stage("ints", isite, ihypo, isim, i, j, nsubsource, ifftsub, ishift, nhigh)
                            stage("stut", F(stutter), t_arrive[i - 1, j - 1], delay[i - 1, j - 1], dsub)
                            if nhigh > 0:
                                total_wave[ishift:ishift + nhigh] = total_wave[ishift:ishift + nhigh] + wave[:nhigh]

                    stage("total", total_wave)
                    if int(p.iPapaFlag) == 1:
                        total_wave, _n = mavropapa(total_wave, npw2_total, p.PapaGama, p.PapaNu, p.PapaT0, amag,
                                                   p.PapaPeak, dt)
                    stage("total2", total_wave)

                    pga = findpeakvalue(npw2_total, total_wave)
                    min_pga = F(min(min_pga, pga))
                    max_pga = F(max(max_pga, pga))
                    accum_pga = sum4averagey(accum_pga, pga, iflag_sims)

                    vel_total, _acc = acc2v(total_wave, dt, False)
                    pgv = findpeakvalue(npw2_total, vel_total)
                    accum_pgv = sum4averagey(accum_pgv, pgv, iflag_sims)

                    husid, _acc = accsqint(total_wave, dt, False)
                    husid_end = husid[npw2_total - 1]
                    with np.errstate(all="ignore"):
                        husid = (husid / husid_end).astype(F)
                    j05 = locate(husid, F(0.05)) + 1  # smsim.util.locate is 0-based, Fortran 1-based
                    j75 = locate(husid, F(0.75)) + 1
                    stage("husid", husid)
                    stage("simsc", pga, pgv, F(j05), F(j75), husid_end)
                    dur_j = F(F(j75 - j05) * dt)
                    accum_dur_75_05 = F(accum_dur_75_05 + fm.log10(dur_j))
                    arias_sim = F(F(pi / F(F(2.0) * F(981.0))) * husid_end)
                    accum_arias = F(accum_arias + fm.log10(arias_sim))

                    if write_site_files and ihypo == 1 and isim == 1:
                        with _open(_site_file(outdir, stem, "acc", isite)) as fa_:
                            out.writeacc(fa_, total_wave, npw2_total, pga, isim, isite, hypo_distance[ihypo - 1],
                                         d_cd2f, fpar, dt)
                        with _open(_site_file(outdir, stem, "husid", isite)) as fhus:
                            out.writehus(fhus, husid, npw2_total, arias_sim, dur_j, isim, isite,
                                         hypo_distance[ihypo - 1], d_cd2f, fpar, dt)

                    dur = F(F(npw2_total - 1) * dt - F(5.0))
                    psa = computeresponse(total_wave, dt, dur, p.damp, nfreq, freq)
                    stage("psa", psa)
                    for k in range(nfreq):
                        accum_psa[k] = sum4averagey(accum_psa[k], psa[k], iflag_sims)
                    fa = computefaccn(total_wave, npw2_total, dt, nfreq, freq)
                    stage("fa", fa)
                    sum4averagefa(accum_fas, fa, nfreq, nn_fa, iflag_fas)
                    stage("accum", accum_fas[:nfreq])
                    stage("nnfa", nn_fa[:nfreq])
                # ---------------------------------------------------------------- end of simulations

                average_pga = computeaveragey(accum_pga, nsims, iflag_sims)
                alog_pga_sum = F(alog_pga_sum + fm.log10(average_pga))
                average_pgv = computeaveragey(accum_pgv, nsims, iflag_sims)
                alog_pgv_sum = F(alog_pgv_sum + fm.log10(average_pgv))

                for k in range(nfreq):
                    average_psa[k] = computeaveragey(accum_psa[k], nsims, iflag_sims)
                    with np.errstate(all="ignore"):
                        if iflag_fas == 2 and accum_fas[k] == 0.0:
                            average_fa[k] = F(-9.99)
                        elif iflag_fas == 1:
                            average_fa[k] = F(accum_fas[k] / F(nn_fa[k]))
                        elif iflag_fas == 2:
                            average_fa[k] = fm.power(F(10.0), F(accum_fas[k] / F(nn_fa[k])))
                        elif iflag_fas == 3:
                            average_fa[k] = fm.sqrt(accum_fas[k])
                        else:
                            fstop(ld_line(" ERROR, iflagfas_avg not 1, 2, or 3; = ", iflag_fas))
                    if average_psa[k] > 0.0:
                        alog_psa_sum[k] = F(alog_psa_sum[k] + fm.log10(average_psa[k]))
                        n_psa_sum[k] += 1
                    if average_fa[k] > 0.0:
                        alog_fas_sum[k] = F(alog_fas_sum[k] + fm.log10(average_fa[k]))
                        n_fas_sum[k] += 1
                stage("avgpsa", average_psa[:nfreq])
                stage("avgfa", average_fa[:nfreq])
                stage("avgpg", average_pga, average_pgv, accum_dur_75_05)

                dur_75_05 = fm.power(F(10.0), F(accum_dur_75_05 / F(nsims)))
                arias = fm.power(F(10.0), F(accum_arias / F(nsims)))
                out.write_dur_row(fh_dur, isite, ihypo, i0, j0, hypo_distance[ihypo - 1], dur_75_05, arias)
            # -------------------------------------------------------------------- end of hypocentres

            with np.errstate(all="ignore"):
                avgavg_pga = fm.power(F(10.0), F(alog_pga_sum / F(p.n_hypocenters)))
                avgavg_pgv = fm.power(F(10.0), F(alog_pgv_sum / F(p.n_hypocenters)))
                avgavg_psa = fm.power(F(10.0), alog_psa_sum[:nfreq] / n_psa_sum[:nfreq].astype(F))
                avgavg_fas = fm.power(F(10.0), alog_fas_sum[:nfreq] / n_fas_sum[:nfreq].astype(F))
            avgavg_psa_out = np.zeros(max(nfout, 1), dtype=F)
            avgavg_fas_out = np.zeros(max(nfout, 1), dtype=F)
            for i in range(nfout):
                if freq_out[i] == F(-1.0):  # pgv
                    avgavg_psa_out[i] = avgavg_pgv
                    avgavg_fas_out[i] = F(-999.0)
                elif freq_out[i] >= F(99.0):  # pga
                    avgavg_psa_out[i] = avgavg_pga
                    avgavg_fas_out[i] = F(-999.0)
                else:
                    avgavg_psa_out[i] = yintrf(freq_out[i], freq[:nfreq], avgavg_psa)
                    avgavg_fas_out[i] = yintrf(freq_out[i], freq[:nfreq], avgavg_fas)
            stage("avgavgpsa", avgavg_psa)
            stage("avgavgfas", avgavg_fas)
            stage("avgavgpsa_out", avgavg_psa_out[:nfout])
            stage("avgavgfas_out", avgavg_fas_out[:nfout])
            stage("site1", avgavg_pga, avgavg_pgv, r_site, fi2)

            if write_site_files:
                with _open(_site_file(outdir, stem, "psa_fs", isite)) as fps:
                    amag = out.writepsa_fa(fps, freq, avgavg_pga, avgavg_pgv, min_pga, max_pga, avgavg_psa, nfreq,
                                           nsims, p.damp, amag, p.isitecoordflag, site_lat, site_lon, p.h, r_site,
                                           fi2, d_cd2f, avgavg_fas, isite, hypo_distance, p.n_hypocenters, fpar,
                                           nl, nw)

            out.write_dist_psa_row(fh_dist, isite, site_lat, site_lon, p.isitecoordflag, site_lat_degrees,
                                   site_lon_degrees, rx_nga, ry_nga, d_jb, d_cd2f, ravg, freq_out, avgavg_fas_out,
                                   avgavg_psa_out, nfout)

            _datx, time_stop = date_and_time()
            out.write_site_elapsed(fh_par, isite, time_diff(time_start, time_stop))
    finally:
        for fh in files:
            fh.close()


class _SubStages(dict):
    """Collects the stage values computestochasticwave reports and forwards them to the main stage list."""

    def __init__(self, sink):
        super().__init__()
        self.sink = sink

    def __setitem__(self, key, value):
        super().__setitem__(key, value)
        if key == "noise":
            self.sink.append(("noise", np.array(value, copy=True)))
        elif key == "avamp":
            self.sink.append(("avamp", value, F(0.0), F(0.0)))
