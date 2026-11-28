"""Output files of EXSIM_DMB (ports of writeAcc, writeHUS, writePSA_FA and the header and record
writes that the main program makes itself).

Each function writes to a text file object `out` (opened by the caller, newline="\\n"), using the
Fortran format of the original, so that the files can be compared token by token with the files of
the Fortran program. fpar (name of the parameters file) is written padded to 120 characters, as the
character*120 variable is in Fortran.

Public API
    writeacc, writehus, writepsa_fa                  per-site files (acc, husid, psa_fs)
    write_h_f0_header / write_h_f0_row               <stem>_h_f0.out
    write_dur_header / write_dur_row                 <stem>_hypo_info_dur_75_05.out
    write_times_header / write_times_row             <stem>_times_sNNN.out
    f4head_for, write_dist_psa_header / _row         <stem>_distances_psa.out
    write_site_elapsed                               the "For site" line of <stem>_parameters.out
"""

import numpy as np

from smsim.f32math import pi as _pi32
from smsim.fortran_io import es_, f_, ffmt, i_

from . import _f32 as fm

F32 = np.float32


def _fmt(fmt, *vals):
    """ffmt with the blanks of the Fortran source format removed (they carry no meaning outside quotes)."""
    return ffmt(fmt.replace(" ", ""), *vals)


def site_w(width, isite):
    """Width of an integer field that holds a site number: the Fortran width, or more when the number needs more
    digits (Fortran prints *** then, and the site files of sites 1000 and above would all get the name ***)."""
    return max(width, len(str(isite)))


def _fpar(fpar):
    return fpar[:120].ljust(120)


def anint10(amag):
    """anint(amag*10)/10. in REAL: round to one decimal, halves away from zero."""
    x = F32(F32(amag) * F32(10.0))
    r = F32(np.floor(abs(float(x)) + 0.5)) * F32(np.sign(x))
    return F32(r / F32(10.0))


def writeacc(out, total_wave, npts, peak_value, isim, isite, hypo_distance, fault_distance, fpar, dt):
    """Acceleration time series file. Ports writeAcc. dt (s) is the COMMON value, float32."""
    dt = F32(dt)
    out.write("**********************************************\n")
    out.write("*******  Acceleration Time Series ************\n")
    out.write("*** Site #" + i_(site_w(4, isite), isite) + "\n")
    out.write("*** trial " + i_(4, isim) + "\n")
    out.write("Input Parameters file =  " + _fpar(fpar) + "\n")
    out.write(i_(6, npts) + " samples\n")
    out.write("dt: " + f_(6, 3, dt) + " sec\n")
    out.write("data format: (1x,f8.3,1p,2x,e11.4)\n")
    out.write("maximum absolute acceleration:" + f_(7, 2, peak_value) + "\n")
    out.write("fault Dis.(km)=" + f_(8, 2, fault_distance) + "\n")
    out.write("Hypo  Dis.(km)=" + f_(8, 2, hypo_distance) + "\n")
    out.write("  time(s) acc(cm/s**2)\n")
    t = np.arange(npts, dtype=F32) * dt
    out.write("".join(" " + f_(8, 3, ti) + "  " + es_(11, 4, v) + "\n" for ti, v in zip(t, total_wave[:npts])))


def writehus(out, husid, npts, arias, dur_75_05, isim, isite, hypo_distance, fault_distance, fpar, dt):
    """Husid time series file with Arias intensity and 75%-5% duration. Ports writeHUS."""
    dt = F32(dt)
    out.write("**********************************************\n")
    out.write("*******  Husid Time Series ************\n")
    out.write("*** Site #" + i_(site_w(4, isite), isite) + "\n")
    out.write("*** trial " + i_(4, isim) + "\n")
    out.write("Input Parameters file =  " + _fpar(fpar) + "\n")
    out.write(i_(6, npts) + " samples\n")
    out.write("dt: " + f_(6, 3, dt) + " sec\n")
    out.write("data format: (1x,f8.3,1p,2x,e11.4)\n")
    out.write(_fmt("(a,1x,1pe10.3)", " Arias intensity = ", F32(arias)) + "\n")
    out.write(_fmt("(a,1x,1pe10.3)", " 75%-5% duration = ", F32(dur_75_05)) + "\n")
    out.write("fault Dis.(km)=" + f_(8, 2, fault_distance) + "\n")
    out.write("Hypo  Dis.(km)=" + f_(8, 2, hypo_distance) + "\n")
    out.write("     time       husid\n")
    t = np.arange(npts, dtype=F32) * dt
    out.write("".join(" " + f_(8, 3, ti) + " " + es_(11, 4, v) + "\n" for ti, v in zip(t, husid[:npts])))


def writepsa_fa(out, freq, average_pga, average_pgv, min_pga, max_pga, average_psa, nfreq, nsims, damp,
                amag, isitecoordflag, site_lat, site_lon, depth, r, azimuth, fault_distance, average_fa,
                isite, hypo_distance, n_hypocenters, fpar, nl, nw):
    """Average PSA and Fourier spectrum file of one site. Ports writePSA_FA.

    Returns amag rounded to one decimal, which Fortran stores back in the caller's variable
    (amag = anint(amag*10)/10) and the main program goes on to use. hypo_distance, nl and nw are
    arguments that the Fortran routine does not use.
    """
    pi = _pi32()
    twopi = F32(2.0) * pi
    w = out.write
    w("**********************************************\n")
    w(_fmt("(a, 1x,i5, a, 1x,i4, a)", "*******  Average PSA and Fourier spectrum over ", nsims,
           " simulations and ", n_hypocenters, " hypocenters *******") + "\n")
    w("*******     Site #" + i_(site_w(4, isite), isite) + "\n")
    w("damping: " + i_(3, int(F32(damp))) + "%\n")
    w(i_(4, nfreq) + " samples\n")
    amag = anint10(amag)
    w("Mag.                               = " + f_(8, 2, amag) + "\n")
    w("Type of site location (1=lat,long; 2=R,Az; 3=N,E): " + i_(1, isitecoordflag) + "\n")
    w(_fmt("(a,2(1x,es10.3))", "Site coordinates: ", F32(site_lat), F32(site_lon)) + "\n")
    w("depth                              = " + f_(8, 2, depth) + "\n")
    w("distance from fault origin to site = " + f_(8, 2, r) + "\n")
    w("azimuth from fault origin to site  = " + f_(8, 2, azimuth) + "\n")
    w("fault Dis.(km)                     = " + f_(8, 2, fault_distance) + "\n")
    w("Input Parameters file =  " + _fpar(fpar) + "\n")
    w(" data format: (1x,f10.3, 1p, 1x,e11.4, 5x,e11.4, 2x,e11.4, 1x,e11.4)\n")
    w(_fmt("(3x,a, 5x,a, 1x,a, 1x,a, 1x,a, 3x,a, 8x,a, 8x,a)", "freq(Hz)", "per(s)", "FAS(cm/sec)",
           "avgPSA(cm/s**2)", "avgPSV(cm/s)", "avgSD(cm)", "minY", "maxY") + "\n")
    w(_fmt("(1x,f10.3, 8x,a3, 9x,a3, 1p, 13x,a3, 2x,e11.4, 9x,a3)", F32(-1.0), "NaN", "NaN", "NaN",
           F32(average_pgv), "NaN") + "\n")
    w(_fmt("(1x,f10.3, 1x,f10.3, 9x,a3, 5x,es11.4, 10x,a3, 9x,a3, 1x,es11.4, 1x,es11.4)", F32(999.9),
           F32(0.0), "NaN", F32(average_pga), "NaN", "NaN", F32(min_pga), F32(max_pga)) + "\n")
    for i in range(nfreq):
        omega = twopi * F32(freq[i])
        omega_sq = fm.power(omega, F32(2.0))  # omega**2.0 is powf
        per = F32(1.0) / F32(freq[i])
        psa = F32(average_psa[i])
        if average_fa[i] > 0:
            w(_fmt("(1x,f10.3, 1x,f10.3, 1p, 1x,e11.4, 5x,e11.4, 2x,e11.4, 1x,e11.4)", F32(freq[i]), per,
                   F32(average_fa[i]), psa, F32(psa / omega), F32(psa / omega_sq)) + "\n")
        else:
            w(_fmt("(1x,f10.3, 1x,f10.3, 9x,a3, 1p, 5x,e11.4, 1x,e11.4, 1x,e11.4)", F32(freq[i]), per, "NaN",
                   psa, F32(psa / omega), F32(psa / omega_sq)) + "\n")
    w("\n\n")
    return amag


def write_h_f0_header(out):
    """Header line of <stem>_h_f0.out."""
    out.write(_fmt("(2x,a, 1x,a, 2x,a, 2x,a, 3x,a, 3x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, "
                   "5x,a, 1x,a, 9x,a, 8x,a, 1x,a, 3x,a, 4x,a, 7x,a, 1x,a, 4x,a, 1x,a, 2x,a, 1x,a)",
                   "isite", "ihyp", "i0", "j0", "i", "j", "nsubs", "SubFaultDepth", "slipWeights",
                   "subfaultDistance", "Diff_T_arrive", "NoOfEffectiveSubfaults", "NumberOfActiveSubs",
                   "f0main", "1stElmntF0", "f0", "hij", "iflagscalefactor", "1/f0main", "1/1stF0", "1/f0",
                   "riset_orig", "dur_sub", "subFaultM0", "Tot/subM0", "SubFaultStressParam") + "\n")


def write_h_f0_row(out, isite, ihypo, i0, j0, i, j, nsubfaults, depth, slip_weight, subfault_distance,
                   diff_t_arrive, n_effective, n_active, f0main, first_element_f0, f0, hij,
                   iflagscalefactor, rise_orig, dur_sub, moment, tot_over_sub, stress_param):
    """One subfault line of <stem>_h_f0.out (arguments in the order of the Fortran write; i, j are 1-based)."""
    F = F32
    out.write(_fmt(f"(4x,i{site_w(3, isite)}, 2x,i3, 1x,i3, 1x,i3, 1x,i3, 1x,i3, 1x,i5, 4x,es10.3, 1x,es11.4, 7x,es10.3, "
                   "4x,es10.3, 18x,f5.1, 14x,f5.1, 4(1x,es10.3), 16x,i1, 7(1x,es10.3), 10x,es10.3)",
                   isite, ihypo, i0, j0, i, j, nsubfaults, F(depth), F(slip_weight), F(subfault_distance),
                   F(diff_t_arrive), F(n_effective), F(n_active), F(f0main), F(first_element_f0), F(f0),
                   F(hij), iflagscalefactor, F(F(1.0) / F(f0main)), F(F(1.0) / F(first_element_f0)),
                   F(F(1.0) / F(f0)), F(rise_orig), F(dur_sub), F(moment), F(tot_over_sub),
                   F(stress_param)) + "\n")


def write_dur_header(out):
    """Header line of <stem>_hypo_info_dur_75_05.out."""
    out.write(_fmt("(2x,a, 1x,a, 2x,a, 2x,a, 9x,a, 1x,a, 1x,a)", "isite", "ihyp", "i0", "j0", "Rhyp",
                   "dur_75_05", "arias(cm/s)") + "\n")


def write_dur_row(out, isite, ihypo, i0, j0, hypo_distance, dur_75_05, arias):
    """One record of <stem>_hypo_info_dur_75_05.out."""
    out.write(_fmt(f"(4x,i{site_w(3, isite)}, 2x,i3, 1x,i3, 1x,i3, 1x,es12.5, 1x,f9.2, 1x,es10.3)", isite, ihypo, i0, j0,
                   F32(hypo_distance), F32(dur_75_05), F32(arias)) + "\n")


def write_times_header(out, npts_total_wave, npw2_total_wave):
    """The first lines of <stem>_times_sNNN.out (counts, blank line, column header)."""
    out.write(_fmt("(1x,a,i8, 1x,a,i8)", "nptsTotalWave = ", npts_total_wave, "npw2TotalWave = ",
                   npw2_total_wave) + "\n")
    out.write("\n")
    out.write(_fmt("(1x,a, 2x,a, 2x,a, 3x,a, 3x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, "
                   "1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a)",
                   "itr", "i0", "j0", "i", "j", "t_arrive(i0,j0)", "t_arrive_min", "t_arrive(i,j)",
                   "risetime(i,j)", "risetime_max", "dur_path(i,j)", "dur_sub(i,j)",
                   "t_arrive(i,j)+dur_sub(i,j)", "imx", "jmx", "t_arrive(imax,jmax)", "dur_sub(imax,jmax)",
                   "t_arrive(imax,jmax)+dur_sub(imax,jmax)", "risetime_max", "t_end_max") + "\n")


def write_times_row(out, ihypo, i0, j0, i, j, t_arrive_hypo, t_arrive_min, t_arrive_ij, risetime_ij,
                    risetime_max, dur_path_ij, dur_sub_ij, imax, jmax, t_arrive_max, dur_sub_max, t_end_max):
    """One subfault record of the times file. t_arrive_max and dur_sub_max belong to subfault (imax, jmax)."""
    F = F32
    out.write(_fmt("(5(1x,i3), 8x,f8.1, 5x,f8.1, 6x,f8.1, 6x,f8.1, 5x,f8.1, 5x,f9.2, 4x,f9.2, 19x,f8.1, "
                   "2(1x,i3), 12x,f8.1, 11x,f8.1, 31x,f8.1, 5x,f8.1, 2x,f8.1)",
                   ihypo, i0, j0, i, j, F(t_arrive_hypo), F(t_arrive_min), F(t_arrive_ij), F(risetime_ij),
                   F(risetime_max), F(dur_path_ij), F(dur_sub_ij), F(F(t_arrive_ij) + F(dur_sub_ij)),
                   imax, jmax, F(t_arrive_max), F(dur_sub_max), F(F(t_arrive_max) + F(dur_sub_max)),
                   F(risetime_max), F(t_end_max)) + "\n")


def f4head_for(freq_out):
    """The 5-character frequency label of the distances_psa header (f5.2, or 0 + f4.2 for 0 <= f < 10)."""
    if freq_out < 0.0 or freq_out >= 10.0:
        return f_(5, 2, F32(freq_out))
    return "0" + f_(4, 2, F32(freq_out))


def write_dist_psa_header(out, nsims, n_hypocenters, random_hypocenters, isitecoordflag_reset, freq_out, nfout):
    """The text above the data lines of <stem>_distances_psa.out."""
    kind = " random hypocenters." if random_hypocenters else " specified hypocenter."
    out.write(_fmt("(a, 1x,i4, a, 1x,i4, a)",
                   " Average motions, where for each site the motions are averaged over ", nsims,
                   " simulations and ", n_hypocenters, kind) + "\n")
    if isitecoordflag_reset:
        out.write("\n")
        out.write(" move_site = .TRUE. and isitecoordflag = 2, so the sites are along a radial\n")
        out.write(" line starting at the midpoint of the upper edge of the fault; isitecoordflag was reset to 3.\n")
        out.write(" The site coordinates below, however, are relative to the fault origin.\n")
        out.write("\n")
    heads = [f4head_for(freq_out[i]) for i in range(nfout)]
    items = ["isite", "sitecoord(1)", "sitecoord(2)", "isitecoordflag", "site_lat_degrees",
             "site_lon_degrees", "Rx", "Ry", "d_jb", "d_cd2f", "Ravg"]
    for h in heads:
        items += ["freq", "FAS" + h, "psa" + h]
    out.write(_fmt("(1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 7x,a, 7x,a, 5x,a, 3x,a, 5x,a, "
                   f"{max(nfout, 1)}(7x,a4, 4x,a8, 4x,a8))", *items) + "\n")


def write_dist_psa_row(out, isite, site_lat, site_lon, isitecoordflag, lat_deg, lon_deg, rx, ry, d_jb,
                       d_cd2f, ravg, freq_out, fas_out, psa_out, nfout):
    """One site record of <stem>_distances_psa.out."""
    F = F32
    vals = [isite, F(site_lat), F(site_lon), isitecoordflag, F(lat_deg), F(lon_deg), F(rx), F(ry), F(d_jb),
            F(d_cd2f), F(ravg)]
    for i in range(nfout):
        vals += [F(freq_out[i]), F(fas_out[i]), F(psa_out[i])]
    out.write(_fmt(f"(1x,i{site_w(5, isite)}, 4x,f9.3, 4x,f9.3, 14x,i1, 8x,f9.3, 8x,f9.3, 1x,f8.2, 1x,f8.2, 1x,f8.2, "
                   f"1x,f8.2, 1x,f8.2, {max(nfout, 1)}(1x,es10.3, 1x,es11.4, 1x,es11.3))", *vals) + "\n")


def write_site_elapsed(out, isite, time_elapsed):
    """The elapsed-time line that the main program appends to the parameters file after each site."""
    out.write(_fmt(f"(1x,a, 1x,i{site_w(2, isite)}, a,f6.2)", " For site ", isite, " elapsed time (sec) = ", F32(time_elapsed)) + "\n")
