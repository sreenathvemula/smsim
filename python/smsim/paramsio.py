"""Echo of the params file and the program banner (ports of write_params and banner).

write_params(fh, params, tdflag) writes to the open text file fh what the Fortran write_params writes
to unit nout, line for line, so that a summary file starts with the same text as the Fortran one.
"""

from .fortran_io import es_, f_, i_, ld_line, sp

REVISION_DATE = "08Jul22"  # revision_date in banner


def banner(fh):
    """Write the SMSIM revision-date banner to fh. Ports banner(nu)."""
    fh.write("\n")
    fh.write("   ***************** SMSIM, " + REVISION_DATE + " Version  ************************\n")
    fh.write("\n")


def _w(fh, text=""):
    fh.write(text + "\n")


def write_params(fh, params, tdflag):
    """Write the parameters held in params to fh in the layout of the params file. Ports write_params.

    tdflag False stops after the random-vibration parameters (and the Trms4osc file names); True
    continues with the window and timing parameters of the time-domain method.
    """
    p = params
    _w(fh, " !Title:")
    _w(fh, "    " + p.title.ljust(70)[:70])

    _w(fh, " !rho, beta, prtitn, rtp, fs:")
    _w(fh, "  " + f_(5, 2, p.rho) + " " + f_(5, 2, p.beta) + " " + f_(5, 3, p.prtitn) + " " + f_(4, 2, p.rtp)
       + " " + f_(4, 2, p.fs))

    for line in (
        " !spectral shape: source number, pf_a, pd_a, pf_b, pd_b",
        " !  (1=Single Corner;2=Joyner;3=A93;...;8=Jena;9=AS00;10=A05;"
        "11=Generalized multiplicative 2-corner; 12=Generalized additive 2-corner)",
        " !  pf, pd (1-corner spectrum = 1/(1+(f/fc)**pf)**pd; 0.0 otherwise)",
        " !  (usual model: pf=2.0,pd=1.0; Butterworth: pf=4.0,pd=0.5)",
        " !  (Note: power of high freq decay --> pf*pd)",
        " !  NOTE: see a params file for more complete description of parameters",
    ):
        _w(fh, line)
    _w(fh, "  " + i_(2, p.numsource) + "".join(" " + f_(4, 2, v) for v in (p.pf_a, p.pd_a, p.pf_b, p.pd_b)))

    _w(fh, " ! stress specification:  istress_model, scoeff01, scoeff02, scoeff03, scoeff04, scoeff05")
    _w(fh, " !  (see params file for meaning of params)")
    _w(fh, " " + i_(2, p.istress_model) + "".join(
        " " + es_(11, 4, v) for v in (p.scoeff01, p.scoeff02, p.scoeff03, p.scoeff04, p.scoeff05)))

    _w(fh, " ! spectral scaling:  c1_fa, c2_fa, amagc4fa, c1_eps, c2_eps, amagc4eps, mag4eps1")
    _w(fh, " !  (fbdfa, amagc for Joyner model, usually 4.0, 7.0)")
    _w(fh, " !  (not used for srce 3, but placeholders still needed)")
    _w(fh, " !  NOTE: see ofr.params for more complete description of parameters")
    _w(fh, "".join((" " + es_(10, 3, p.c1_fa), " " + es_(10, 3, p.c2_fa), " " + f_(5, 2, p.amagc4fa),
                    " " + es_(10, 3, p.c1_eps), " " + es_(10, 3, p.c2_eps), " " + f_(5, 2, p.amagc4eps),
                    f_(5, 2, p.mag4eps1))))

    _w(fh, " !")
    _w(fh, " !finite_fault factor specification:")
    _w(fh, "DeltaM (0 0 0 0 0 0 0 if a finite-fault factor is not to be used)")  # a comment line splits the source string
    _w(fh, " !")
    _w(fh)  # write(nout,'(a)') with no item: the text after it is a comment
    for line in (
        " !    If iflag_f_ff = 1: rps = sqrt(r^2 + f_ff^2))",
        " !    If iflag_f_ff = 2: rps =  r + f_ff",
        " !   Use rps in the calculations (this variable is called rmod in the code; it should be changed to rps to",
        " !   reflect my current preferred terminology.  I do not have time to do this now).",
        " !  Specification of the finite-fault factor h:",
        " !    If nlines = 1",
        " !      log10(f_ff) = c1 + c2*amag",
        " !    If nlines = 2",
        " !      log10(f_ff) = c1 + c2*amag  for amag<Mh",
        " !      log10(f_ff) = c3 + c4*amag  for amag>=Mh",
        " !      where Mh is determined by the intersection of the two lines",
        " !      (this is computed in the program)",
        " !    If nlines = 3",
        " !      log10(f_ff) = c1 + c2*amag  for amag<Mh-DeltaM/2",
        " !      log10(f_ff) = c3 + c4*amag  for amag>=Mh+DeltaM/2",
        " !      log10(f_ff) given by a cubic in amag between the two lines (this",
        " !        produces a smooth transition over the magnitude range DeltaM",
        " !    If nlines = 999, uses a single equation approximation of the nlines=3 spreading function, as discussed"
        " in generalize_boore-thompson_2015_finite-fault_factor.v3.pdf, included in the SMSIM distribution file",
        " !    If nlines = 1000, implements Staffords equation, with h_a = c1, h_b = c2, h_g = c3, h_d = c4, and"
        " h_e = DeltaM",
    ):
        _w(fh, line)

    _w(fh, ld_line(p.iflag_f_ff, p.nlines_f_ff, p.c1_log10_f_ff, p.c2_log10_f_ff, p.c3_log10_f_ff,
                   p.c4_log10_f_ff, p.dm_f_ff))
    _w(fh, "    " + " mh_f_ff, m1t_f_ff, m2t_f_ff = " + "".join(" " + f_(5, 2, v) for v in (
        p.mh_f_ff, p.m1t_f_ff, p.m2t_f_ff)))
    _w(fh, "    " + " c0t_f_ff, c1t_f_ff, c2t_f_ff, c3t_f_ff = " + "".join(" " + es_(10, 3, v) for v in (
        p.c0t_f_ff, p.c1t_f_ff, p.c2t_f_ff, p.c3t_f_ff)))

    _w(fh, " i_gsprd_option = " + " " + i_(1, p.i_gsprd_option))
    _w(fh, "  r1_dmb_gsprd, pgsprd_r_le_r1_lf, pgsprd_r_le_r1_hf, pgsprd_r_gt_r1, ft1_dmb_gsprd, ft2_dmb_gsprd = ")
    _w(fh, " " + f_(6, 2, p.r1_dmb_gsprd) + "".join(" " + f_(5, 2, v) for v in (
        p.pgsprd_r_le_r1_lf, p.pgsprd_r_le_r1_hf, p.pgsprd_r_gt_r1, p.ft1_dmb_gsprd, p.ft2_dmb_gsprd)))

    if p.i_gsprd_option == 6:
        _w(fh, " gsprd: r_ref, g1_gsprd, rt_gsprd, g2_gsprd, grat_gsprd, xi_gsprd  (Usually set r_ref = 1.0 km)")
        _w(fh, "  " + f_(7, 3, p.r_ref))
        vals = (p.g1_gsprd, p.rt_gsprd, p.g2_gsprd, p.grat_gsprd, p.xi_gsprd)
        _wrap4(fh, vals)
    elif p.i_gsprd_option == 7:
        _w(fh, " gsprd: r_ref, g1_gsprd, rt_gsprd, gf_gsprd  (Usually set r_ref = 1.0 km)")
        _w(fh, "  " + f_(7, 3, p.r_ref))
        _wrap4(fh, (p.g1_gsprd, p.rt_gsprd, p.g2_gsprd))
    else:
        _w(fh, " gsprd: r_ref, nsegs, (rlow(i), a_s, b_s, m_s(i))  (Usually set r_ref = 1.0 km)")
        _w(fh, "  " + f_(6, 2, p.r_ref))
        _w(fh, "  " + i_(3, p.nsprd_segs))
        for i in range(p.nsprd_segs):
            _w(fh, "  " + f_(7, 2, p.rlow[i]) + " " + es_(10, 3, p.a_s[i]) + " " + es_(10, 3, p.b_s[i]) + " "
               + f_(4, 2, p.m_s[i]))

    if p.fr1 < 0:
        _w(fh, " q: fr1, Q0, eta_a, eta_b, eta_g, c_q")
        _w(fh, " " + f_(6, 4, p.fr1) + " " + f_(7, 2, p.qr1) + "".join(" " + f_(6, 4, v) for v in (
            p.s1, p.ft1, p.ft2)) + " " + f_(4, 2, p.c_q))
    else:
        _w(fh, " q: fr1, Qr1, s1, ft1, ft2, fr2, qr2, s2, c_q")
        _w(fh, "  " + f_(7, 3, p.fr1) + " " + f_(7, 2, p.qr1) + " " + f_(6, 3, p.s1) + "".join(
            " " + f_(7, 3, v) for v in (p.ft1, p.ft2, p.fr2)) + " " + f_(7, 2, p.qr2) + " " + f_(6, 3, p.s2)
           + " " + f_(4, 2, p.c_q))

    _w(fh, " source duration: weights of 1/fa, 1/fb")
    _w(fh, "  " + f_(4, 2, p.w_fa) + " " + f_(4, 2, p.w_fb))

    _w(fh, " path duration: nknots, (rdur(i), dur(i), slope of last segment")
    _w(fh, "  " + i_(3, p.nknots))
    for i in range(p.nknots):
        _w(fh, "  " + f_(6, 1, p.rdur[i]) + " " + f_(6, 2, p.dur[i]))
    _w(fh, "  " + es_(10, 3, p.slast))

    _w(fh, " site amplification: namps, (famp(i), amp(i))")
    _w(fh, "  " + i_(3, p.namps))
    for i in range(p.namps):
        _w(fh, "  " + f_(7, 3, p.famp[i]) + " " + f_(6, 3, p.amp[i]))

    _w(fh, " site diminution parameters: fm, akappa, dkappadmag, amagkref")
    _w(fh, "  " + f_(7, 3, p.fm) + " " + es_(10, 3, p.akappa) + " " + es_(10, 3, p.dkappadmag) + " "
       + f_(4, 2, p.amagkref))

    _w(fh, " low-cut filter parameters: fcut, nslope")
    _w(fh, "  " + f_(7, 3, p.fcut) + " " + i_(2, 2 * p.norder))

    _w(fh, " high-cut filter parameters: ")
    _w(fh, "   itype_hcfilt")
    _w(fh, "     0=no high-cut filter (but the other parameters are needed as placeholders)")
    _w(fh, "     1=raised half cycle of cosine")
    _w(fh, "     2= quarter cycle of a cosine")
    _w(fh, "     fhc1, fhc2 (low and high frequency")
    _w(fh, "     eta_hcfilt (power of cosine)")
    _w(fh, ld_line(p.itype_hcfilt, p.fhc1, p.fhc2, p.eta_hcfilt))

    if not tdflag:
        _w(fh, " parameters for rv calcs: zup, eps_int, amp_cutoff, osc_crrctn")
        _w(fh, "  " + f_(6, 2, p.zup) + " " + es_(10, 3, p.eps_int) + " " + es_(10, 3, p.amp_cutoff) + " "
           + i_(2, p.osc_crrctn))
        if 3 <= p.osc_crrctn <= 5:
            _w(fh, " WNA Trms4osc coefficients from file " + p.wna_trms4osc_pars_file_name.strip(" \t"))
            _w(fh, " ENA Trms4osc coefficients from file " + p.ena_trms4osc_pars_file_name.strip(" \t"))
        return

    _w(fh, " window params: indxwind(0=box,1=exp),  taper, eps_w, eta_w, f_tb2te, f_te_xtnd")
    _w(fh, "  " + i_(1, p.indxwind) + " " + f_(4, 2, p.taper) + " " + f_(5, 2, p.eps_w) + " " + f_(6, 3, p.eta_w)
       + " " + f_(4, 1, p.f_tb2te) + " " + f_(4, 1, p.f_te_xtnd))
    _w(fh, " timing stuff: dur_fctr, dt, tshift, seed, nsims, iran_type")
    _w(fh, "  " + f_(4, 2, p.dur_fctr) + " " + f_(6, 4, p.dt) + " " + f_(6, 2, p.tshift) + " " + f_(6, 1, p.seed)
       + " " + i_(4, p.nsims) + " " + i_(1, p.iran_type))


def _wrap4(fh, vals):
    """Format 4(1x,4x,f6.2): four values per record, the format starts a new record for the rest."""
    for k in range(0, len(vals), 4):
        _w(fh, "".join(sp(5) + f_(6, 2, v) for v in vals[k:k + 4]))
