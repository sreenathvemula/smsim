function [rmod, f_ff] = rmod_calc(r, amag, p)
%RMOD_CALC  Point-source distance rmod (= Rps, km) and finite-fault factor f_ff (km). Ports rmod_calc.
%   r is the distance the params file expects (usually Rrup). p is a Params struct. iflag_f_ff = 0 gives f_ff = 0
%   and rmod = r. iflag 1: rmod = sqrt(r^2 + f_ff^2). iflag 2: rmod = r + f_ff. nlines_f_ff selects
%   log10 f_ff = c1 + c2*M (1), two lines (2), two lines joined by a cubic over DeltaM (3), the one-equation form of
%   case 3 (999) or Stafford's ln h(M) (1000). REAL arithmetic in the order of the Fortran statements, with powf,
%   expf, logf and log10f of the C runtime, so f_ff and rmod equal the Fortran values bit for bit (returned as
%   doubles that hold the singles). An invalid nlines or iflag prints the Fortran message and throws
%   smsim:FortranStop:Value.
F = @single;
if p.iflag_f_ff == 0
    rmod = double(F(r)); f_ff = 0;
    return
end
r = F(r); m = F(amag);
c1 = F(p.c1_log10_f_ff); c2 = F(p.c2_log10_f_ff); c3 = F(p.c3_log10_f_ff); c4 = F(p.c4_log10_f_ff);
mh = F(p.mh_f_ff); n = p.nlines_f_ff; ten = F(10);
pw = @smsim.powf;
switch n
    case 1
        f_ff = pw(ten, c1 + c2 * m);
    case 2
        if m <= mh, f_ff = pw(ten, c1 + c2 * m); else, f_ff = pw(ten, c3 + c4 * m); end
    case 3
        m1t = F(p.m1t_f_ff); m2t = F(p.m2t_f_ff);
        if m <= m1t
            f_ff = pw(ten, c1 + c2 * m);
        elseif m >= m2t
            f_ff = pw(ten, c3 + c4 * m);
        else
            m4calc = m - m1t;
            % m4calc**2.0 is folded to m4calc*m4calc by the compiler, m4calc**3.0 is a powf call
            f_ff = pw(ten, F(p.c0t_f_ff) + F(p.c1t_f_ff) * m4calc + F(p.c2t_f_ff) * (m4calc * m4calc) ...
                + F(p.c3t_f_ff) * pw(m4calc, F(3)));
        end
    case 999
        mt = (c1 - c3) / (c4 - c2);
        hx = pw(ten, c1 + c2 * mt);
        hrat = F(p.m1t_f_ff);   % get_params stores hrat (read as dm_f_ff) here for nlines = 999
        ht = hrat * hx;
        xi = (c4 - c2) * smsim.log10f(F(2)) / smsim.log10f(hrat);
        f_ff = pw(ten, smsim.log10f(ht) + c2 * (m - mt) ...
            + (c4 - c2) * (F(1) / xi) * smsim.log10f((pw(ten, xi * (m - mt)) + F(1)) / F(2)));
    case 1000   % Stafford: h_a = c1, h_b = c2, h_e = mh, h_g = c3, h_d = c4
        lnh = c1 + c2 * m + ((c2 - c3) / c4) * smsim.logf(F(1) + smsim.expf(-(c4 * (m - mh))));
        f_ff = smsim.expf(lnh);
    otherwise
        smsim.fstop({[smsim.ld_str(' within rmod_calc, nlines has an invalid value; nlines = ') smsim.ld_int(n)], ...
            smsim.ld_str(' STOP the program!')});
end
if p.iflag_f_ff == 1
    rmod = double(smsim.sqrtf(r * r + f_ff * f_ff)); f_ff = double(f_ff);
    return
end
if p.iflag_f_ff == 2
    rmod = double(r + f_ff); f_ff = double(f_ff);
    return
end
smsim.fstop({[smsim.ld_str(' In rmod_calc, iflag = ') smsim.ld_int(p.iflag_f_ff) smsim.ld_str(' is not valid; QUITTING')]});
end
