function h = h4rjb2rrup_f(rjb, amag, case_h4rjb2rrup, mech, m1, h1, m2, h2, c1, c2, c3) %#ok<INUSL>
%H4RJB2RRUP_F  Pseudodepth h (km) for converting Rjb to Rrup, Rrup = sqrt(Rjb^2 + h^2). Ports h4rjb2rrup_f.
%   case 0: no conversion (h = 0). Case 1: h = h1 for M <= m1, h2 for M >= m2, else
%   h1 + c1*(M-m1) + c2*(M-m1)^2 + c3*(M-m1)^3. Case 2: CY14 Ztor(M), with the reverse-slip equation if
%   mech == 3. rjb is unused (kept for the Fortran signature). REAL arithmetic; returns a double that holds the single.
%   Another case prints the Fortran message and throws smsim:FortranStop:Value.
F = @single;
if case_h4rjb2rrup == 0, h = 0; return, end
if case_h4rjb2rrup == 1
    amag = F(amag); m1 = F(m1); h1 = F(h1); m2 = F(m2); h2 = F(h2); c1 = F(c1); c2 = F(c2); c3 = F(c3);
    if amag <= m1, h = double(h1); return, end
    if amag >= m2, h = double(h2); return, end
    d = amag - m1;   % REAL arithmetic in the Fortran order: **2 and **3 are products
    h = double(h1 + c1 * d + c2 * (d * d) + c3 * (d * d * d));
    return
end
if case_h4rjb2rrup == 2
    amag = F(amag);
    if mech == 3
        t = smsim.fmax(F(2.704) - F(1.226) * smsim.fmax(amag - F(5.849), F(0)), F(0));
    else
        t = smsim.fmax(F(2.673) - F(1.136) * smsim.fmax(amag - F(4.970), F(0)), F(0));
    end
    h = double(t * t);
    return
end
smsim.fstop({smsim.ld_str(' Could not find case for iflag; QUITTING')});
end
