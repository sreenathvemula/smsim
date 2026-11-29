function g = gsprd_generalized_stafford(rmod, r_ref, g1_gsprd, rt_gsprd, g2_gsprd, xi_gsprd)
%GSPRD_GENERALIZED_STAFFORD  Generalized Stafford spreading (i_gsprd_option 6). REAL arithmetic.
%   Ports gsprd_generalized_stafford. Returns a double that holds the single.
F = @single;
rmod = F(rmod); r_ref = F(r_ref); g1 = F(g1_gsprd); rt = F(rt_gsprd); g2 = F(g2_gsprd); xi = F(xi_gsprd);
x = rmod / r_ref;
xt = rt / r_ref;
g = double(smsim.expf(g1 * smsim.logf(x) ...
    + (g2 - g1) * (F(1) / xi) * smsim.logf((smsim.powf(x, xi) + smsim.powf(xt, xi)) / (F(1) + smsim.powf(xt, xi)))));
end
