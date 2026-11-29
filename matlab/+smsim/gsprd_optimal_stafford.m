function g = gsprd_optimal_stafford(rmod, rrup, r_ref, g1_gsprd, rt_gsprd, g2_gsprd)
%GSPRD_OPTIMAL_STAFFORD  Optimal Stafford spreading (i_gsprd_option 7). Uses rrup and rmod. REAL arithmetic.
%   Ports gsprd_optimal_stafford. Returns a double that holds the single.
F = @single;
rmod = F(rmod); rrup = F(rrup); r_ref = F(r_ref); g1 = F(g1_gsprd); rt = F(rt_gsprd); g2 = F(g2_gsprd);
% rrup**2.0 is folded to rrup*rrup by the compiler
g = double(smsim.expf(g1 * smsim.logf(rmod) ...
    + F(0.5) * (g2 - g1) * smsim.logf((rrup * rrup + rt * rt) / (r_ref * r_ref + rt * rt))));
end
