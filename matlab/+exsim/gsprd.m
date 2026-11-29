function y = gsprd(g, r)
%GSPRD  Geometrical spreading at distance r (km, scalar) for the setup g of exsim.gsprd_f_params, single. Ports gsprd_f.
y = single(smsim.gsprd_f(g, single(r)));
end
