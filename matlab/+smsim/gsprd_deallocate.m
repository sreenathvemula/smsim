function v = gsprd_deallocate(s) %#ok<INUSD>
%GSPRD_DEALLOCATE  Entries gsprd_f_deallocate, gsprd_q_f_deallocate, gsprd_q_avg_f_deallocate: they free the Fortran
%   work arrays and return 1.0. The setup structs of this package are values, so nothing is left to free.
v = 1;
end
