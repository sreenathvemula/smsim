function write_dist_psa_row(fid, isite, site_lat, site_lon, isitecoordflag, lat_deg, lon_deg, rx, ry, d_jb, d_cd2f, ravg, freq_out, fas_out, psa_out, nfout)
%WRITE_DIST_PSA_ROW  One site record of <stem>_distances_psa.out.
F = @single;
vals = {int32(isite), F(site_lat), F(site_lon), int32(isitecoordflag), F(lat_deg), F(lon_deg), F(rx), F(ry), F(d_jb), ...
    F(d_cd2f), F(ravg)};
for i = 1:nfout
    vals = [vals, {F(freq_out(i)), F(fas_out(i)), F(psa_out(i))}]; %#ok<AGROW>
end
fprintf(fid, '%s\n', exsim.fmt_(['(1x,i' sprintf('%d', exsim.site_w(5, isite)) ', 4x,f9.3, 4x,f9.3, 14x,i1, 8x,f9.3, 8x,f9.3, 1x,f8.2, 1x,f8.2, 1x,f8.2, ' ...
    '1x,f8.2, 1x,f8.2, ' sprintf('%d', max(nfout, 1)) '(1x,es10.3, 1x,es11.4, 1x,es11.3))'], vals{:}));
end
