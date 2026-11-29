function write_dist_psa_header(fid, nsims, n_hypocenters, random_hypocenters, isitecoordflag_reset, freq_out, nfout)
%WRITE_DIST_PSA_HEADER  The text above the data lines of <stem>_distances_psa.out.
if random_hypocenters, kind = ' random hypocenters.'; else, kind = ' specified hypocenter.'; end
fprintf(fid, '%s\n', exsim.fmt_('(a, 1x,i4, a, 1x,i4, a)', ' Average motions, where for each site the motions are averaged over ', ...
    int32(nsims), ' simulations and ', int32(n_hypocenters), kind));
if isitecoordflag_reset
    fprintf(fid, '\n');
    fprintf(fid, '%s\n', ' move_site = .TRUE. and isitecoordflag = 2, so the sites are along a radial');
    fprintf(fid, '%s\n', ' line starting at the midpoint of the upper edge of the fault; isitecoordflag was reset to 3.');
    fprintf(fid, '%s\n', ' The site coordinates below, however, are relative to the fault origin.');
    fprintf(fid, '\n');
end
items = {'isite', 'sitecoord(1)', 'sitecoord(2)', 'isitecoordflag', 'site_lat_degrees', 'site_lon_degrees', 'Rx', 'Ry', ...
    'd_jb', 'd_cd2f', 'Ravg'};
for i = 1:nfout
    h = exsim.f4head_for(freq_out(i));
    items = [items, {'freq', ['FAS' h], ['psa' h]}]; %#ok<AGROW>
end
fprintf(fid, '%s\n', exsim.fmt_(['(1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 7x,a, 7x,a, 5x,a, 3x,a, 5x,a, ' ...
    sprintf('%d', max(nfout, 1)) '(7x,a4, 4x,a8, 4x,a8))'], items{:}));
end
