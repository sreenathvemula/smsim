function write_site_elapsed(fid, isite, time_elapsed)
%WRITE_SITE_ELAPSED  The elapsed-time line that the main program appends to the parameters file after each site.
fprintf(fid, '%s\n', exsim.fmt_(['(1x,a, 1x,i' sprintf('%d', exsim.site_w(2, isite)) ', a,f6.2)'], ' For site ', int32(isite), ...
    ' elapsed time (sec) = ', single(time_elapsed)));
end
