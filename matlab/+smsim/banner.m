function banner(fid)
%BANNER  Write the SMSIM revision-date banner to the open text file fid (1 for the screen). Ports banner(nu).
revision_date = '08Jul22';
fprintf(fid, '\n');
fprintf(fid, '   ***************** SMSIM, %s Version  ************************\n', revision_date);
fprintf(fid, '\n');
end
