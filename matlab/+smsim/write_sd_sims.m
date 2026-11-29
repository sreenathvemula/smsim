function write_sd_sims(path, per, psv4)
%WRITE_SD_SIMS  Write SD_sims.out, which Fortran gm_td writes when response spectra are computed.
%   smsim.write_sd_sims(path, per, psv4) with per the periods (s) and psv4 = omega*rd of every simulation, size
%   (nsims, nper). The header is 'isim' and one column head per period: 'SD__' + F5.3 below 10 s, 'SD_' + F6.3 below
%   100 s, 'SD' + F7.3 above. Row isim holds isim and psv4(isim, i)/omega, where omega is the value the last pass of the
%   oscillator loop leaves, 2 pi/per(nper), so every column is divided by the same omega, as in Fortran. A record
%   holds 410 periods, the rest continues on the next record.
per = single(per(:));
nper = numel(per);
heads = cell(1, nper);
for i = 1:nper
    pr = per(i);
    if pr < 10
        heads{i} = ['SD__' smsim.f_(5, 3, pr)];
    elseif pr < 100
        heads{i} = ['SD_' smsim.f_(6, 3, pr)];
    else
        heads{i} = ['SD' smsim.f_(7, 3, pr)];
    end
end
c = smsim.constants();
omega_last = single(c.TWOPI) / per(end);
lines = cell(1, size(psv4, 1) + 1);
lines{1} = smsim.ffmt('(1x,a4, 410(4x,a9))', 'isim', heads{:});
for isim = 1:size(psv4, 1)
    vals = num2cell(single(psv4(isim, :)) / omega_last);
    lines{isim + 1} = smsim.ffmt('(1x,i4, 410(1x,es12.5))', int32(isim), vals{:});
end
fid = fopen(path, 'w');
fprintf(fid, '%s\n', lines{:});
fclose(fid);
end
