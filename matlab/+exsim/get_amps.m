function p = get_amps(p, base_dir)
%GET_AMPS  Read the crustal and site amplification files named in p into p. Ports getAmps.
%   Each file holds the number of frequencies, then one line per frequency with the frequency and the amplification
%   (single). The rest of each line is ignored. Sets p.amps_read.
if nargin < 2, base_dir = ''; end
names = {p.f_crustal_amps, p.f_site_amps};
kinds = {'crustal', 'site'};
for k = 1:2
    if isempty(base_dir), fn = names{k}; else, fn = [char(base_dir) '/' names{k}]; end
    arec = smsim.Records.from_file(fn);
    v = arec.read_list('i');
    n = v{1};
    fr = zeros(max(n, 0), 1, 'single'); am = fr;
    for i = 1:n
        w = arec.read_list('ff');
        fr(i) = single(w{1}); am(i) = single(w{2});
    end
    p.(['n_' kinds{k} '_amps']) = n;
    p.(['freq_' kinds{k} '_amps']) = fr;
    p.(['amp_' kinds{k} '_amps']) = am;
end
p.amps_read = true;
end
