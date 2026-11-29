function p = read_params(path, base_dir, read_amps)
%READ_PARAMS  Read an EXSIM_DMB params file into a parameter struct. Ports getInputParameters (and getAmps).
%   p = exsim.read_params(path, base_dir, read_amps). Files named inside the params file (slip weights, crustal and
%   site amplification) are opened relative to base_dir, or to the working folder when base_dir is empty or omitted.
%   read_amps (default true) reads the two amplification files too (the main program calls getAmps right after
%   getInputParameters; run_exsim does it after its first screen line when read_amps is false).
%   Stops of the Fortran program (wrong version, illegal islipweight, missing amplification file) print the Fortran
%   text and throw smsim:FortranStop:Value. A slip weight file or site list that ends early throws smsim:Records:eof
%   where Fortran gives a run time error; a token that is not a number throws smsim:Records:bad. A missing slip
%   weight file is created empty (open with status='unknown'), and the read then fails. No Fortran limit on array
%   sizes or string lengths is kept. p.rng is a smsim.Rng at the generator state after the read (the random slip
%   weights are its first draws, so the main program continues with it).
if nargin < 2, base_dir = ''; end
if nargin < 3, read_amps = true; end
F = @single;
rec = smsim.Records.from_file(char(path));
p = exsim.Params();
pi_ = smsim.f32_pi();
d2r = pi_ / F(180);
VERSION_CTL = '08/16/24';

rec.skipcmnt();
version_in = str_(rec);
if ~strcmp(VERSION_CTL, version_in)
    smsim.fstop({'', ...
        '  STOPPING because the parameter file has the wrong version number.', ...
        '  It is likely that some parameters and/or the order in which they', ...
        '  are read have changed.  Please change your file to match the current', ...
        '  parameter file.'});
end

rec.skipcmnt();
p.title = str_(rec);
rec.skipcmnt();
v = rec.read_list('fffff');
p.rho = F(v{1}); p.beta = F(v{2}); p.prtitn = F(v{3}); p.rtp = F(v{4}); p.fs = F(v{5});
rec.skipcmnt();
v = rec.read_list('f');
p.r_ref = F(v{1});
v = rec.read_list('i');
p.nsprd_segs = v{1};
rows = zeros(max(p.nsprd_segs, 0), 4);
for k = 1:p.nsprd_segs, rows(k, :) = cell2mat(rec.read_list('ffff')); end
p.rlow = F(rows(:, 1)); p.a_s = F(rows(:, 2)); p.b_s = F(rows(:, 3)); p.m_s = F(rows(:, 4));
rec.skipcmnt();
v = cell2mat(rec.read_list('fffffffff'));
p.fr1 = F(v(1)); p.qr1 = F(v(2)); p.s1q = F(v(3)); p.ft1 = F(v(4)); p.ft2 = F(v(5)); p.fr2 = F(v(6));
p.qr2 = F(v(7)); p.s2q = F(v(8)); p.c_q = F(v(9));
p.qt1 = p.qr1 * smsim.powf(p.ft1 / p.fr1, p.s1q);
qt2 = p.qr2 * smsim.powf(p.ft2 / p.fr2, p.s2q);
p.stq = F(0);
if p.ft1 ~= p.ft2
    p.stq = smsim.log10f(qt2 / p.qt1) / smsim.log10f(p.ft2 / p.ft1);
end
rec.skipcmnt();
v = rec.read_list('i');
p.ndur_hinges = v{1};
rows = zeros(max(p.ndur_hinges, 0), 2);
for k = 1:p.ndur_hinges, rows(k, :) = cell2mat(rec.read_list('ff')); end
p.rpathdur = F(rows(:, 1)); p.pathdur = F(rows(:, 2));
v = rec.read_list('f');
p.durslope = F(v{1});
rec.skipcmnt();
v = cell2mat(rec.read_list('ffff'));
p.fmax = F(v(1)); p.akappa_0 = F(v(2)); p.dkappadmag = F(v(3)); p.amagkref = F(v(4));
rec.skipcmnt();
v = rec.read_list('fi');
p.flocut = F(v{1}); p.nslope = v{2};
rec.skipcmnt();
v = rec.read_list('ifffff');
p.iwind = v{1};
p.taper = F(v{2}); p.eps_w = F(v{3}); p.eta_w = F(v{4}); p.f_tb2te = F(v{5}); p.f_te_xtnd = F(v{6});
rec.skipcmnt();
v = rec.read_list('ffffi');
p.tpadl = F(v{1}); p.tpadt = F(v{2}); p.dt = F(v{3}); p.seed = F(v{4}); p.nsims = v{5};
p.iseed = smsim.wrap32(-smsim.ifix(abs(p.seed)));
p.iseed_read = p.iseed;
p.rng = smsim.Rng(p.iseed);

% EXSIM-specific parameters
rec.skipcmnt();
v = rec.read_list('ff');
p.amag = F(v{1}); p.stress = F(v{2});
if p.akappa_0 ~= 0
    p.akappa = p.akappa_0 + p.dkappadmag * (p.amag - p.amagkref);
else
    p.akappa = F(0);
end

rec.skipcmnt();
v = rec.read_list('ff');
p.FaultLat = F(v{1}); p.FaultLon = F(v{2});
rec.skipcmnt();
v = rec.read_list('fff');
p.FaultStrike = F(v{1}); p.FaultDip = F(v{2}); p.h = F(v{3});
rec.skipcmnt();
ft = str_(rec);
if ~isempty(ft), ft(1) = smsim.upstr(ft(1)); end
p.fault_type = ft;
rec.skipcmnt();
v = rec.read_list('fffff');
p.FaultLength = F(v{1}); p.FaultWidth = F(v{2}); p.dl = F(v{3}); p.dw = F(v{4}); p.stress_ref = F(v{5});

stress_factor = smsim.powf(p.stress_ref / p.stress, F(1) / F(3));
p.specify_length = true;
p.specify_width = true;
ftype = p.fault_type(1:min(1, numel(p.fault_type)));
if p.FaultLength == 0
    p.specify_length = false;
    p.FaultLength = stress_factor * wc_(ftype, 'length', p.amag);
end
if p.FaultWidth == 0
    p.specify_width = false;
    p.FaultWidth = stress_factor * wc_(ftype, 'width', p.amag);
end

p.nl = max(smsim.ifix(p.FaultLength / p.dl), 1);
p.nw = max(smsim.ifix(p.FaultWidth / p.dw), 1);
p.nsubs = p.nl * p.nw;
p.dl = p.FaultLength / F(p.nl);   % nl and nw are integers, so dl and dw change
p.dw = p.FaultWidth / F(p.nw);

rec.skipcmnt();
v = rec.read_list('f');
p.vrup_beta = F(v{1});
rec.skipcmnt();
v = rec.read_list('ffi');
p.hyp_loc_fl = F(v{1}); p.hyp_loc_fw = F(v{2}); p.n_hypocenters = v{3};
if p.nl == 1 && p.nw == 1
    p.i0_in = 1; p.j0_in = 1;
    p.n_hypocenters = 1;
    p.RandomHypocenters = false;
elseif p.n_hypocenters > 0
    p.i0_in = smsim.ifix(p.hyp_loc_fl / p.dl) + 1;   % position to subfault index
    p.j0_in = smsim.ifix(p.hyp_loc_fw / p.dw) + 1;
    p.n_hypocenters = 1;
    p.RandomHypocenters = false;
else
    p.i0_in = 0; p.j0_in = 0;
    p.RandomHypocenters = true;
    p.n_hypocenters = abs(p.n_hypocenters);
end

rec.skipcmnt();
v = rec.read_list('i'); p.i_rise_time = v{1};
rec.skipcmnt();
v = rec.read_list('if'); p.iDynamicFlag = v{1}; p.pulsingPercent = F(v{2});
rec.skipcmnt();
v = rec.read_list('i'); p.iflagscalefactor = v{1};
rec.skipcmnt();
v = rec.read_list('i'); p.islipweight = v{1};
rec.skipcmnt();
p.f_slip_weights = str_(rec);

if p.islipweight == -1
    p.slipWeights = ones(p.nl, p.nw, 'single');
elseif p.islipweight == 0
    % read(nu,*)((slipWeights(i,j), i=1,nl), j=1,nw): i varies fastest
    slip_path = path_(p.f_slip_weights, base_dir);
    if ~exists_(slip_path)   % open(status='unknown') creates a missing file, and the read then fails
        fid = fopen(slip_path, 'w'); if fid > 0, fclose(fid); end
    end
    srec = smsim.Records.from_file(slip_path);
    vals = cell2mat(srec.read_list(repmat('f', 1, p.nl * p.nw)));
    p.slipWeights = reshape(F(vals), p.nl, p.nw);
elseif p.islipweight == 1
    p.slipWeights = exsim.create_random_weight(p.rng, p.nl, p.nw);
    p.iseed = p.rng.idum;
else
    smsim.fstop({smsim.ld_line(' islipweight = ', int32(p.islipweight)), smsim.ld_line('NOT A LEGAL VALUE; STOPPING')});
end

rec.skipcmnt();
v = rec.read_list('iffff');
p.iPapaFlag = v{1};
p.PapaGama = F(v{2}); p.PapaNu = F(v{3}); p.PapaT0 = F(v{4}); p.PapaPeak = F(v{5});

% path and site
rec.skipcmnt();
p.f_crustal_amps = str_(rec);
if ~exists_(path_(p.f_crustal_amps, base_dir))
    smsim.fstop(smsim.ld_line([' file ' p.f_crustal_amps ' does not exist; QUITTING!!!']));
end
rec.skipcmnt();
p.f_site_amps = str_(rec);
if ~exists_(path_(p.f_site_amps, base_dir))
    smsim.fstop(smsim.ld_line([' file ' p.f_site_amps ' does not exist; QUITTING!!!']));
end

% averages
rec.skipcmnt();
v = rec.read_list('i'); p.iflagfas_avg = v{1};
rec.skipcmnt();
v = rec.read_list('i'); p.iflagpsa_avg_over_sims = v{1};
rec.skipcmnt();
v = rec.read_list('i'); p.iflagpsa_avg_over_hypos = v{1};

% output
rec.skipcmnt();
buf_in = smsim.upstr(blank_(rec.read_a(10), 10));
buf_in = smsim.trim_c(buf_in);
p.write_site_files = buf_in(1) == 'Y';
rec.skipcmnt();
p.f_stem = str_(rec);
rec.skipcmnt();
v = rec.read_list('f'); p.damp = F(v{1});
rec.skipcmnt();
v = rec.read_list('iff'); p.nfreq = v{1}; p.freq1 = F(v{2}); p.freq2 = F(v{3});
rec.skipcmnt();
v = rec.read_list('i'); p.nfout = v{1};
rec.skipcmnt();
v = rec.read_list(repmat('f', 1, max(p.nfout, 0)));
p.freq_out = zeros(numel(v), 1, 'single');
for k = 1:numel(v), p.freq_out(k) = F(v{k}); end

% sites
rec.skipcmnt();
v = rec.read_list('i'); p.isitecoordflag = v{1};
rec.skipcmnt();
buf_in = smsim.upstr(blank_(rec.read_a(10), 10));
buf_in = smsim.trim_c(buf_in);
p.move_site = buf_in(1) == 'Y';
if p.move_site && p.FaultStrike ~= 0
    fprintf('%s\n', ' Inside getInputParameters:');
    fprintf('%s\n', '   move_site, FaultStrike = ');
    fprintf('%s\n', smsim.ld_line(p.move_site, p.FaultStrike));
    p.move_site = false;
    fprintf('%s\n', smsim.ld_line(' WARNING: Cannot request move site if the fault strike /= 0.0; resetting move site to ', p.move_site));
end
rec.skipcmnt();
sites = zeros(0, 2, 'single');
while true
    [buf, nc] = smsim.trim_c(rec.read_a(1e9));
    buf = smsim.upstr(buf);
    if strncmp(buf, 'STOP', 4), break, end
    r = smsim.Records(buf(1:nc));
    w = r.read_list('ff');
    sites(end+1, :) = F([w{1}, w{2}]); %#ok<AGROW>
end
p.numberOfSites = size(sites, 1);
p.siteLocation = sites;

flag_in = p.isitecoordflag;
for i = 1:p.numberOfSites
    loc = p.siteLocation(i, :);
    if p.move_site && flag_in == 1
        % Fortran: "eventually might do something with this case"
    elseif p.move_site && flag_in == 2
        p.isitecoordflag = 3;
        p.isitecoordflag_reset = true;
        r = loc(1); az = loc(2);
        xn = r * smsim.cosf(d2r * az);
        xe = r * smsim.sinf(d2r * az);
        loc(1) = p.FaultLength / F(2) + xn;
        loc(2) = xe;
    elseif p.move_site && flag_in == 3
        if loc(1) == 0   % move to the midpoint of the upper edge
            loc(1) = p.FaultLength / F(2);
        end
        if loc(2) == 0   % move to the far end
            loc(1) = p.FaultLength + loc(1);
        end
    end
    p.siteLocation(i, :) = loc;
end

if read_amps
    p = exsim.get_amps(p, base_dir);
end
end

function s = str_(rec)
% read(nu,'(a)') into a character variable, then trim_c: leading and trailing blanks and tabs removed.
line = rec.read_a(1e9);
[s, nc] = smsim.trim_c(blank_(line, max(numel(line), 1)));
s = s(1:nc);
if nc == 0, s = ''; end
end

function s = blank_(s, n)
s = [s repmat(' ', 1, n - numel(s))];
end

function t = wc_(ftype, which, amag)
% 10.0**(a + b*amag) with the Wells and Coppersmith (1994) coefficients, REAL exponent.
if strcmp(which, 'length')
    switch ftype
        case 'S', ab = [-2.57, 0.62];
        case 'R', ab = [-2.42, 0.58];
        case 'N', ab = [-1.88, 0.50];
        otherwise, ab = [-2.44, 0.59];
    end
else
    switch ftype
        case 'S', ab = [-0.76, 0.27];
        case 'R', ab = [-1.61, 0.41];
        case 'N', ab = [-1.14, 0.35];
        otherwise, ab = [-1.01, 0.32];
    end
end
t = smsim.powf(single(10), single(ab(1)) + single(ab(2)) * amag);
end

function q = path_(name, base_dir)
if isempty(base_dir), q = name; else, q = [char(base_dir) '/' name]; end
end

function tf = exists_(name)
tf = ~isempty(name) && (isfile(name) || isfolder(name));
end
