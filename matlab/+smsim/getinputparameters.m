function p = getinputparameters(rec, echo)
%GETINPUTPARAMETERS  Read the control file of reff from rec (a smsim.Records). Ports getInputParameters (reff.for).
%   Returns a struct with the Fortran names: FaultStrike, FaultDip, h, FaultLat, FaultLon, move_site, siteLocation
%   (numberOfSites x 2), numberOfSites, isitecoordflag, fault_type (10 characters), FaultLength, FaultWidth, dl, dw,
%   nl, nw, nsubs, specify_length, specify_width, stress_ref, amag, stress, fr1, qr1, s1, ft1, ft2, fr2, qr2, s2, c_q,
%   fq, r_ref, nsprd_segs, rlow, a_s, b_s, m_s (row vectors) and f_stem. REAL values are doubles that hold singles.
%   Fault length and width come from Wells and Coppersmith (1994) when the file gives 0. The sites are moved when
%   move_site is set. echo (default true) prints the two screen lines of the Fortran per site. Stops, as Fortran:
%   a wrong control file date (smsim:FortranStop:Value after the message), and move_site with a fault strike
%   other than 0 (after the message).
if nargin < 2, echo = true; end
F = @single;
d2r = smsim.f32_pi() / F(180);
rec.skipcmnt();
[version_in, ~] = smsim.trim_c(pad(rec.read_a(30), 30));
if ~strcmp(strtrim_blank(version_in), '02/17/09')
    smsim.fstop(' The control file has the wrong version number; STOP!', 'value');
end
rec.skipcmnt();
v = rec.read_list('ff'); p.amag = v{1}; p.stress = v{2};
rec.skipcmnt();
v = rec.read_list('ff'); p.FaultLat = v{1}; p.FaultLon = v{2};
rec.skipcmnt();
v = rec.read_list('fff'); p.FaultStrike = v{1}; p.FaultDip = v{2}; p.h = v{3};
rec.skipcmnt();
ft = smsim.trim_c(pad(rec.read_a(10), 10));
p.fault_type = [smsim.upstr(ft(1)) ft(2:end)];
rec.skipcmnt();
v = rec.read_list('fffff');
p.FaultLength = v{1}; p.FaultWidth = v{2}; p.dl = v{3}; p.dw = v{4}; p.stress_ref = v{5};
stress_factor = smsim.powf(F(p.stress_ref) / F(p.stress), F(1) / F(3));
p.specify_length = true;
p.specify_width = true;
ftype = p.fault_type(1);
amag = F(p.amag);
if p.FaultLength == 0
    p.specify_length = false;
    p.FaultLength = double(stress_factor * wells_coppersmith('length', ftype, amag));
end
if p.FaultWidth == 0
    p.specify_width = false;
    p.FaultWidth = double(stress_factor * wells_coppersmith('width', ftype, amag));
end
p.nl = double(fix(F(p.FaultLength) / F(p.dl)));
if p.nl < 1, p.nl = 1; end
p.nw = double(fix(F(p.FaultWidth) / F(p.dw)));
if p.nw < 1, p.nw = 1; end
p.nsubs = p.nl * p.nw;
p.dl = double(F(p.FaultLength) / F(p.nl));
p.dw = double(F(p.FaultWidth) / F(p.nw));
rec.skipcmnt();
v = rec.read_list('f'); p.r_ref = v{1};
v = rec.read_list('i'); p.nsprd_segs = v{1};
p.rlow = zeros(1, p.nsprd_segs); p.a_s = p.rlow; p.b_s = p.rlow; p.m_s = p.rlow;
for i = 1:p.nsprd_segs
    v = rec.read_list('ffff');
    p.rlow(i) = v{1}; p.a_s(i) = v{2}; p.b_s(i) = v{3}; p.m_s(i) = v{4};
end
rec.skipcmnt();
v = rec.read_list('fffffffff');
p.fr1 = v{1}; p.qr1 = v{2}; p.s1 = v{3}; p.ft1 = v{4}; p.ft2 = v{5}; p.fr2 = v{6}; p.qr2 = v{7}; p.s2 = v{8}; p.c_q = v{9};
rec.skipcmnt();
v = rec.read_list('f'); p.fq = v{1};
rec.skipcmnt();
[stem, ~] = smsim.trim_c(pad(rec.read_a(120), 120));
p.f_stem = regexprep(stem, ' +$', '');
rec.skipcmnt();
v = rec.read_list('ii'); p.numberOfSites = v{1}; p.isitecoordflag = v{2};
if echo
    fprintf('%s\n', smsim.ld_line(' Type of coordinates (1=lat,long; 2=R,Az; 3=N,E):', int32(p.isitecoordflag)));
end
rec.skipcmnt();
p.siteLocation = zeros(p.numberOfSites, 2);
for i = 1:p.numberOfSites
    v = rec.read_list('ff');
    p.siteLocation(i, :) = [v{1} v{2}];
    if echo
        fprintf('%s\n', smsim.ld_line(' SiteLat,SiteLon for Site #', int32(i), ' = ', v{1}, v{2}));
    end
end
rec.skipcmnt();
buf_in = smsim.upstr(pad(rec.read_a(10), 10));
[buf_in, ~] = smsim.trim_c(buf_in);
p.move_site = buf_in(1) == 'Y';
if p.move_site && p.FaultStrike ~= 0
    smsim.fstop(smsim.ld_line(' ERROR: Cannot request move site if the fault strike .ne. 0.0; QUITTING'), 'value');
end
flag_in = p.isitecoordflag;
for i = 1:p.numberOfSites
    if p.move_site && flag_in == 1
        % Fortran: "eventually might do something with this case" (dum = 0.0)
    elseif p.move_site && flag_in == 2
        p.isitecoordflag = 3;
        r = F(p.siteLocation(i, 1)); az = F(p.siteLocation(i, 2));
        xn = r * smsim.cosf(d2r * az);
        xe = r * smsim.sinf(d2r * az);
        p.siteLocation(i, 1) = double(F(p.FaultLength) / F(2) + xn);
        p.siteLocation(i, 2) = double(xe);
    elseif p.move_site && flag_in == 3
        if p.siteLocation(i, 1) == 0
            p.siteLocation(i, 1) = double(F(p.FaultLength) / F(2));
        end
        if p.siteLocation(i, 2) == 0
            p.siteLocation(i, 1) = double(F(p.FaultLength) + F(p.siteLocation(i, 1)));
        end
    end
end
end

function s = pad(s, n)
s = [s(1:min(n, numel(s))) repmat(' ', 1, n - min(n, numel(s)))];
end

function s = strtrim_blank(s)
% Python str.strip(" "): blanks only.
s = regexprep(s, '^ +| +$', '');
end

function v = wells_coppersmith(kind, ftype, amag)
% 10**(a + b*amag) of the Wells and Coppersmith (1994) regressions: S, R, N and the others (U).
if strcmp(kind, 'length')
    t = struct('S', [-2.57 0.62], 'R', [-2.42 0.58], 'N', [-1.88 0.50], 'U', [-2.44 0.59]);
else
    t = struct('S', [-0.76 0.27], 'R', [-1.61 0.41], 'N', [-1.14 0.35], 'U', [-1.01 0.32]);
end
if isfield(t, ftype) && any(ftype == 'SRN'), c = t.(ftype); else, c = t.U; end
v = smsim.powf(single(10), single(c(1)) + single(c(2)) * amag);
end
