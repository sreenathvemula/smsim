function [status, p, results] = reff(ctl_file, outdir, echo)
%REFF  The SMSIM program reff (Compute_Reff): Joyner-Boore, closest and effective distance of sites to a finite fault.
%   [status, p, results] = reff(ctl_file, outdir, echo)
%   Reads the control file (format of control_files/reff.ctl, version 02/17/09) and writes <stem>_parameters.out and
%   <stem>_distances.out into outdir, <stem> being the output file stem named in the control file. The distances file has
%   one line per site with the Joyner-Boore distance d_jb, the closest distance to the fault plane d_cd2f and the
%   effective distance reff (km). Both files have the layout and the CRLF line ends of the gfortran output.
%   ctl_file defaults to reff.ctl (the Fortran program prompts for it, Enter taking reff.ctl), outdir to the current
%   folder, echo (print the screen lines of the Fortran program) to true.
%   status is 0, or 1 when the control file does not exist (the Fortran program prompts again). p is the struct of
%   smsim.getinputparameters and results a struct array with the fields site_lat_degrees, site_lon_degrees, d_jb, d_cd2f
%   and reff of every site.
%   Stops as the Fortran program does (smsim:FortranStop:Value after the message): wrong control file version, and
%   move_site with a fault strike other than 0. The pause of zbrent (root not bracketed) throws
%   smsim:FortranStop:Runtime after the parameters file and the header line of the distances file are written, which is
%   the state the Fortran program leaves when its input ends.
if nargin < 1 || isempty(ctl_file), ctl_file = 'reff.ctl'; end
if nargin < 2 || isempty(outdir), outdir = '.'; end
if nargin < 3 || isempty(echo), echo = true; end
status = 0; p = []; results = [];
if ~isfile(ctl_file)
    fprintf(' ******* FILE DOES NOT EXIST ******* \n');
    status = 1;
    return
end
rec = smsim.Records.from_file(ctl_file);
p = smsim.getinputparameters(rec, echo);
stem = fullfile(outdir, p.f_stem);
fid = fopen([stem '_parameters.out'], 'w');
if fid < 0, error('smsim:reff:open', 'cannot open %s_parameters.out', stem); end
smsim.writepar(p, fid);
fclose(fid);
fid = fopen([stem '_distances.out'], 'w');
if fid < 0, error('smsim:reff:open', 'cannot open %s_distances.out', stem); end
closer = onCleanup(@() fclose(fid));
fprintf(fid, '%s\r\n', distances_header());
for isite = 1:p.numberOfSites
    loc = p.siteLocation(isite, :);
    if echo
        fprintf('%s\n', smsim.ld_line('Working on Site #', int32(isite), loc(1), loc(2)));
    end
    d = smsim.compute_distances(p.FaultLat, p.FaultLon, p.FaultLength, p.FaultWidth, p.FaultStrike, p.FaultDip, ...
        p.h, loc(1), loc(2), p.isitecoordflag, p.dl, p.dw, p.nl, p.nw, p.fr1, p.qr1, p.s1, p.ft1, p.ft2, p.fr2, ...
        p.qr2, p.s2, p.c_q, p.fq, p.r_ref, p.nsprd_segs, p.rlow, p.a_s, p.b_s, p.m_s, p.amag);
    fprintf(fid, '%s\r\n', distances_row(p, isite, d));
    if isite == 1, results = d; else, results(isite) = d; end %#ok<AGROW>
end
end

function s = distances_header()
% The header line: write(nu_dist, '(4x,a, 1x,a, 7x,a, ...)') of the column names.
items = {4 'm'; 1 'stress'; 7 'fl'; 7 'fw'; 3 'dip'; 5 'h'; 2 'nl'; 2 'nw'; 1 'isite'; 1 'sitecoord(1)'; ...
    1 'sitecoord(2)'; 1 'isitecoordflag'; 1 'site_lat_degrees'; 1 'site_lon_degrees'; 5 'd_jb'; 3 'd_cd2f'; 5 'reff'};
s = '';
for k = 1:size(items, 1)
    s = [s repmat(' ', 1, items{k, 1}) items{k, 2}]; %#ok<AGROW>
end
end

function s = distances_row(p, isite, d)
% One data line of the distances file (format of the write statement in reff.for).
loc = p.siteLocation(isite, :);
s = [' ' smsim.f_(4, 2, p.amag) ' ' smsim.f_(6, 1, p.stress) ' ' smsim.f_(8, 2, p.FaultLength) ...
    ' ' smsim.f_(8, 2, p.FaultWidth) ' ' smsim.f_(5, 1, p.FaultDip) ' ' smsim.f_(5, 2, p.h) ...
    ' ' smsim.i_(3, p.nl) ' ' smsim.i_(3, p.nw) ' ' smsim.i_(5, isite) ...
    repmat(' ', 1, 4) smsim.f_(9, 3, loc(1)) repmat(' ', 1, 4) smsim.f_(9, 3, loc(2)) ...
    repmat(' ', 1, 14) smsim.i_(1, p.isitecoordflag) ...
    repmat(' ', 1, 8) smsim.f_(9, 3, d.site_lat_degrees) repmat(' ', 1, 8) smsim.f_(9, 3, d.site_lon_degrees) ...
    ' ' smsim.f_(8, 2, d.d_jb) ' ' smsim.f_(8, 2, d.d_cd2f) ' ' smsim.f_(8, 2, d.reff)];
end
