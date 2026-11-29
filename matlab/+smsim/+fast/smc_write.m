function [char_head, int_head, real_head] = smc_write(path, y, char_head, itype, int_head, real_head, comments, precision, nu_out)
%SMC_WRITE  Write the series y to an SMC strong-motion file. Ports SMCWrite (td_subs_from_make_file.for).
%   [ch, ih, rh] = smsim.smc_write(path, y, char_head, itype, int_head, real_head, comments, precision, nu_out).
%   Layout: one title line chosen by itype (0 unknown, 1 uncorrected accelerogram, 2 corrected, 3 velocity,
%   4 displacement, 5 response spectra, or negative to print char_head{1}), ten text header lines of 80 characters
%   (the seventh carries the peak value), 48 integer header values (8 per line, width 10), 50 real header values
%   (5 per line), the first int_head(16) comment lines, then the series, 8 values per line in ES10.4E1 (precision
%   'standard') or 5 per line in ES14.7E1 ('HIGH'). Header arrays use Fortran positions: int_head(16) = number of
%   comments, int_head(17) = number of points, real_head(2) = samples per second. Null values are -32768 and 1.7e38.
%   Values of y smaller than 1e-9 in magnitude are written as 0 (Fortran also zeroes them in the caller's array; here
%   y is not changed). Header entries set here: the peak value (text header 7), int_head(47), real_head(29 to 32). If
%   the earthquake coordinates (real_head(3), (4)) and the station coordinates (real_head(11), (12)) are set,
%   real_head(17) becomes the epicentral distance in km from distaz. Prints the line ' nu_out, Output file name = '
%   that Fortran prints, with the unit number nu_out (get_lun gives 99 unless units are open; default 99). Returns
%   the headers as the Fortran arguments are left. The file gets the platform line ending, as Fortran does.
if nargin < 8, precision = 'standard'; end
if nargin < 9, nu_out = 99; end
CHEAD1 = {'0 UNKNOWN', '1 UNCORRECTED ACCELEROGRAM', '2 CORRECTED ACCELEROGRAM', '3 VELOCITY', ...
    '4 DISPLACEMENT', '5 RESPONSE SPECTRA'};
npts = int_head(17);
y = single(y(:));
y = y(1:npts);
ih = int_head(:);
rh = single(real_head(:));
fprintf('%s\n', [smsim.ld_str(' nu_out, Output file name = ') smsim.ld_int(nu_out) smsim.ld_str(', ') char(path)]);
if rh(3) ~= rh(1) && rh(11) ~= rh(1) && rh(12) ~= rh(1)
    [~, rkm] = smsim.distaz(-1, rh(3), rh(4), rh(11), rh(12));
    rh(17) = rkm;
end
ch = cellfun(@(s) pad80(s), char_head(:), 'UniformOutput', false);
[ymin, ymax, imin, imax] = smsim.mnmaxidx(y, 1, npts);
if abs(ymin) > abs(ymax), peak = ymin; else, peak = ymax; end
line7 = ch{7};
line7 = [line7(1:33) 'pk mtn =' repmat(' ', 1, 19) line7(61:80)];
line7 = [line7(1:41) smsim.td_fortran_es(peak, 9, 3, 1) line7(51:80)];
ch{7} = line7;
if numel(precision) >= 4 && strcmp(precision(1:4), 'HIGH')
    high = true; ih(47) = 8;
else
    high = false; ih(47) = ih(1);
end
dt = single(1) / rh(2);
rh(29) = single(imax - 1) * dt;
rh(30) = ymax;
rh(31) = single(imin - 1) * dt;
rh(32) = ymin;
out = cell(0, 1);
if itype >= 0, out{end + 1} = pad_to(CHEAD1{itype + 1}, 26); else, out{end + 1} = ch{1}; end
for i = 2:11, out{end + 1} = ch{i}; end %#ok<AGROW>
for k = 1:8:48
    out{end + 1} = sprintf('%10d', ih(k:k + 7)); %#ok<AGROW>
end
es = @(v, w, d) smsim.td_fortran_es(double(v), w, d, 2);
out{end + 1} = [es(rh(1), 15, 6) es(rh(2), 15, 5) es(rh(3), 15, 6) es(rh(4), 15, 6) es(rh(5), 15, 6)];
for k = 6:5:46
    t = '';
    for j = k:k + 4, t = [t es(rh(j), 15, 6)]; end %#ok<AGROW>
    out{end + 1} = t; %#ok<AGROW>
end
for c = 1:min(ih(16), numel(comments))
    out{end + 1} = pad80(comments{c}); %#ok<AGROW>
end
y(abs(y) < single(1.0e-9)) = single(0);
if high, width = 14; dec = 7; per_line = 5; else, width = 10; dec = 4; per_line = 8; end
data = [];
if ~high && npts > 0 && all(isfinite(y)) && all(abs(y) < 1e9)
    % ES10.4E1 for the whole series by sprintf: 11 characters per value with a two-digit exponent. The zeroing below 1e-9 and the
    % limit 1e9 keep |exponent| <= 9, so the first exponent digit is '0' and is dropped.
    m = reshape(sprintf('%11.4E', double(y(:))), 11, []);
    if all(m(10, :) == '0')
        m(10, :) = [];
        nl = ceil(npts / 8);
        full = repmat(' ', 80, nl);
        full(1:10 * npts) = m(:).';
        data = full(:).';
        data = data(1:10 * npts);
    end
end
fid = fopen(path, 'wt');
fprintf(fid, '%s\n', out{:});
if ~isempty(data)
    nl = ceil(npts / 8);
    for k = 1:nl
        fprintf(fid, '%s\n', data(80 * (k - 1) + 1:min(80 * k, numel(data))));
    end
else
    for k = 1:per_line:npts
        t = '';
        for j = k:min(k + per_line - 1, npts), t = [t smsim.td_fortran_es(double(y(j)), width, dec, 1)]; end %#ok<AGROW>
        fprintf(fid, '%s\n', t);
    end
end
fclose(fid);
char_head = ch;
int_head = ih;
real_head = rh;
end

function s = pad80(s)
s = pad_to(char(s), 80);
end

function s = pad_to(s, n)
if numel(s) > n, s = s(1:n); else, s = [s repmat(' ', 1, n - numel(s))]; end
end
