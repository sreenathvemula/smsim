function [y, char_head, int_head, real_head, comments] = smc_read(path, tskip, tlength)
%SMC_READ  Read an SMC strong-motion file. Ports SMCRead (td_subs_from_make_file.for).
%   [y, char_head, int_head, real_head, comments] = smsim.smc_read(path, tskip, tlength). The headers have the Fortran
%   layout (char_head an 11 by 1 cellstr of 80-character lines, int_head 48 by 1, real_head 50 by 1 single, comments a
%   cellstr). The series y (single column) starts tskip seconds into the record and has tlength seconds; tlength < 0
%   or a length beyond the end gives the rest of the record, and int_head(17) becomes the number of points returned.
%   tlength = 0 reads only the headers (y is empty). Unevenly sampled data (real_head(2) == real_head(1)) give
%   int_head(17) = 2 and y = [0; 0].
txt = fileread(path);
lines = regexp(txt, '\r?\n', 'split');
char_head = cell(11, 1);
for k = 1:11, char_head{k} = pad80(lines{k}); end
pos = 11;
int_head = zeros(48, 1);
for k = 0:47
    ln = lines{pos + floor(k / 8) + 1};
    int_head(k + 1) = str2double(strtrim(ln(10 * mod(k, 8) + 1:min(numel(ln), 10 * mod(k, 8) + 10))));
end
pos = pos + 6;
real_head = zeros(50, 1, 'single');
for k = 0:49
    ln = lines{pos + floor(k / 5) + 1};
    real_head(k + 1) = single(str2double(strtrim(ln(15 * mod(k, 5) + 1:min(numel(ln), 15 * mod(k, 5) + 15)))));
end
pos = pos + 10;
ncom = int_head(16);
comments = cell(ncom, 1);
for k = 1:ncom, comments{k} = pad80(lines{pos + k}); end
pos = pos + ncom;
sps = real_head(2);
if real_head(2) == real_head(1)
    int_head(17) = 2;
    y = zeros(2, 1, 'single');
    return
end
nskip = nint(single(tskip) * sps);
npts_in = int_head(17);
npts2read = nint(single(tlength) * sps);
if tlength < 0
    npts_out = npts_in - nskip;
elseif nskip + npts2read <= npts_in
    npts_out = npts2read;
else
    npts_out = npts_in - nskip;
end
int_head(17) = npts_out;
if tlength == 0
    y = zeros(0, 1, 'single');
    return
end
if int_head(47) == 8, width = 14; per_line = 5; else, width = 10; per_line = 8; end
vals = zeros(npts_out + nskip, 1);
nv = 0;
want = npts_out + nskip;
for L = pos + 1:numel(lines)
    ln = lines{L};
    for k = 0:width:per_line * width - 1
        if nv < want && numel(ln) > k
            fld = ln(k + 1:min(numel(ln), k + width));
            if ~isempty(strtrim(fld))
                nv = nv + 1; vals(nv) = str2double(fld);
            end
        end
    end
    if nv >= want, break, end
end
y = single(vals(1:nv));
y = y(nskip + 1:min(numel(y), nskip + npts_out));
end

function s = pad80(s)
s = char(s);
if numel(s) > 80, s = s(1:80); else, s = [s repmat(' ', 1, 80 - numel(s))]; end
end

function n = nint(x)
x = double(x);
n = sign(x) * floor(abs(x) + 0.5);
if x == 0, n = 0; end
end
