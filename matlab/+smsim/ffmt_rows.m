function out = ffmt_rows(fmt, X, isD)
%FFMT_ROWS  smsim.ffmt for many records at once: column j of X holds the data items of record j. Returns the records joined
%   by newline. isD (logical, one per item, default none) marks DOUBLE PRECISION items (smsim.D); the others are REAL
%   (rounded to single), or INTEGER where the format item is Iw. A format of plain nX, Fw.d, ESw.d and Iw items with finite
%   values is written by one sprintf call, anything else by smsim.ffmt record by record, so the text equals that of ffmt.
[cp, ~, fp] = smsim.ffmt_plan(fmt);
n = size(X, 1);
nrec = size(X, 2);
if nargin < 3 || isempty(isD), isD = false(n, 1); end
isD = isD(:);
if nrec == 0, out = ''; return, end
if fp.simple && n == fp.ndata
    kind = fp.kind(:);
    isi = kind == 'i';
    real_item = ~isD & ~isi;
    Y = X;
    Y(real_item, :) = double(single(X(real_item, :)));
    if all(isfinite(Y(:))) && ~any(any(Y(isi, :) ~= round(Y(isi, :))))
        es = kind == 's';
        big = abs(Y(es, :)) >= 1e98 | (abs(Y(es, :)) < 1e-98 & Y(es, :) ~= 0);
        if ~any(big(:))
            t = sprintf([fp.cfmt '\n'], Y);
            if numel(t) == nrec * (fp.width + 1)
                out = strrep(t(1:end - 1), 'e', 'E');
                return
            end
        end
    end
end
rec = cell(1, nrec);
kind = cp.K(~ismember(cp.K, 'xtp/'));   % the data descriptors in order
for j = 1:nrec
    vals = cell(1, n);
    for k = 1:n
        if k <= numel(kind) && kind(k) == 'i', vals{k} = int32(X(k, j));
        elseif isD(k), vals{k} = smsim.D(X(k, j));
        else, vals{k} = X(k, j);
        end
    end
    rec{j} = smsim.ffmt(fmt, vals{:});
end
out = strjoin(rec, newline);
end
