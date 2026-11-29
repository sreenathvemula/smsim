function out = ffmt(fmt, varargin)
%FFMT  Apply a Fortran FORMAT to values, as write(unit, '(fmt)') vals. Returns the text (records joined by newline).
%   Supports nX, Tn, /, A and Aw, Fw.d, ESw.d, Ew.d with a 1P scale factor, Iw, Lw, and repeated groups.
%   double and single values are REAL (rounded to single precision), smsim.D(x) is DOUBLE PRECISION, integer
%   classes are INTEGER, char and string are CHARACTER, logical is LOGICAL. When values remain after the last
%   descriptor the format starts over from its last top-level group on a new record, as Fortran does. Output
%   stops at the first data descriptor that finds no value, and blanks from nX before it are not written.
%   Ports fortran_io.ffmt.
[cp, restart, fp] = smsim.ffmt_plan(fmt);
vals = varargin;
nv = numel(vals);
if fp.simple && nv == fp.ndata
    out = one_sprintf(fp, vals);   % [] when the generic code must run
    if ~isempty(out) || fp.ndata == 0, return, end
end
iv = 0;
records = {};
rec = '';
cur = 0;
scale = 0;
done = false;
while true
    K = cp.K; N = cp.N; W = cp.W; Dg = cp.D;
    for q = 1:numel(K)
        switch K(q)
            case 'x', cur = cur + N(q);
            case 't', cur = N(q) - 1;
            case 'p', scale = N(q);
            case '/'
                records{end+1} = rec; %#ok<AGROW>
                rec = '';
                cur = 0;
            otherwise
                if iv >= nv, done = true; break, end
                iv = iv + 1;
                text = item_text(K(q), W(q), Dg(q), vals{iv}, scale);
                n = numel(text);
                if numel(rec) < cur, rec(end+1:cur) = ' '; end
                rec(cur+1:cur+n) = text;
                cur = cur + n;
        end
    end
    if done || iv >= nv, break, end
    records{end+1} = rec; %#ok<AGROW>   % values remain: the format starts over on a new record
    rec = '';
    cur = 0;
    cp = restart;
end
records{end+1} = rec;
out = strjoin(records, newline);
if isempty(out), out = ''; end
end

function text = item_text(kind, w, d, v, scale)
% The text of one data descriptor (kind a, i, l, f, s = ES, e = E) for the value v.
switch kind
    case 'a'
        sv = char(v);
        if isnan(w)
            text = sv;
        elseif numel(sv) >= w
            text = sv(1:w);
        else
            text = [repmat(' ', 1, w - numel(sv)) sv];
        end
    case 'i'
        text = smsim.i_(w, v);
    case 'l'
        if v, t = 'T'; else, t = 'F'; end
        text = [repmat(' ', 1, w - 1) t];
    case 'f'
        if isobject(v), text = fd(w, d, v.v); else, text = smsim.f_(w, d, v); end
    otherwise  % ES, or E (with 1P, e is written as es)
        if isobject(v)
            x = v.v;
        elseif kind == 'e' && scale ~= 1
            text = smsim.e_(w, d, v);
            return
        else
            x = double(single(v));
        end
        if ~isfinite(x), text = smsim.es_d(w, d, x); return, end
        t = sprintf('%.*e', d, x);
        k = find(t == 'e', 1);
        if numel(t) - k - 1 <= 2, text = [t(1:k-1) 'E' t(k+1:end)]; else, text = [t(1:k-1) t(k+1:end)]; end
        if numel(text) <= w, text = [repmat(' ', 1, w - numel(text)) text]; else, text = repmat('*', 1, w); end
end
end

function out = one_sprintf(fp, vals)
% The record by one sprintf call, or [] when a value or the result needs the generic code (not a plain number, not finite,
% a three-digit exponent, a non-integer for Iw, or a field that is too narrow).
out = [];
n = fp.ndata;
x = zeros(1, n);
kind = fp.kind;
for k = 1:n
    v = vals{k};
    if isobject(v)
        x(k) = v.v;
    elseif isnumeric(v) && isscalar(v)
        if kind(k) == 'i', x(k) = double(v); else, x(k) = double(single(v)); end
    else
        return
    end
end
if ~all(isfinite(x)), return, end
es = kind == 's';
if any(es & x ~= 0 & (abs(x) >= 1e98 | abs(x) < 1e-98)), return, end
isi = kind == 'i';
if any(isi & x ~= round(x)), return, end
t = sprintf(fp.cfmt, x);
if numel(t) ~= fp.width, return, end
out = strrep(t, 'e', 'E');
end

function s = fd(w, d, x)
% Fortran Fw.d of a DOUBLE PRECISION value.
s = sprintf('%.*f', d, double(x));
if numel(s) > w && strncmp(s, '0.', 2), s = s(2:end); end
if numel(s) <= w, s = [repmat(' ', 1, w - numel(s)) s]; else, s = repmat('*', 1, w); end
end
