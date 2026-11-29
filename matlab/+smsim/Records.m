classdef Records < handle
    %RECORDS  A text file read record by record, with the Fortran operations the SMSIM programs use.
    %   r = smsim.Records(text, name) or smsim.Records.from_file(path). Methods (as in fortran_io.Records):
    %     eof()              true when no record is left
    %     read_a(width)      read(nu,'(a)') into character*width: the line cut to width, not padded
    %     read_list(kinds)   read(nu,*) of numel(kinds) items as a cell array. kinds is a string of 'i' (INTEGER),
    %                        'f' (REAL, the single value held in a double), 'r' (REAL kept in double, d exponents
    %                        accepted) and 'a' (CHARACTER, a blank or comma delimited token). Continues on the next
    %                        record when a line runs out and ignores the rest of the last record
    %     read_numbers(kinds) the same as a row vector (kinds without 'a')
    %     read_count_list()  read(nu,*) n, (x(i), i = 1, n): [n, x] over as many records as needed
    %     [out, ok] = read_reals(n)  read(nu,*,iostat=status) (dum(i), i = 1, n): max(60, n) values and ok, which is
    %                        false where Fortran gives a nonzero status (end of file or a bad token). Null values,
    %                        r*c repeats and a "/" are honoured
    %     skip(n)            n times read(nu,*) with no items
    %     skipcmnt(width)    skipcmnt of smsim_util_subs.for, returns the cell array of skipped comment lines
    %   Reading past the end throws smsim:Records:eof. Ports fortran_io.Records.
    properties
        lines = {}
        pos = 1      % index of the next record (1-based)
        name = ''
    end
    methods (Static)
        function r = from_file(path)
            fid = fopen(path, 'r');
            if fid < 0, error('smsim:Records:open', 'cannot open %s', path); end
            c = onCleanup(@() fclose(fid));
            txt = fread(fid, inf, 'uint8=>char')';
            r = smsim.Records(txt, path);
        end
        function c = split_lines(text)
            text = char(text);
            if isempty(text), c = {}; return, end
            c = regexp(text, '\r\n|\n|\r', 'split');
            if isempty(c{end}), c(end) = []; end
        end
    end
    methods
        function obj = Records(text, name)
            if nargin >= 1
                if iscell(text), obj.lines = text(:)'; else, obj.lines = smsim.Records.split_lines(text); end
            end
            if nargin >= 2, obj.name = char(name); end
        end
        function w = where_(obj)
            w = '';
            if ~isempty(obj.name), w = [obj.name ': ']; end
        end
        function tf = eof(obj)
            tf = obj.pos > numel(obj.lines);
        end
        function line = read_a(obj, width)
            if obj.pos > numel(obj.lines)
                error('smsim:Records:eof', '%send of file', obj.where_());
            end
            line = obj.lines{obj.pos};
            obj.pos = obj.pos + 1;
            line = line(1:min(width, numel(line)));
        end
        function skip(obj, n)
            if nargin < 2, n = 1; end
            for k = 1:max(n, 0)
                if obj.pos > numel(obj.lines)
                    error('smsim:Records:eof', '%send of file', obj.where_());
                end
                obj.pos = obj.pos + 1;
            end
        end
        function out = read_list(obj, kinds)
            out = {};
            nk = numel(kinds);
            while numel(out) < nk
                if obj.pos > numel(obj.lines)
                    error('smsim:Records:eof', '%send of file in list-directed read', obj.where_());
                end
                line = obj.lines{obj.pos};
                obj.pos = obj.pos + 1;
                toks = regexp(line, '[^ \t,]+', 'match');
                for ti = 1:numel(toks)
                    t = toks{ti};
                    if numel(out) == nk, break, end
                    if t(1) == '/'
                        error('smsim:Records:slash', '%slist-directed read ended by ''/'' before all items were read', obj.where_());
                    end
                    rep = 1;
                    m = regexp(t, '^(\d+)\*(.*)$', 'tokens', 'once');
                    if ~isempty(m)
                        rep = str2double(m{1});
                        t = m{2};
                    end
                    for q = 1:rep
                        if numel(out) == nk, break, end
                        k = kinds(numel(out) + 1);
                        if k == 'i'
                            if isempty(regexp(t, '^[+-]?\d+$', 'once'))
                                error('smsim:Records:bad', 'bad integer %s in list-directed read', t);
                            end
                            out{end+1} = str2double(t); %#ok<AGROW>
                        elseif k == 'f'
                            if isempty(regexp(t, '^[+-]?(\d+\.?\d*|\.\d+)([eEdDqQ][+-]?\d+|[+-]\d+)?$', 'once'))
                                error('smsim:Records:bad', 'bad real %s in list-directed read', t);
                            end
                            out{end+1} = double(smsim.strtof(t)); %#ok<AGROW>
                        elseif k == 'r'
                            out{end+1} = real_value(t); %#ok<AGROW>
                        else
                            out{end+1} = t; %#ok<AGROW>
                        end
                    end
                end
            end
        end
        function v = read_numbers(obj, kinds)
            c = obj.read_list(kinds);
            v = cell2mat(c);
        end
        function [n, out] = read_count_list(obj)
            n = [];
            out = [];
            while isempty(n) || numel(out) < n
                if obj.pos > numel(obj.lines)
                    error('smsim:Records:eof', '%send of file in list-directed read', obj.where_());
                end
                toks = regexp(obj.lines{obj.pos}, '[^ \t,]+', 'match');
                obj.pos = obj.pos + 1;
                for ti = 1:numel(toks)
                    if isempty(n)
                        n = str2double(toks{ti});
                    elseif numel(out) < n
                        out(end+1) = double(smsim.strtof(toks{ti})); %#ok<AGROW>
                    end
                end
                if ~isempty(n) && n <= 0, break, end
            end
        end
        function [out, ok] = read_reals(obj, n)
            out = zeros(1, max(60, n));
            if n <= 0   % a READ with an empty list still consumes one record
                if obj.pos > numel(obj.lines), ok = false; return, end
                obj.pos = obj.pos + 1;
                ok = true;
                return
            end
            k = 0;
            while k < n
                if obj.pos > numel(obj.lines), ok = false; return, end
                line = obj.lines{obj.pos};
                obj.pos = obj.pos + 1;
                i = 1;
                m = numel(line);
                while k < n
                    while i <= m && (line(i) == ' ' || line(i) == sprintf('\t')), i = i + 1; end
                    if i > m, break, end
                    c = line(i);
                    if c == '/', ok = true; return, end
                    if c == ','
                        i = i + 1;
                        k = k + 1;
                        continue
                    end
                    j = i;
                    while j <= m && ~any(line(j) == [' ' sprintf('\t') ',/']), j = j + 1; end
                    tok = line(i:j-1);
                    i = j;
                    while i <= m && (line(i) == ' ' || line(i) == sprintf('\t')), i = i + 1; end
                    if i <= m && line(i) == ',', i = i + 1; end
                    rep = 1;
                    star = find(tok == '*', 1);
                    if ~isempty(star)
                        r = tok(1:star-1);
                        tok = tok(star+1:end);
                        if isempty(r) || any(~isstrprop(r, 'digit')) || str2double(r) == 0
                            ok = false;
                            return
                        end
                        rep = str2double(r);
                    end
                    if isempty(tok)
                        v = [];
                    else
                        [v, good] = list_value(tok);
                        if ~good, ok = false; return, end
                    end
                    for q = 1:rep
                        if k >= n, break, end
                        if ~isempty(v), out(k + 1) = v; end
                        k = k + 1;
                    end
                end
            end
            ok = true;
        end
        function comments = skipcmnt(obj, width)
            if nargin < 2, width = 80; end
            comments = {};
            while obj.pos <= numel(obj.lines)
                ln = obj.lines{obj.pos};
                ln = ln(1:min(80, numel(ln)));
                ln = [ln repmat(' ', 1, 80 - numel(ln))];
                [buf, nc] = smsim.trim_c(ln);
                if buf(1) == '!' || buf(1) == '|' || isempty(comments)
                    c = buf(1:nc);
                    comments{end+1} = c(1:min(width, numel(c))); %#ok<AGROW>
                    obj.pos = obj.pos + 1;
                else
                    break
                end
            end
        end
    end
end

function v = real_value(t)
% float(re.sub("[dD]", "e", t)) of Python: a number, inf or nan.
s = regexprep(t, '[dD]', 'e');
v = str2double(s);
if isnan(v) && isempty(regexp(s, '^[+-]?nan$', 'once', 'ignorecase'))
    m = regexp(s, '^([+-]?)inf(inity)?$', 'tokens', 'once', 'ignorecase');   % str2double knows Inf but not Infinity
    if isempty(m)
        error('smsim:Records:bad', 'bad real %s in list-directed read', t);
    end
    v = Inf;
    if strcmp(m{1}, '-'), v = -Inf; end
end
end

function [v, good] = list_value(tok)
% float32 of one list-directed real token; good is false if gfortran would reject it.
good = true;
m = regexp(tok, '^([+-]?)(inf|infinity|nan)$', 'tokens', 'once', 'ignorecase');
if ~isempty(m)
    if strcmpi(m{2}, 'nan'), v = NaN;
    elseif strcmp(m{1}, '-'), v = -Inf;
    else, v = Inf;
    end
    return
end
if isempty(regexp(tok, '^[+-]?(\d+\.?\d*|\.\d+)([eEdDqQ][+-]?\d+|[+-]\d+)?$', 'once'))
    v = [];
    good = false;
    return
end
v = double(smsim.strtof(tok));
end
