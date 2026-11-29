function [prog, restart, fp] = ffmt_plan(fmt)
%FFMT_PLAN  The compiled program of a Fortran FORMAT for smsim.ffmt and smsim.ffmt_rows: the format flattened to arrays of
%   operations (groups expanded), the program that runs again when values remain (from the last top-level group) and the
%   plan for writing a record of plain items by one sprintf (fp). Kept between calls: the programs write thousands of lines
%   with a few formats.
persistent cache
if isempty(cache), cache = containers.Map('KeyType', 'char', 'ValueType', 'any'); end
key = char(fmt);
if isKey(cache, key)
    pr = cache(key);
else
    items = tokenise(fmt);
    isgrp = cellfun(@(it) strcmp(it.k, 'grp'), items);
    gi = find(isgrp);
    rest_items = items;
    if ~isempty(gi), rest_items = items(gi(end):end); end
    pr = {flatten(items), flatten(rest_items), []};
    pr{3} = fast_plan(pr{1});
    cache(key) = pr;
end
prog = pr{1};
restart = pr{2};
fp = pr{3};
end

function fp = fast_plan(prog)
% A format of only nX, Fw.d, ESw.d and Iw items is one C format: the whole record is then written by one sprintf call
% (one_sprintf). Anything else, or a format that does not take all the values, uses the generic code. A leading Tn counts
% as n - 1 blanks.
fp = struct('simple', false, 'cfmt', '', 'ndata', 0, 'kind', '', 'width', 0);
K = prog.K;
if isempty(K) || ~all(ismember(K, 'xpfsit')) || any(K(2:end) == 't'), return, end   % a tab only as the first item
cfmt = ''; kind = ''; pend = 0; width = 0;
for q = 1:numel(K)
    switch K(q)
        case 'x', pend = pend + prog.N(q);
        case 't', pend = prog.N(q) - 1;   % first item: the record is empty
        case 'p'
        otherwise
            w = prog.W(q); d = prog.D(q);
            if isnan(w) || (K(q) ~= 'i' && isnan(d)), return, end
            cfmt = [cfmt repmat(' ', 1, pend)]; %#ok<AGROW>
            width = width + pend + w; pend = 0;
            if K(q) == 'f', cfmt = [cfmt sprintf('%%%d.%df', w, d)]; %#ok<AGROW>
            elseif K(q) == 's', cfmt = [cfmt sprintf('%%%d.%de', w, d)]; %#ok<AGROW>
            else, cfmt = [cfmt sprintf('%%%dd', w)]; %#ok<AGROW>
            end
            kind(end+1) = K(q); %#ok<AGROW>
    end
end
fp = struct('simple', true, 'cfmt', cfmt, 'ndata', numel(kind), 'kind', kind, 'width', width);
end

function prog = flatten(items)
K = ''; N = zeros(1, 0); W = zeros(1, 0); D = zeros(1, 0);
for q = 1:numel(items)
    it = items{q};
    switch it.k
        case 'grp'
            sub = flatten(it.sub);
            for r = 1:it.n
                K = [K sub.K]; N = [N sub.N]; W = [W sub.W]; D = [D sub.D]; %#ok<AGROW>
            end
        case {'x', 't', 'p'}
            K(end+1) = it.k; N(end+1) = it.n; W(end+1) = NaN; D(end+1) = NaN; %#ok<AGROW>
        case '/'
            K(end+1) = '/'; N(end+1) = 0; W(end+1) = NaN; D(end+1) = NaN; %#ok<AGROW>
        otherwise
            code = it.k;
            if strcmp(code, 'es'), code = 's'; end
            w = it.w; d = it.d;
            if isempty(w), w = NaN; end
            if isempty(d), d = NaN; end
            K(end+1) = code; N(end+1) = 0; W(end+1) = w; D(end+1) = d; %#ok<AGROW>
    end
end
prog = struct('K', K, 'N', N, 'W', W, 'D', D);
end

function items = tokenise(fmt)
% Parse a Fortran format (with or without the outer parentheses) into a cell array of item structs.
s = lower(regexprep(fmt, '\s', ''));
[items, ~] = parse_list(s, 1);
end

function [items, pos] = parse_list(s, pos)
items = {};
while pos <= numel(s)
    c = s(pos);
    if c == ','
        pos = pos + 1;
    elseif c == ')'
        pos = pos + 1;
        return
    elseif c == '/'
        items{end+1} = struct('k', '/'); %#ok<AGROW>
        pos = pos + 1;
    else
        rest = s(pos:end);
        [tok, e] = regexp(rest, '^(\d*)\(', 'tokens', 'end', 'once');
        if ~isempty(tok)
            pos = pos + e;
            rep = 1;
            if ~isempty(tok{1}), rep = str2double(tok{1}); end
            [sub, pos] = parse_list(s, pos);
            items{end+1} = struct('k', 'grp', 'n', rep, 'sub', {sub}); %#ok<AGROW>
            continue
        end
        [tok, e] = regexp(rest, '^(\d+)p', 'tokens', 'end', 'once');
        if ~isempty(tok)
            items{end+1} = struct('k', 'p', 'n', str2double(tok{1})); %#ok<AGROW>
            pos = pos + e;
            continue
        end
        [tok, e] = regexp(rest, '^(\d*)x', 'tokens', 'end', 'once');
        if ~isempty(tok)
            n = 1;
            if ~isempty(tok{1}), n = str2double(tok{1}); end
            items{end+1} = struct('k', 'x', 'n', n); %#ok<AGROW>
            pos = pos + e;
            continue
        end
        [tok, e] = regexp(rest, '^t(\d+)', 'tokens', 'end', 'once');
        if ~isempty(tok)
            items{end+1} = struct('k', 't', 'n', str2double(tok{1})); %#ok<AGROW>
            pos = pos + e;
            continue
        end
        [tok, e] = regexp(rest, '^(\d*)(es|e|f|i|a|l)(\d*)', 'tokens', 'end', 'once');
        if isempty(tok)
            error('smsim:ffmt:format', 'cannot parse format at %s', rest);
        end
        rep = 1;
        if ~isempty(tok{1}), rep = str2double(tok{1}); end
        w = [];
        if ~isempty(tok{3}), w = str2double(tok{3}); end
        d = [];
        [dtok, e2] = regexp(rest(e+1:end), '^\.(\d+)', 'tokens', 'end', 'once');
        if ~isempty(dtok)
            d = str2double(dtok{1});
            e = e + e2;
        end
        for r = 1:rep
            items{end+1} = struct('k', tok{2}, 'w', w, 'd', d); %#ok<AGROW>
        end
        pos = pos + e;
    end
end
end
