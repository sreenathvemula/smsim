classdef NumberRecords < handle
    %NUMBERRECORDS  Fast reader of a column file of plain numbers, with the methods of smsim.Records that the ratios program uses.
    %   r = smsim.fast.NumberRecords.from_file(path)
    %   r.skip(n)                  n times read(nu,*) with no items (n records)
    %   [dum, ok] = r.read_reals(n) the next n numbers of the next record as a row of max(60, n) doubles that hold singles (ok false at the end of the file)
    %   The columns files of the loop programs are lines of blank-separated plain decimal numbers (digits, a decimal point, an
    %   exponent with E or D). Every line after the skipped ones is checked once, at the first read_reals(n): when every line
    %   holds at least n plain numbers, all lines are converted with sscanf at once (a decimal number is converted to double and
    %   then to single, which differs from smsim.strtof only for a decimal that lies within 1e-16 of a midpoint between two
    %   singles). Otherwise (a comma, a null value, r*c, "/", NaN or Infinity, a short record, a bad token) the file is read by
    %   smsim.Records from the position reached, which has the list-directed behaviour of Fortran for those lines.
    properties
        path
        lines = {}
        pos = 1
        mode = ''       % '' (not decided), 'fast' or 'exact'
        table = []      % numbers of the remaining lines (fast mode), one row per line
        row = 0
        exact           % smsim.Records of the same file (exact mode)
    end
    methods (Static)
        function r = from_file(path)
            r = smsim.fast.NumberRecords();
            r.path = path;
            r.lines = smsim.Records.split_lines(fileread(path));
        end
    end
    methods
        function skip(obj, n)
            if strcmp(obj.mode, 'exact'), obj.exact.skip(n); return, end
            if n > 0
                if obj.pos + n - 1 > numel(obj.lines)
                    error('smsim:Records:eof', '%s: end of file', obj.path);
                end
                obj.pos = obj.pos + n;
            end
        end
        function [dum, ok] = read_reals(obj, n)
            if isempty(obj.mode), obj.decide(n); end
            if strcmp(obj.mode, 'exact')
                [dum, ok] = obj.exact.read_reals(n);
                return
            end
            obj.row = obj.row + 1;
            if obj.row > size(obj.table, 1)
                dum = zeros(1, max(60, n)); ok = false;
                return
            end
            dum = zeros(1, max(60, n));   % as smsim.Records.read_reals: a row of doubles that hold singles
            dum(1:n) = double(single(obj.table(obj.row, 1:n)));
            ok = true;
        end
    end
    methods (Access = private)
        function decide(obj, n)
            rest = obj.lines(obj.pos:end);
            tok = '[-+]?(\d+\.?\d*|\.\d+)([eEdD][-+]?\d+)?';
            pat = ['^\s*' tok '(\s+' tok ')*\s*$'];
            regular = ~isempty(rest) && all(~cellfun(@isempty, regexp(rest, pat, 'once')));
            tab = [];
            if regular
                tab = zeros(numel(rest), n);
                for i = 1:numel(rest)
                    v = sscanf(strrep(strrep(rest{i}, 'D', 'E'), 'd', 'e'), '%f').';
                    if numel(v) < n, regular = false; break, end
                    tab(i, :) = v(1:n);
                end
            end
            if regular
                obj.mode = 'fast'; obj.table = tab; obj.row = 0;
            else
                obj.mode = 'exact';
                obj.exact = smsim.Records.from_file(obj.path);
                obj.exact.pos = obj.pos;
            end
        end
    end
end
