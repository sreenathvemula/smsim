classdef FortranUnits < handle
    %FORTRANUNITS  What gfortran leaves in a file that the program opens and never closes. Ports smsim.unitfiles.
    %   gm_td_drvr.for and fas_td_drvr.for open the time-series file (unit nuacc) for every magnitude and distance and
    %   never close it. gfortran buffers a unit and writes the last part of its buffer only when the program ends. A
    %   second unit opened on the same file name truncates the file, so after two or more saved series the file holds
    %   the second series with, at the place where the buffer of the first unit is written at the end, records of the
    %   first series, or zeros between two parts of the file.
    %   Buffer: a unit collects records and writes them when the buffer holds 4096 bytes or more, after the record that
    %   reaches that size. A file that exists and is not empty when it is opened is truncated, and the first record is
    %   then written at once, before the 4096-byte rule applies.
    %   Exit: the buffers of the open units are written when the program ends, one unit after the other, in the order
    %   in which libgfortran closes its units. That order comes from the tree of units inside libgfortran (a treap: a
    %   search tree on the unit number with a pseudo-random priority per unit, the unit at the root is closed first).
    %   The priority of a unit comes from x = mod(22611 x + 10, 55001) (start 5341), one value per unit that the
    %   program creates. get_lun takes the highest free unit number from 99 down. The generator and the number of
    %   values drawn before the first unit of the driver (DRAWS_BEFORE_DRIVER_UNITS) are not taken from the libgfortran
    %   source: the constant was fitted to the files that the gfortran executables of fas_td_drvr and gm_td_drvr wrote
    %   in 187 random runs, and the model gives the whole layout of the file in 160 of them (see the Python module).
    %   Usage: u = smsim.FortranUnits(); n = u.open_unit() at each get_lun and open; u.close_unit(n) at each close;
    %   u.write_series(n, path, lines) for the file that stays open (lines: a cellstr, one record each); u.finish()
    %   when the program ends, a STOP included. Not a Fortran routine.
    properties (Constant)
        BUFFER_BYTES = 4096
        DRAWS_BEFORE_DRIVER_UNITS = 406
    end
    properties
        x = 5341
        root = 0
        unit = zeros(0, 1)    % node arrays: unit number, priority, left and right child (0 = none)
        pri = zeros(0, 1)
        left = zeros(0, 1)
        right = zeros(0, 1)
        is_open = false(1, 100)   % is_open(u + 1)
        pending = struct('unit', {}, 'path', {}, 'offset', {}, 'data', {})
    end
    methods
        function obj = FortranUnits(draws_before)
            if nargin < 1, draws_before = smsim.FortranUnits.DRAWS_BEFORE_DRIVER_UNITS; end
            for u = [5 6 0], obj.create(u); end
            for k = 1:draws_before, obj.rnd(); end
        end
        function u = open_unit(obj)
            %OPEN_UNIT  get_lun followed by open: the highest unit number from 99 down that is free, now connected.
            u = -1;
            for k = 99:-1:10
                if ~obj.is_open(k + 1)
                    obj.create(k);
                    u = k;
                    return
                end
            end
        end
        function close_unit(obj, u)
            %CLOSE_UNIT  close(unit = u) of a unit whose file is written completely by the program.
            obj.root = obj.delete_node(u, obj.root);
            obj.is_open(u + 1) = false;
        end
        function write_series(obj, u, path, lines)
            %WRITE_SERIES  The records of one series on unit u opened on path: the part gfortran has written is in the
            %   file now, the rest is kept for finish.
            if ischar(lines), lines = {lines}; end
            if ispc, eol = uint8([13 10]); else, eol = uint8(10); end
            n = numel(lines);
            lens = zeros(n, 1);
            for i = 1:n, lens(i) = numel(lines{i}) + numel(eol); end
            existing = false;
            d = dir(path);
            if ~isempty(d) && ~d(1).isdir && d(1).bytes > 0, existing = true; end
            flushed = 0; ndirty = 0;
            for i = 1:n
                ndirty = ndirty + lens(i);
                if (i == 1 && existing) || ndirty >= obj.BUFFER_BYTES
                    flushed = flushed + ndirty;
                    ndirty = 0;
                end
            end
            data = zeros(1, sum(lens), 'uint8');
            pos = 0;
            for i = 1:n
                m = numel(lines{i});
                data(pos + (1:m)) = uint8(lines{i});
                data(pos + m + (1:numel(eol))) = eol;
                pos = pos + lens(i);
            end
            fid = fopen(path, 'wb');   % the open truncates the file, the written buffers follow
            if fid < 0, error('smsim:FortranUnits:open', 'cannot open %s', path); end
            fwrite(fid, data(1:flushed), 'uint8');
            fclose(fid);
            if flushed < numel(data)
                obj.pending(end + 1) = struct('unit', u, 'path', path, 'offset', flushed, 'data', data(flushed + 1:end));
            end
        end
        function finish(obj)
            %FINISH  The program ends: write the buffers of the units that are still open, in closing order.
            order = zeros(1, 0);
            while obj.root ~= 0
                order(end + 1) = obj.unit(obj.root); %#ok<AGROW>
                obj.root = obj.delete_root(obj.root);
            end
            obj.is_open(:) = false;
            pend = obj.pending;
            obj.pending = pend([]);
            for u = order
                for k = 1:numel(pend)
                    if pend(k).unit == u, write_at(pend(k).path, pend(k).offset, pend(k).data); end
                end
            end
        end
    end
    methods (Access = private)
        function v = rnd(obj)
            obj.x = mod(22611 * obj.x + 10, 55001);
            v = obj.x;
        end
        function create(obj, u)
            obj.unit(end + 1, 1) = u;
            obj.pri(end + 1, 1) = obj.rnd();
            obj.left(end + 1, 1) = 0;
            obj.right(end + 1, 1) = 0;
            obj.root = obj.insert_node(numel(obj.unit), obj.root);
            obj.is_open(u + 1) = true;
        end
        function t = insert_node(obj, new, t)
            if t == 0, t = new; return, end
            if obj.unit(new) < obj.unit(t)
                obj.left(t) = obj.insert_node(new, obj.left(t));
            elseif obj.unit(new) > obj.unit(t)
                obj.right(t) = obj.insert_node(new, obj.right(t));
            end
            if obj.left(t) ~= 0 && obj.pri(t) < obj.pri(obj.left(t)), t = obj.rot_right(t); end
            if obj.right(t) ~= 0 && obj.pri(t) < obj.pri(obj.right(t)), t = obj.rot_left(t); end
        end
        function n = rot_right(obj, t)
            n = obj.left(t);
            obj.left(t) = obj.right(n);
            obj.right(n) = t;
        end
        function n = rot_left(obj, t)
            n = obj.right(t);
            obj.right(t) = obj.left(n);
            obj.left(n) = t;
        end
        function tmp = delete_root(obj, t)
            if obj.left(t) == 0, tmp = obj.right(t); return, end
            if obj.right(t) == 0, tmp = obj.left(t); return, end
            if obj.pri(obj.left(t)) > obj.pri(obj.right(t))
                tmp = obj.rot_right(t);
                obj.right(tmp) = obj.delete_root(t);
            else
                tmp = obj.rot_left(t);
                obj.left(tmp) = obj.delete_root(t);
            end
        end
        function t = delete_node(obj, u, t)
            if t == 0, return, end
            if u < obj.unit(t)
                obj.left(t) = obj.delete_node(u, obj.left(t));
            elseif u > obj.unit(t)
                obj.right(t) = obj.delete_node(u, obj.right(t));
            else
                t = obj.delete_root(t);
            end
        end
    end
end

function write_at(path, offset, data)
fid = fopen(path, 'r+b');
fseek(fid, 0, 'eof');
sz = ftell(fid);
if offset > sz, fwrite(fid, zeros(1, offset - sz, 'uint8'), 'uint8'); end
fseek(fid, offset, 'bof');
fwrite(fid, data, 'uint8');
fclose(fid);
end
