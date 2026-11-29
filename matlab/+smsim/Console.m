classdef Console < smsim.Records
    %CONSOLE  Standard input as Fortran reads it: read(*,'(a)') takes one line, read(*,*) takes items from
    %   successive lines and drops the rest of the last line it used. Prompts are echoed like write(*,'(a)').
    %   c = smsim.Console(lines, echo) with lines a cellstr. Ports fortran_io.Console.
    properties
        echo = true
    end
    methods
        function obj = Console(lines, echo)
            obj@smsim.Records(cellfun(@(s) regexprep(s, '[\r\n]+$', ''), cellstr(lines), 'UniformOutput', false), '');
            if nargin >= 2, obj.echo = echo; end
        end
        function prompt(obj, text)
            if obj.echo, fprintf('%s\n', text); end
        end
        function tf = at_eof(obj)
            tf = obj.eof();
        end
        function ln = read_line(obj)
            if obj.pos > numel(obj.lines), error('smsim:Records:eof', 'end of input'); end
            ln = obj.lines{obj.pos};
            obj.pos = obj.pos + 1;
        end
        function s = read_a(obj, width)
            % read(*,'(a)') into character*width: truncated or blank-padded to width.
            ln = obj.read_line();
            ln = ln(1:min(width, numel(ln)));
            s = [ln repmat(' ', 1, width - numel(ln))];
        end
        function v = read_list(obj, n)
            % n REAL values (double) from successive lines, as a row vector.
            c = read_list@smsim.Records(obj, repmat('r', 1, n));
            v = cell2mat(c);
        end
        function v = read_ints(obj, n)
            v = obj.read_list(n);
            v = fix(v);
        end
    end
end
