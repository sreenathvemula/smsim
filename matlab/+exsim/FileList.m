classdef FileList < handle
    %FILELIST  The output files that run_exsim has opened, closed together when the run ends (also after an error).
    properties
        ids = []
    end
    methods
        function f = open(obj, path)
            f = fopen(path, 'w', 'n', 'ISO-8859-1');
            if f < 0, error('exsim:run_exsim:open', 'cannot open %s for writing', path); end
            obj.ids(end+1) = f;
        end
        function closeall(obj)
            for k = 1:numel(obj.ids)
                try, fclose(obj.ids(k)); catch, end %#ok<NOCOMMA>
            end
            obj.ids = [];
        end
    end
end
