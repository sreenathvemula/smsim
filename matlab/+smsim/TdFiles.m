classdef TdFiles < handle
    %TDFILES  The output files a driver program has open. f = smsim.TdFiles(workdir); fid = f.open(name) opens
    %   workdir/name for text output ('wt', platform line ending) and remembers it; f.closeall() or the deletion of f
    %   closes every file still open, so that a STOP (an exception) leaves the files written up to that point, as the
    %   Fortran run leaves its files. Not a Fortran routine.
    properties
        workdir = '.'
        fids = []
    end
    methods
        function obj = TdFiles(workdir)
            if nargin > 0, obj.workdir = workdir; end
        end
        function fid = open(obj, name)
            fid = fopen(fullfile(obj.workdir, name), 'wt');
            if fid < 0, error('smsim:TdFiles:open', 'cannot open %s', fullfile(obj.workdir, name)); end
            obj.fids(end + 1) = fid;
        end
        function closeall(obj)
            for k = 1:numel(obj.fids)
                try, fclose(obj.fids(k)); catch, end
            end
            obj.fids = [];
        end
        function delete(obj)
            obj.closeall();
        end
    end
end
