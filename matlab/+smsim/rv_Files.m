classdef rv_Files < handle
    %RV_FILES  The output files that a driver program has open, closed when the program ends or fails (the Fortran STOP
    %   closes every unit). f = smsim.rv_Files(); fid = f.open(path) opens path for text writing; f.close(fid) closes one
    %   file; f.closeall() closes all of them. The object is a handle, so a cleanup that captures it still works after
    %   the workspace of the driver is gone (a nested function that reads a workspace variable does not).
    properties
        ids = []
    end
    methods
        function fid = open(obj, path)
            fid = fopen(path, 'wt');
            if fid < 0, error('smsim:rv_Files:open', 'cannot open %s for writing', path); end
            obj.ids(end + 1) = fid;
        end
        function close(obj, fid)
            try, fclose(fid); catch, end
            obj.ids(obj.ids == fid) = [];
        end
        function closeall(obj)
            for k = 1:numel(obj.ids)
                try, fclose(obj.ids(k)); catch, end
            end
            obj.ids = [];
        end
        function delete(obj)
            obj.closeall();
        end
    end
end
