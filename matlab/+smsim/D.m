classdef D
    %D  A DOUBLE PRECISION value for smsim.ffmt (a plain double or single is a REAL, rounded to single precision).
    %   Ports fortran_io.D.
    properties
        v (1,1) double = 0
    end
    methods
        function obj = D(x)
            if nargin > 0, obj.v = double(x); end
        end
    end
end
