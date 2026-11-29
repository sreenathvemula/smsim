classdef TestExsimZeroDraw < handle
    %TESTEXSIMZERODRAW  A generator stub whose ran1 always returns 0, for the createRandomWeight branch Fortran cannot reach.
    %   Not a test class.
    methods
        function x = ran1(~)
            x = single(0);
        end
    end
end
