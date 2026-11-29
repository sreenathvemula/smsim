classdef QCache < handle
    %QCACHE  The SAVE variables of Fortran q: qt1, qt2 and st, computed on the first call with f /= 0 and never again.
    %   c = smsim.QCache(). Pass it to smsim.q to reproduce the Fortran SAVE (a second params file read in the same
    %   process then uses the transition values of the first file). Ports path.QCache.
    properties
        done = false
        qt1 = []
        qt2 = []
        st = []
    end
end
