classdef Rng < handle
    %RNG  State of ran1 and gasdev for one run. Ports ran1 and gasdev (td_subs_from_make_file.for).
    %   r = smsim.Rng(iseed). The state (the integer idum, the shuffle table iv, iy and the gasdev pair state) lives
    %   in the object, where Fortran keeps it in SAVE variables and in the COMMON variable iseed. Integer arithmetic
    %   is exact (in double, below 2^53). Outputs and the gasdev rejection test are single, as in Fortran, so a rare
    %   accept or reject cannot differ from the Fortran run. gasdev uses logf of the C runtime (smsim.logf), the
    %   function the Fortran exe calls, so it equals the Fortran value bit for bit when smsim.crt_available is true.
    properties
        idum = 0
        iv = zeros(32, 1)
        iy = 0
        iset = 0
        gset = single(0)
    end
    properties (Constant)
        IA = 16807
        IM = 2147483647
        IQ = 127773
        IR = 2836
        NTAB = 32
        NDIV = 1 + floor((2147483647 - 1) / 32)
        AM = single(1) / single(2147483647)   % Fortran 1./IM: IM converted to REAL, giving 2**-31
        RNMX = single(1) - single(1.2e-7)
    end
    methods
        function obj = Rng(iseed)
            obj.idum = double(iseed);
        end
        function x = ran1(obj)
            %RAN1  Uniform deviate in (0, 1) as single; the shuffled generator of Numerical Recipes.
            IA = obj.IA; IM = obj.IM; IQ = obj.IQ; IR = obj.IR; NTAB = obj.NTAB;
            if obj.idum <= 0 || obj.iy == 0
                obj.idum = max(smsim.wrap32(-obj.idum), 1);   % -(-2147483648) wraps around, so idum = 1
                for j = NTAB + 8:-1:1   % warm up, filling the table with the last NTAB values
                    k = floor(obj.idum / IQ);
                    obj.idum = IA * (obj.idum - k * IQ) - IR * k;
                    if obj.idum < 0, obj.idum = obj.idum + IM; end
                    if j <= NTAB, obj.iv(j) = obj.idum; end
                end
                obj.iy = obj.iv(1);
            end
            k = floor(obj.idum / IQ);
            obj.idum = IA * (obj.idum - k * IQ) - IR * k;
            if obj.idum < 0, obj.idum = obj.idum + IM; end
            j = 1 + floor(obj.iy / obj.NDIV);
            obj.iy = obj.iv(j);
            obj.iv(j) = obj.idum;
            x = min(obj.AM * single(obj.iy), obj.RNMX);
        end
        function g = gasdev(obj)
            %GASDEV  Normal deviate (zero mean, unit variance) as single, Box-Muller with rejection.
            if obj.idum < 0, obj.iset = 0; end
            if obj.iset == 0
                while true
                    v1 = single(2) * obj.ran1() - single(1);
                    v2 = single(2) * obj.ran1() - single(1);
                    rsq = v1 * v1 + v2 * v2;
                    if ~(rsq >= single(1) || rsq == single(0)), break, end
                end
                fac = smsim.sqrtf(single(-2) * smsim.logf(rsq) / rsq);
                obj.gset = v1 * fac;
                obj.iset = 1;
                g = v2 * fac;
            else
                obj.iset = 0;
                g = obj.gset;
            end
        end
        function x = ran1_array(obj, n)
            %RAN1_ARRAY  n successive ran1 values as a single column.
            x = zeros(n, 1, 'single');
            for i = 1:n, x(i) = obj.ran1(); end
        end
        function x = gasdev_array(obj, n)
            %GASDEV_ARRAY  n successive gasdev values as a single column.
            x = zeros(n, 1, 'single');
            for i = 1:n, x(i) = obj.gasdev(); end
        end
    end
end
