classdef GaussStream < handle
    %GAUSSSTREAM  ran1 and gasdev in bulk with the sequence of the Fortran executable (smsim.Rng), without per-call overhead.
    %   g = smsim.fast.GaussStream(iseed) with iseed as smsim.iseed_from_seed(p.seed) returns (a non-positive integer).
    %   x = g.gasdev(n)   the next n normal deviates (single column, zero mean, unit variance), in the order of Rng.gasdev
    %   x = g.uniform(n)  the next n ran1 values (single column, in (0, 1))
    %   Use one stream for gasdev or for uniform, not for both. After any call the generator is in the state that
    %   smsim.Rng has after drawing the same numbers (an unused second deviate of a pair stays in gset, as in Fortran).
    %   The shuffle loop of ran1 and the Box-Muller accept/reject test (single arithmetic: v = 2u - 1, rsq = v1 v1 + v2 v2,
    %   reject rsq >= 1 and rsq == 0) are those of Rng and run as one MATLAB loop on local variables (about 0.1 microsecond
    %   per draw, against about 20 microseconds per deviate through the Rng object). The scale factor sqrt(-2 log(rsq)/rsq)
    %   is evaluated on the whole array of accepted pairs, with a double logarithm rounded to single. That logarithm differs
    %   from the C-runtime logf by at most 1 ulp (6e-8 relative) in about 0.1 percent of the deviates. Port of
    %   smsim.fast.rng.GaussStream (Python).
    properties
        iv = zeros(32, 1)
        idum = 0
        iy = 0
        gset = single(0)
        has_gset = false
    end
    methods
        function obj = GaussStream(iseed)
            iseed = double(iseed);
            if iseed == -2147483648, iseed = 0; end   % -idum wraps around in 32-bit arithmetic and max(., 1) then gives 1
            obj.idum = iseed;
        end
        function x = uniform(obj, n)
            iyv = zeros(n, 1);
            [obj.iv, obj.idum, obj.iy, iyv] = smsim.fast.GaussStream.ran1_fill(obj.iv, obj.idum, obj.iy, iyv);
            am = single(1) / single(2147483647);
            x = min(am * single(iyv), single(1) - single(1.2e-7));
        end
        function out = gasdev(obj, n)
            out = zeros(n, 1, 'single');
            k = 0;
            if obj.has_gset && n > 0
                out(1) = obj.gset;
                obj.has_gset = false;
                k = 1;
            end
            m = n - k;
            npairs = floor((m + 1) / 2);
            if npairs > 0
                [obj.iv, obj.idum, obj.iy, v1, v2, rsq] = smsim.fast.GaussStream.pairs_fill(obj.iv, obj.idum, obj.iy, npairs);
                fac = sqrt(single(-2) * single(log(double(rsq))) ./ rsq);
                first = v2 .* fac;
                second = v1 .* fac;
                out(k + 1:2:k + 2 * ceil(m / 2) - 1) = first(1:ceil(m / 2));
                out(k + 2:2:k + 2 * floor(m / 2)) = second(1:floor(m / 2));
                if mod(m, 2) == 1
                    obj.gset = second(end);
                    obj.has_gset = true;
                end
            end
        end
    end
    methods (Static)
        function [iv, idum, iy, out] = ran1_fill(iv, idum, iy, out)
            %RAN1_FILL  Fill out with successive iy values of ran1 (integers held in double).
            IA = 16807; IM = 2147483647; IQ = 127773; IR = 2836; NTAB = 32;
            NDIV = 1 + floor((IM - 1) / NTAB);
            for n = 1:numel(out)
                if idum <= 0 || iy == 0
                    idum = max(-idum, 1);
                    for j = NTAB + 8:-1:1
                        k = floor(idum / IQ);
                        idum = IA * (idum - k * IQ) - IR * k;
                        if idum < 0, idum = idum + IM; end
                        if j <= NTAB, iv(j) = idum; end
                    end
                    iy = iv(1);
                end
                k = floor(idum / IQ);
                idum = IA * (idum - k * IQ) - IR * k;
                if idum < 0, idum = idum + IM; end
                j = 1 + floor(iy / NDIV);
                iy = iv(j);
                iv(j) = idum;
                out(n) = iy;
            end
        end
        function [iv, idum, iy, v1o, v2o, rsqo] = pairs_fill(iv, idum, iy, m)
            %PAIRS_FILL  Draw uniform pairs until m pairs pass the gasdev test. Returns v1, v2 and rsq of the accepted pairs.
            IA = 16807; IM = 2147483647; IQ = 127773; IR = 2836; NTAB = 32;
            NDIV = 1 + floor((IM - 1) / NTAB);
            am = single(1) / single(2147483647);
            rnmx = single(1) - single(1.2e-7);
            one = single(1); two = single(2);
            v1o = zeros(m, 1, 'single'); v2o = v1o; rsqo = v1o;
            uu = zeros(1, 2, 'single');
            got = 0;
            while got < m
                for d = 1:2
                    if idum <= 0 || iy == 0   % ran1 start-up, as in ran1 (also when a draw returned iy = 0)
                        idum = max(-idum, 1);
                        for j = NTAB + 8:-1:1
                            k = floor(idum / IQ);
                            idum = IA * (idum - k * IQ) - IR * k;
                            if idum < 0, idum = idum + IM; end
                            if j <= NTAB, iv(j) = idum; end
                        end
                        iy = iv(1);
                    end
                    k = floor(idum / IQ);
                    idum = IA * (idum - k * IQ) - IR * k;
                    if idum < 0, idum = idum + IM; end
                    j = 1 + floor(iy / NDIV);
                    iy = iv(j);
                    iv(j) = idum;
                    uu(d) = min(am * single(iy), rnmx);
                end
                u1 = uu(1); u2 = uu(2);
                v1 = two * u1 - one;
                v2 = two * u2 - one;
                rsq = v1 * v1 + v2 * v2;
                if rsq >= one || rsq == single(0), continue, end
                got = got + 1;
                v1o(got) = v1; v2o(got) = v2; rsqo(got) = rsq;
            end
        end
    end
end
