classdef TestRvFast < matlab.unittest.TestCase
    %TESTRVFAST  The fast double-precision RV path (smsim.rv_gm_fast: vectorised Gauss-Legendre moments, double peak
    %   factors) against the gfortran reference of TestRv (320 cases of the 10 params files) and against a converged integral.
    %   Measured maxima (relative, 306 cases without ena_eps3): moments 1.4e-3 (m0), 2.6e-4, 1.2e-4, 1.2e-4; deltay 1.2e-3;
    %   pk_rms_dk80_eq2 1.6e-4; gmsim 6.1e-4. The fast moments differ from a converged quadrature (level 2) by at most
    %   9e-8, and the converged quadrature differs from Fortran by the same amounts: the differences come from Fortran's
    %   float32 adaptive odeint (eps_int = 1e-5, float32 round-off; for ena_eps3, eps_int = 1e-3, the Fortran moments are off by
    %   up to 1.3e-2 and gmsim by 2.1e-2). Time per gm_rv: 9 ms (exact path: 100 ms).
    methods (Test)
        function fast_against_fortran_and_converged(tc)
            labels = TestRv.labels();
            tol = struct('amom0', 2e-3, 'amom1', 4e-4, 'amom2', 2e-4, 'amom4', 2e-4, 'gmsim', 1e-3);
            for L = 1:numel(labels)
                [p, d, fup] = TestRv.load_case(labels{L});
                S = TestRv.runs(labels{L});
                eps3 = strcmp(labels{L}, 'ena_eps3');
                for i = 1:numel(S)
                    sp = S(i); f = TestRv.fortran(d, sp.key);
                    if abs(f.gmsim - TestRv.YNULL) < 1e-4, continue, end
                    [run, per] = TestRv.make_run(p, sp);
                    res = [];
                    evalc('res = smsim.rv_gm_fast(run, fup, per);');
                    run2 = run; if per, run2.fosc = 1 / per; else, run2.fosc = 1; end
                    if run2.iaorins > 1, run2.idva = 0; end
                    m1 = smsim.rv_moments_fast(run2, fup, 1); mc = smsim.rv_moments_fast(run2, fup, 2);
                    tc.verifyLessThan(max(abs(m1 - mc) ./ abs(mc)), 2e-7, [labels{L} ' ' sp.key ' fast vs converged']);
                    if eps3, scale = 150; else, scale = 1; end
                    for n = fieldnames(tol)'
                        n = n{1};
                        if strcmp(n, 'gmsim'), got = res.gmsim; else, got = res.(n); end
                        tc.verifyLessThan(abs(got - f.(n)) / abs(f.(n)), scale * tol.(n), [labels{L} ' ' sp.key ' ' n]);
                    end
                end
            end
        end
        function oscillator_moments_against_converged(tc)
            % smsim.rv_moments_osc (fine and coarse nested grids, fine nodes only in a window round fosc) against the converged
            % integral (level 2) in every oscillator case of TestRv with damping of 0.05 or more. Measured maximum 8.6e-10, the
            % limit of the converged integral. Several periods in one call, as the loop programs use it.
            labels = TestRv.labels();
            worst = 0; n = 0;
            for L = 1:numel(labels)
                [p, ~, fup] = TestRv.load_case(labels{L});
                S = TestRv.runs(labels{L});
                for i = 1:numel(S)
                    [run, per] = TestRv.make_run(p, S(i));
                    if run.iaorins ~= 2 || per <= 0 || run.damp < 0.05, continue, end
                    run2 = run; run2.idva = 0;
                    pers = per * [1; 0.31; 2.9];
                    m = smsim.rv_moments_osc(run2, fup, 1 ./ pers);
                    for k = 1:numel(pers)
                        r3 = run2; r3.fosc = 1 / pers(k);
                        mc = smsim.rv_moments_fast(r3, fup, 2);
                        e = max(abs(m(k, :) - mc) ./ abs(mc));
                        worst = max(worst, e); n = n + 1;
                        tc.verifyLessThan(e, 2e-8, sprintf('%s %s period %g', labels{L}, S(i).key, pers(k)));
                    end
                end
            end
            tc.log(1, sprintf('MEASURED rv_moments_osc: %d oscillators, largest relative difference from the converged integral %.3g', n, worst));
        end
        function ground_motion_moments_against_converged(tc)
            % smsim.rv_moments_gm (the fine grid) against the converged integral for velocity and acceleration, measured 1e-9
            labels = TestRv.labels();
            worst = 0;
            for L = 1:numel(labels)
                [p, ~, fup] = TestRv.load_case(labels{L});
                S = TestRv.runs(labels{L});
                for i = 1:numel(S)
                    [run, ~] = TestRv.make_run(p, S(i));
                    if run.iaorins ~= 1 || ~any(run.idva == [1 2]), continue, end
                    m = smsim.rv_moments_gm(run, fup, run.idva);
                    mc = smsim.rv_moments_fast(run, fup, 2);
                    e = max(abs(m - mc) ./ abs(mc));
                    worst = max(worst, e);
                    tc.verifyLessThan(e, 2e-7, [labels{L} ' ' S(i).key]);
                end
            end
            tc.log(1, sprintf('MEASURED rv_moments_gm: largest relative difference from the converged integral %.3g', worst));
        end
        function motion_batch_equals_scalar(tc)
            % smsim.rv_motion_osc (oscillators and ground motion in one call) against smsim.motion_from_moments with the fast
            % peak factors, on the same moments: every field of smsim.rv_result equal bit for bit, in every oscillator and
            % PGV/PGA case of TestRv. Cases that the batch code declines (table edges, which print messages in the scalar code)
            % must be declined, not computed.
            labels = TestRv.labels();
            names = fieldnames(smsim.rv_result());
            ncmp = 0; ndecl = 0;
            for L = 1:numel(labels)
                [p, ~, fup] = TestRv.load_case(labels{L});
                S = TestRv.runs(labels{L});
                for i = 1:numel(S)
                    [run, per] = TestRv.make_run(p, S(i));
                    if run.iaorins == 2 && per > 0 && run.damp >= 0.05
                        pers = double(single(per * [1; 0.7])); idva = [0; 0];
                        run2 = run; run2.idva = 0;
                        m = smsim.rv_moments_osc(run2, fup, 1 ./ pers);
                    elseif run.iaorins == 1 && any(run.idva == [1 2])
                        pers = 0; idva = run.idva; run2 = run;
                        m = smsim.rv_moments_fast(run, fup);
                    else
                        continue
                    end
                    out = '';
                    b = [];
                    out = evalc('b = smsim.rv_motion_osc(run2, pers, m, idva);'); %#ok<NASGU>
                    tc.verifyEmpty(strtrim(out), 'the batch code printed something');
                    if ~b.ok, ndecl = ndecl + 1; continue, end
                    for k = 1:numel(pers)
                        r2 = run2; if idva(k) == 0, r2.fosc = 1 / pers(k); end
                        res = smsim.motion_from_moments(r2, pers(k), m(k, 1), m(k, 2), m(k, 3), m(k, 4), [], false, true);
                        for n = 1:numel(names)
                            a = res.(names{n}); v = b.(names{n})(k);
                            ncmp = ncmp + 1;
                            if ~(a == v || (isnan(a) && isnan(v)))
                                tc.verifyFail(sprintf('%s %s period %g %s: scalar %.9g, batch %.9g', labels{L}, S(i).key, pers(k), names{n}, a, v));
                            end
                        end
                    end
                end
            end
            tc.verifyGreaterThan(ncmp, 10000);
            tc.log(1, sprintf('MEASURED rv_motion_osc: %d values equal to the scalar code, %d cases declined', ncmp, ndecl));
        end
        function cell_moments_against_converged(tc)
            % smsim.rv_moments_cells (one set of panels for all cells of a table, filters and crustal amplification evaluated once)
            % against the converged integral of each cell, oscillators with damping of 0.05 or more and PGV and PGA, two cells
            % with different magnitudes and distances in each call. Tolerance 2e-8 (the spectrum omits only the REAL-exact tail of
            % the diminution).
            labels = TestRv.labels();
            worst = 0; n = 0;
            for L = 1:numel(labels)
                [p, ~, fup] = TestRv.load_case(labels{L});
                S = TestRv.runs(labels{L});
                for i = 1:numel(S)
                    [run, per] = TestRv.make_run(p, S(i));
                    if run.iaorins == 2 && per > 0 && run.damp >= 0.05
                        fosc = 1 / per; iv = 0; run.idva = 0;
                    elseif run.iaorins == 1 && any(run.idva == [1 2])
                        fosc = 0; iv = run.idva;
                    else
                        continue
                    end
                    r2 = smsim.setup_run(run.params, run.amag + 0.4, run.r * 1.7, 'rrup', run.rrup, 'iaorins', run.iaorins, ...
                        'idva', run.idva, 'damp', run.damp);
                    r2.rmod = run.rmod * 1.7; r2.f_ff = run.f_ff;
                    r2.gs = smsim.const_am0_gsprd(run.params, r2.scale.am0, r2.amag, r2.rmod, run.rrup);
                    runs = [run; r2];
                    m = smsim.rv_moments_cells(runs, fup, fosc, iv);
                    for k = 1:2
                        rk = runs(k); rk.fosc = fosc; if fosc == 0, rk.fosc = 1; end
                        mc = smsim.rv_moments_fast(rk, fup, 2);
                        e = max(abs(m(k, :) - mc) ./ abs(mc));
                        worst = max(worst, e); n = n + 1;
                        tc.verifyLessThan(e, 2e-8, sprintf('%s %s cell %d', labels{L}, S(i).key, k));
                    end
                end
            end
            tc.log(1, sprintf('MEASURED rv_moments_cells: %d cells, largest relative difference from the converged integral %.3g', n, worst));
        end
    end
end
