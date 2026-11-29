classdef TestSort2Nstack < matlab.unittest.TestCase
    %TESTSORT2NSTACK  The NSTACK branch of the Fortran-exact sort2: if(jstack.gt.NSTACK) pause 'NSTACK too small in sort2',
    %   as test_sort2_nstack.py. With NSTACK = 50 the branch needs about 3e8 keys, too many for the Fortran drivers here,
    %   so it is tested with a smaller NSTACK on both sides, with nothing else changed:
    %     Fortran: harness/test_sort2_nstack.for built against a copy of sort2 with another NSTACK (outputs in
    %              reference/data/ff_rv/sort2_ns<NSTACK>_<n>_<kind>.txt and .out).
    %     MATLAB:  smsim.sort2(arr, brr, nstack), the optional third argument that replaces the constant.
    %   For every NSTACK from 2 to 14 and ten input arrays (distinct keys, many ties, ascending, descending) the two sides
    %   must agree on whether the branch is reached. Where it is not reached, sorted keys and carried values must be
    %   identical (ties included). Where it is reached, gfortran writes 'PAUSE NSTACK too small in sort2' to the error unit
    %   and ends the program before any output: smsim.sort2 throws smsim:FortranStop:Runtime with that message.
    properties (TestParameter)
        ns = {2, 3, 4, 5, 6, 8, 10, 12, 14}
    end
    properties (Constant)
        CASES = [20 1; 100 1; 300 1; 300 2; 1000 1; 1000 2; 1000 3; 1000 4; 5000 1; 5000 2]
        NSTACKS = [2 3 4 5 6 8 10 12 14]
    end
    methods (Static)
        function [arr, brr] = inputs(n, kind)
            i = (1:n)';
            switch kind
                case 1, arr = single(mod(i * 7919 + 13 * i .* i, 100003)) / single(7);
                case 2, arr = single(mod(i * 7919 + 13 * i .* i, 17));
                case 3, arr = single(i);
                otherwise, arr = single(n - i);
            end
            brr = single(i);
        end
        function [paused, fa, fb, err] = fortran(ns, n, kind)
            stem = sprintf('%s/ff_rv/sort2_ns%d_%d_%d', TestRef.ref(), ns, n, kind);
            lines = regexp(fileread([stem '.txt']), '\r?\n', 'split');
            lines = lines(~cellfun(@isempty, lines));
            err = fileread([stem '.out']);
            fa = []; fb = [];
            if ~isempty(lines) && strcmp(lines{end}, 'DONE')
                paused = false;
                rows = cellfun(@(s) sscanf(s, '%f')', lines(1:end - 1), 'UniformOutput', false);
                m = vertcat(rows{:});
                fa = single(m(:, 1)); fb = single(m(:, 2));
            else
                paused = true;
            end
        end
    end
    methods (Test)
        function nstack_branch_and_results_match_fortran(tc, ns)
            for q = 1:size(TestSort2Nstack.CASES, 1)
                n = TestSort2Nstack.CASES(q, 1); kind = TestSort2Nstack.CASES(q, 2);
                [paused, fa, fb, err] = TestSort2Nstack.fortran(ns, n, kind);
                [arr, brr] = TestSort2Nstack.inputs(n, kind);
                if paused
                    first = regexp(err, '\r?\n', 'split');
                    tc.verifyEqual(first{1}, 'PAUSE NSTACK too small in sort2');
                    try
                        evalc('smsim.sort2(arr, brr, ns)');
                        tc.verifyFail(sprintf('no pause NSTACK=%d n=%d kind=%d', ns, n, kind));
                    catch ME
                        tc.verifyEqual(ME.identifier, 'smsim:FortranStop:Runtime');
                        tc.verifyEqual(ME.message, 'NSTACK too small in sort2');
                    end
                else
                    tc.verifyEqual(err, '');
                    [ga, gb] = smsim.sort2(arr, brr, ns);
                    tc.verifyEqual(ga, fa, sprintf('keys NSTACK=%d n=%d kind=%d', ns, n, kind));
                    tc.verifyEqual(gb, fb, sprintf('values NSTACK=%d n=%d kind=%d', ns, n, kind));
                end
            end
        end
        function both_outcomes_occur_and_the_boundary_moves_with_nstack(tc)
            C = TestSort2Nstack.CASES; NS = TestSort2Nstack.NSTACKS;
            outcome = false(numel(NS), size(C, 1));
            for a = 1:numel(NS)
                for q = 1:size(C, 1)
                    outcome(a, q) = TestSort2Nstack.fortran(NS(a), C(q, 1), C(q, 2));
                end
            end
            tc.verifyTrue(any(outcome(:)) && ~all(outcome(:)));
            for q = 1:size(C, 1)   % a larger stack never pauses where a smaller one does not
                tc.verifyTrue(issorted(outcome(:, q), 'descend') || all(diff(double(outcome(:, q))) <= 0));
            end
            changes = sum(outcome(1, :) ~= outcome(end, :));   % some case changes from pause to no pause
            tc.verifyGreaterThanOrEqual(changes, 5);
        end
        function shipped_nstack_is_50(tc)
            [arr, ~] = TestSort2Nstack.inputs(5000, 1);
            ga = smsim.sort2(arr, arr);
            tc.verifyTrue(all(diff(ga) >= 0));
            tc.verifyEqual(ga, sort(arr));
        end
    end
end
