classdef TestFortranIO < matlab.unittest.TestCase
    %TESTFORTRANIO  Fortran format and list-directed I/O helpers (smsim.f_, es_, es_d, e_, i_, at_col, ld_*, ffmt, D,
    %   strtof, read_f, read_i, Records, Console, fstop, fpause, error), as the format checks of test_paramsio.py
    %   (test_format_helpers, test_e_format_and_format_engine) and test_standalone_util.py (test_fortran_io_formats,
    %   test_list_directed_write_matches_gfortran) and test_extreme_units_coord.py (ld_real of NaN and Infinity). The
    %   expected strings are values gfortran 16 writes (the ones in the Python tests, copied from gfortran runs); the
    %   whole write_params output, which uses them all, is compared with gfortran in TestParamsio.
    methods (Test)
        function format_helpers(tc)
            tc.verifyEqual(smsim.f_(5, 2, 0.125), ' 0.12');   % ties to even, as gfortran
            tc.verifyEqual(smsim.f_(5, 2, 0.375), ' 0.38');
            tc.verifyEqual(smsim.es_(10, 3, 1.0625), ' 1.062E+00');
            tc.verifyEqual(smsim.f_(4, 1, 1234.5), '****');
            tc.verifyEqual(smsim.i_(4, 7, 3), ' 007');
            tc.verifyEqual(strtrim(smsim.ld_real(0.43)), '0.430000007');
            tc.verifyEqual(strtrim(smsim.ld_real(0.05)), '5.00000007E-02');
            tc.verifyEqual(strtrim(smsim.ld_real(1.0e9)), '1.00000000E+09');
            tc.verifyEqual(strtrim(smsim.ld_real(1.0e8)), '100000000.');
            tc.verifyEqual(strtrim(smsim.ld_int(-3)), '-3');
            tc.verifyEqual(smsim.at_col('', 4, 'ab'), '   ab');
        end
        function e_format_and_format_engine(tc)
            % values written by gfortran for e12.4, e10.3, e9.2 of -123.456 and 9.9996e-5
            tc.verifyEqual(smsim.e_(12, 4, -123.456), ' -0.1235E+03');
            tc.verifyEqual(smsim.e_(10, 3, -123.456), '-0.123E+03');
            tc.verifyEqual(smsim.e_(9, 2, 9.9996e-5), ' 0.10E-03');
            tc.verifyEqual(smsim.ffmt('4(1x,4x,f6.2)', 1.0, 2.0, 3.0, 4.0, 5.0), ['       1.00       2.00       3.00       4.00' newline '       5.00']);
            tc.verifyEqual(smsim.ffmt('t4,a,t17,a', 'ab', 'cd'), '   ab           cd');
            tc.verifyEqual(smsim.ffmt('2x,a,f6.3,1p,1x,e9.2', 'hi', 1.0, 0.00123), '  hi 1.000  1.23E-03');
            tc.verifyEqual(smsim.ffmt('es10.3', smsim.D(1.0625)), ' 1.062E+00');
            tc.verifyEqual(smsim.ffmt('i3,l2,a4', int32(7), true, 'abcdef'), '  7 Tabcd');
        end
        function fortran_io_formats(tc)
            tc.verifyEqual(smsim.f_(8, 2, 0.5), '    0.50');
            tc.verifyEqual(smsim.f_(3, 2, 0.5), '.50');
            tc.verifyEqual(smsim.f_(5, 1, -0.04), ' -0.0');
            tc.verifyEqual(smsim.f_(4, 2, 12.5), '****');
            tc.verifyEqual(smsim.read_f('1.5d3'), single(1500));
            tc.verifyEqual(smsim.read_f('e5'), single(0));
            tc.verifyError(@() smsim.read_f('1e'), 'smsim:read_f:bad');
            tc.verifyError(@() smsim.read_i('3000000000'), 'smsim:read_i:bad');
            tc.verifyEqual(smsim.read_i('-2147483648'), -2147483648);
        end
        function list_directed_write_matches_gfortran(tc)
            % Lines copied from a gfortran run: write(*,*) of 14 REALs, then mixed items.
            vals = [1000.0, 0.0, 1.4242, 893.0, 0.32, 3.7, 1e-5, 123456789.0, 0.1, -1.3, 70.0, 0.099, 9.99999e8, -0.0];
            ref = ['   1000.00000       0.00000000       1.42420006       893.000000      0.319999993    ' ...
                   '   3.70000005       9.99999975E-06   123456792.      0.100000001      -1.29999995    ' ...
                   '   70.0000000       9.89999995E-02   999998976.      -0.00000000    '];
            tc.verifyEqual(smsim.ld_line(single(vals(1)), single(vals(2)), single(vals(3)), single(vals(4)), single(vals(5)), ...
                single(vals(6)), single(vals(7)), single(vals(8)), single(vals(9)), single(vals(10)), single(vals(11)), ...
                single(vals(12)), single(vals(13)), single(vals(14))), ref);
            tc.verifyEqual(smsim.ld_line(single(1.0), int32(2), 'x'), '   1.00000000               2 x');
            tc.verifyEqual(smsim.ld_line(int32(1), int32(3), single(1.0)), '           1           3   1.00000000    ');
            tc.verifyEqual(smsim.ld_line(true, false), ' T F');
        end
        function ffmt_rows_equals_ffmt(tc)
            % smsim.ffmt_rows writes many records by one sprintf where it can: the text equals ffmt record by record, for REAL,
            % DOUBLE PRECISION (isD) and INTEGER items, and for values that need the generic code (not finite, a field too narrow,
            % a three-digit exponent) and for a format with a character item.
            fmt = '(1x,f5.3, 1x,es11.4, 3x,f8.2, 2x,i3, 1x,es10.3)';
            X = [0.5 1.2345e-3 123.456 7 -4.5e-12;
                 0.1234 9.99999e5 -0.04 -12 6.02e23;
                 12.5 1e-30 99999.5 0 0;
                 0.25 3.0e-5 12345678.0 5 1e99;      % f5.3 too narrow, a three-digit exponent
                 NaN 1.0 1.0 1 1.0;
                 0.3 Inf 2.0 1 2.0].';
            isD = [false; true; false; false; true];
            for first = 1:2:size(X, 2) - 1
                cols = first:first + 1;
                got = smsim.ffmt_rows(fmt, X(:, cols), isD);
                recs = cell(1, numel(cols));
                for j = 1:numel(cols)
                    v = {X(1, cols(j)), smsim.D(X(2, cols(j))), X(3, cols(j)), int32(X(4, cols(j))), smsim.D(X(5, cols(j)))};
                    recs{j} = smsim.ffmt(fmt, v{:});
                end
                tc.verifyEqual(got, strjoin(recs, newline), sprintf('records %d to %d', cols(1), cols(end)));
            end
            Y = [0.5 1.2345e-3 123.456 7 -4.5e-12; 0.1234 9.99999e5 -0.04 -12 6.02e23].';
            got = smsim.ffmt_rows(fmt, Y, isD);
            want = strjoin({smsim.ffmt(fmt, 0.5, smsim.D(1.2345e-3), 123.456, int32(7), smsim.D(-4.5e-12)), ...
                smsim.ffmt(fmt, 0.1234, smsim.D(9.99999e5), -0.04, int32(-12), smsim.D(6.02e23))}, newline);
            tc.verifyEqual(got, want);
            tc.verifyEqual(smsim.ffmt_rows('(2x,f6.2)', zeros(1, 0)), '');
            tc.verifyEqual(smsim.ffmt_rows('(1x,i4, 1x,f6.1)', [3 4; 1.25 -2.5]), sprintf(' %4d %6.1f\n %4d %6.1f', 3, 1.25, 4, -2.5));
        end
        function ld_real_nonfinite_width(tc)
            tc.verifyEqual(smsim.ld_line(single(Inf)), [' ' repmat(' ', 1, 8) 'Infinity']);
            tc.verifyEqual(smsim.ld_line(single(-Inf)), [' ' repmat(' ', 1, 7) '-Infinity']);
            tc.verifyEqual(smsim.ld_line(NaN), [' ' repmat(' ', 1, 13) 'NaN']);
        end
        function es_d_and_non_finite_fields(tc)
            tc.verifyEqual(smsim.es_d(10, 3, 1.0625), ' 1.062E+00');
            tc.verifyEqual(smsim.es_d(10, 3, 1.0e-120), ' 1.000-120');   % a three-digit exponent drops the E
            tc.verifyEqual(smsim.f_(6, 2, NaN), '   NaN');
            tc.verifyEqual(smsim.f_(9, 2, -Inf), '-Infinity');
            tc.verifyEqual(smsim.f_(3, 2, Inf), 'Inf');
            tc.verifyEqual(smsim.f_(2, 2, Inf), '**');
        end
        function strtof_is_the_nearest_single(tc)
            tc.verifyEqual(smsim.strtof('0.1'), single(0.1));
            tc.verifyEqual(smsim.strtof('1.5D3'), single(1500));
            tc.verifyEqual(smsim.strtof('-2.5e-3'), single(-0.0025));
            tc.verifyEqual(smsim.strtof('16777217'), single(16777216));          % exactly half-way: ties to even
            tc.verifyEqual(smsim.strtof('16777217.0000000000001'), single(16777218));   % just above half-way: double rounding would give 16777216
            tc.verifyEqual(smsim.strtof('16777216.9999999999999'), single(16777216));   % just below half-way
            tc.verifyEqual(smsim.strtof('3e39'), single(Inf));
            tc.verifyTrue(1 / smsim.strtof('-0.0') < 0);
            tc.verifyError(@() smsim.strtof('1.2.3'), 'smsim:strtof:bad');
        end
        function read_f_rules(tc)
            tc.verifyEqual(smsim.read_f('  12', 15, 2), single(0.12));   % no point: the last d digits are the fraction
            tc.verifyEqual(smsim.read_f('', 15, 0), single(0));
            tc.verifyEqual(smsim.read_f('inf'), single(Inf));
            tc.verifyTrue(isnan(smsim.read_f('NaN')));
            tc.verifyEqual(smsim.read_f('1.5e+3'), single(1500));
            tc.verifyEqual(smsim.read_f('1.5+3'), single(1500));   % an exponent with no letter
            tc.verifyEqual(smsim.read_f('123456789012345678', 5), single(12345));   % only the first w characters are read
            tc.verifyError(@() smsim.read_f('abc'), 'smsim:read_f:bad');
        end
        function records_skipcmnt(tc)
            r = smsim.Records(sprintf('! comment\n | other\nfirst data\nlast'), 'unit');
            c = r.skipcmnt();
            tc.verifyEqual(c, {'! comment', '| other'});   % the first line is always taken, comments follow
            tc.verifyEqual(r.read_a(100), 'first data');
        end
    end
    methods (Test)
        function records_list_directed_reads(tc)
            r = smsim.Records(sprintf('1.5 2 3*7 x\n4 5,6 junk\n,, 7/\n1 / 3\nabc\n'), 'unit');
            v = r.read_list('fiiii');
            tc.verifyEqual(v, {1.5, 2, 7, 7, 7});   % the rest of the record ('x') is dropped
            r = smsim.Records(sprintf('1.5 2 3*7 x\n4 5,6 junk\n,, 7/\n1 / 3\nabc\n'), 'unit');
            [out, ok] = r.read_reals(4);
            tc.verifyTrue(ok);
            tc.verifyEqual(out(1:4), [1.5 2 7 7]);   % 3*7 is cut at n values
            [out, ok] = r.read_reals(3);
            tc.verifyTrue(ok);
            tc.verifyEqual(out(1:3), [4 5 6]);
            [out, ok] = r.read_reals(3);   % ',, 7/': two null values keep zero, then 7
            tc.verifyTrue(ok);
            tc.verifyEqual(out(1:3), [0 0 7]);
            [out, ok] = r.read_reals(3);   % a '/' ends the read and the remaining items keep their value
            tc.verifyTrue(ok);
            tc.verifyEqual(out(1:3), [1 0 0]);
            [~, ok] = r.read_reals(1);     % a bad token: nonzero status
            tc.verifyFalse(ok);
            [~, ok] = r.read_reals(1);     % end of file: nonzero status
            tc.verifyFalse(ok);
            r = smsim.Records(sprintf('3\n1 2 3\n'), 'unit');
            [n, x] = r.read_count_list();
            tc.verifyEqual([n x], [3 1 2 3]);
            tc.verifyTrue(r.eof());
            tc.verifyError(@() r.read_a(10), 'smsim:Records:eof');
        end
        function console_reads_like_standard_input(tc)
            c = smsim.Console({'abc def', '1.5 2.5', '3'}, false);
            tc.verifyEqual(c.read_a(5), 'abc d');
            tc.verifyEqual(c.read_a(8), '1.5 2.5 ');   % read(*,'(a)') into character*8 pads with blanks
            c = smsim.Console({'1.5 2.5 junk', '7'}, false);
            tc.verifyEqual(c.read_list(2), [1.5 2.5]);   % the rest of the line is dropped
            tc.verifyEqual(c.read_ints(1), 7);
            tc.verifyTrue(c.at_eof());
        end
        function stops_and_pause(tc)
            try
                evalc('smsim.fstop({''line one'', ''line two''})');
                tc.verifyFail('no stop');
            catch ME
                tc.verifyEqual(ME.identifier, 'smsim:FortranStop:Value');
                tc.verifyEqual(ME.message, ['line one' newline 'line two']);
            end
            try
                evalc('smsim.fpause(''NSTACK too small in sort2'')');
                tc.verifyFail('no pause');
            catch ME
                tc.verifyEqual(ME.identifier, 'smsim:FortranStop:Runtime');
                tc.verifyEqual(ME.message, 'NSTACK too small in sort2');
            end
        end
    end
end
