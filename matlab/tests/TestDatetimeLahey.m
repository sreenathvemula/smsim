classdef TestDatetimeLahey < matlab.unittest.TestCase
    %TESTDATETIMELAHEY  DATETIME.FOR in its Lahey form (the active code of get_date and get_time) against the original file,
    %   as test_datetime_lahey.py.
    %   gfortran has no DATE or TIME subroutine and no flag adds one: linking the original DATETIME.FOR fails with undefined
    %   references to date_ and time_. The driver reference/harness/test_datetime.for therefore defines stand-ins for DATE and
    %   TIME that return mm/dd/yy and hh:mm:ss for an instant given on the command line, and links the original DATETIME.FOR to
    %   them (reference/data/ff_rv/datetime_<day>_<clock>.txt).
    %   What this tests: the code of DATETIME.FOR (the call, and the blank padding or truncation of the argument for lengths
    %   8, 10 or 11 and 5) against smsim.get_date and smsim.get_time with style 'lahey', for four fixed instants.
    %   What it does not test: that Lahey's own DATE and TIME return these two formats. That is an assumption taken from the
    %   comments of the Fortran file (character*8) and from Lahey usage, not checked against a Lahey compiler. The Microsoft
    %   layout of the same file is tested in TestStandaloneUtil.
    properties (TestParameter)
        instant = struct('a', {{'20260314', '091507'}}, 'b', {{'19991231', '235959'}}, 'c', {{'20000102', '000000'}}, ...
            'd', {{'20261128', '120001'}})
    end
    methods (Test)
        function get_date_and_get_time_lahey_style(tc, instant)
            day = instant{1}; clock = instant{2};
            now_ = datetime(str2double(day(1:4)), str2double(day(5:6)), str2double(day(7:8)), ...
                str2double(clock(1:2)), str2double(clock(3:4)), str2double(clock(5:6)) + 0.123456);
            L = TestReff.clean_lines(fileread(sprintf('%s/ff_rv/datetime_%s_%s.txt', TestRef.ref(), day, clock)));
            ref = struct();
            for i = 1:numel(L)
                p = strsplit(L{i}, '|', 'CollapseDelimiters', false);
                ref.(p{1}) = p{2};
            end
            tc.assertEqual(numel(fieldnames(ref)), 6);
            for t = {{'D8', 8}, {'D10', 10}, {'D5', 5}}
                tc.verifyEqual(smsim.get_date(t{1}{2}, now_, 'lahey'), ref.(t{1}{1}), t{1}{1});
            end
            for t = {{'T8', 8}, {'T11', 11}, {'T5', 5}}
                tc.verifyEqual(smsim.get_time(t{1}{2}, now_, 'lahey'), ref.(t{1}{1}), t{1}{1});
            end
        end
    end
end
