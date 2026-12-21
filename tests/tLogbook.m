classdef tLogbook < matlab.unittest.TestCase
%TLOGBOOK  Unit tests of the common messaging function logbook.m.
%
%   DESCRIPTION
%     Carried word for word by every astrobayer toolbox, like logbook.m, and
%     therefore without a toolbox's version stamp. It finds the toolbox's
%     copy, +<toolbox>/+internal/logbook.m, from tests/optionsFront.m.
%     Change this file in ONE place (ci-admin options/) and copy it.
%
%       results = runtests("tLogbook")
%
%   COVERAGE
%     The screen and the file, each alone and both; the defaults (screen,
%     no file); a % and a backslash printed as themselves; a string and a
%     char message alike; the line end left to the caller; the argument
%     checks raise MATLAB's validator identifiers.
%
%   Created:  2026-12-21
%   Author:   Matthias Weigelt with support of Anthropic Claude
%             (Claude Opus 5.5, 2026-12-21). Version 1.0.0.

    properties
        Fn     % the toolbox's logbook
        File   % a temporary file name
    end

    methods (TestMethodSetup)
        function setUp(tc)
            front = optionsFront();
            package = fileparts(fileparts(front.engine));
            [~, name] = fileparts(package);
            tc.Fn = str2func(extractAfter(string(name), 1) + ".internal.logbook");
            fixture = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            tc.File = fullfile(fixture.Folder, "log.txt");
        end
    end

    methods (Test)

        function tTheDefaultPrintsOnScreenAndWritesNoFile(tc)
            out = evalc('tc.Fn("one line" + newline)');
            tc.verifyEqual(string(out), "one line" + newline);
            tc.verifyFalse(isfile(tc.File));
        end

        function tTheFileAndTheScreenTakeTheSameText(tc)
            f = fopen(tc.File, "w");
            out = evalc('tc.Fn(sprintf("%d of %d\n", 3, 4), f, true)');
            fclose(f);
            tc.verifyEqual(string(out), "3 of 4" + newline);
            tc.verifyEqual(string(fileread(tc.File)), "3 of 4" + newline);
        end

        function tTheFileAloneIsQuiet(tc)
            f = fopen(tc.File, "w");
            out = evalc('tc.Fn("quiet", f, false)');
            fclose(f);
            tc.verifyEqual(out, '');
            tc.verifyEqual(string(fileread(tc.File)), "quiet");
        end

        function tNothingWhenNeitherIsAsked(tc)
            out = evalc('tc.Fn("nowhere", -1, false)');
            tc.verifyEqual(out, '');
        end

        function tPercentAndBackslashPrintAsThemselves(tc)
            msg = "50 % of C:\data\x.txt, \n stays";
            f = fopen(tc.File, "w");
            out = evalc('tc.Fn(msg, f)');
            fclose(f);
            tc.verifyEqual(string(out), msg);
            tc.verifyEqual(string(fileread(tc.File)), msg);
        end

        function tCharAndStringAgree(tc)
            a = evalc('tc.Fn(''abc'')');
            b = evalc('tc.Fn("abc")');
            tc.verifyEqual(a, b);
        end

        function tTheArgumentsAreChecked(tc)
            tc.verifyError(@() tc.Fn(42), "MATLAB:validators:mustBeTextScalar");
            tc.verifyError(@() tc.Fn(["a" "b"]), "MATLAB:validators:mustBeTextScalar");
            tc.verifyError(@() tc.Fn("x", 1.5), "MATLAB:validators:mustBeInteger");
            tc.verifyError(@() tc.Fn("x", -1, "yes"), "MATLAB:validation:UnableToConvert");
        end

    end
end
