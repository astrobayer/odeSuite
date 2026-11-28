classdef tSetup < matlab.unittest.TestCase
%TSETUP gjToolboxSetup's Save and Build options, without writing pathdef.m or compiling.
%   Class map (every test declares its class in its own H1 comment):
%     [CONTRACT]  the documented interface: Save, Build, their defaults,
%                 their warnings, the report
%
%   WHY A STUB SAVEPATH. Save = true calls SAVEPATH, which writes the user's
%   pathdef.m - a machine-global file a test has no business touching
%   (decision D-240). Each test therefore puts a folder holding a stub
%   savepath.m at the TOP of the path, and a method-setup FATAL assertion
%   proves that WHICH('savepath') resolves to the stub before anything is
%   called. Name resolution for a call is the resolution WHICH reports, so
%   if the stub did not win, no test in this class runs. The stub records
%   each call and returns the status the test chose.
%
%   WHY STUB BUILD FUNCTIONS. Build = "auto" (the default) compiles the
%   native kernel when it is stale (decision D-241), and a test of the
%   default run must not compile: that is CI's "buildtool mex" step. The
%   same folder therefore holds +gjToolboxBuild/mexState.m, compilerName.m
%   and buildMex.m. A package spread over two path folders resolves a
%   function to the folder first on the path, so the stubs win over tools/,
%   and the same fatal assertion checks WHICH for each of them. The stubs
%   report the staleness and compiler the test chose and count the builds.
%
%   SYNTAX
%     results = runtests('tSetup')
%
%   INPUTS
%     (none) A test class takes no arguments.
%
%   OUTPUTS
%     (none) Results are reported through the MATLAB unit-test framework.
%
%   ERRORS
%     (none) This class raises no errors of its own.
%
%   ALGORITHM
%     The stubs keep their call counts and their answers in application
%     data on the root object, cleared by a teardown. Every call to
%     gjToolboxSetup passes RegisterDocs = false, so the only side effects
%     left are the stubbed ones; the folders it would add are already on the
%     path, so the path itself does not change.
%
%   EXAMPLE
%     runtests('tSetup')
%
%   See also GJTOOLBOXSETUP, SAVEPATH, GJTOOLBOXBUILD.BUILDMEX,
%   GJTOOLBOXBUILD.MEXSTATE, TMEXSTATE.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-11-28 12:00 UTC by Claude Opus 5.5 (Anthropic).

    properties (Constant)
        CountKey    = 'gjToolboxTestSavepathCalls'
        StatusKey   = 'gjToolboxTestSavepathStatus'
        BuildKey    = 'gjToolboxTestBuildCalls'
        StaleKey    = 'gjToolboxTestMexStale'
        CompilerKey = 'gjToolboxTestCompiler'
        FailKey     = 'gjToolboxTestBuildFails'
    end

    methods (TestClassSetup)
        function addPaths(tc)
            import matlab.unittest.fixtures.PathFixture
            here = fileparts(mfilename('fullpath'));
            root = fileparts(here);
            tc.applyFixture(PathFixture({root, fullfile(root, 'toolbox'), ...
                fullfile(root, 'tools'), here}));
        end
    end

    methods (TestMethodSetup)
        function shadowSavepathAndBuild(tc)
            %SHADOWSAVEPATHANDBUILD Put the stubs first on the path, or stop.
            import matlab.unittest.fixtures.PathFixture
            import matlab.unittest.fixtures.SuppressedWarningsFixture
            import matlab.unittest.fixtures.TemporaryFolderFixture
            f = tc.applyFixture(TemporaryFolderFixture);
            pkg = fullfile(f.Folder, '+gjToolboxBuild');
            mkdir(pkg);
            stubs = struct( ...
                'file', {fullfile(f.Folder, 'savepath.m'), ...
                         fullfile(pkg, 'mexState.m'), ...
                         fullfile(pkg, 'compilerName.m'), ...
                         fullfile(pkg, 'buildMex.m')}, ...
                'name', {'savepath', 'gjToolboxBuild.mexState', ...
                         'gjToolboxBuild.compilerName', ...
                         'gjToolboxBuild.buildMex'}, ...
                'text', {tSetup.savepathStub(), tSetup.mexStateStub(), ...
                         tSetup.compilerStub(), tSetup.buildStub()});
            for k = 1:numel(stubs)
                fid = fopen(stubs(k).file, 'w');
                tc.fatalAssertGreaterThan(fid, 0, ...
                    sprintf('could not write the stub %s', stubs(k).name));
                fprintf(fid, '%s\n', stubs(k).text{:});
                fclose(fid);
            end
            tc.applyFixture(SuppressedWarningsFixture( ...
                'MATLAB:dispatcher:nameConflict'));
            tc.applyFixture(PathFixture(f.Folder));
            tc.addTeardown(@() tSetup.clearAppdata());
            tSetup.clearAppdata();
            for k = 1:numel(stubs)
                tc.fatalAssertEqual(string(which(stubs(k).name)), ...
                    string(stubs(k).file), sprintf(['%s does not resolve ' ...
                    'to the stub, so calling gjToolboxSetup could write the ' ...
                    'real pathdef.m or compile'], stubs(k).name));
            end
        end
    end

    methods (Static)
        function clearAppdata()
            %CLEARAPPDATA Remove the stubs' state from the root object.
            keys = {tSetup.CountKey, tSetup.StatusKey, tSetup.BuildKey, ...
                tSetup.StaleKey, tSetup.CompilerKey, tSetup.FailKey};
            for k = 1:numel(keys)
                if isappdata(0, keys{k})
                    rmappdata(0, keys{k});
                end
            end
        end

        function n = calls(key)
            %CALLS How often the stub behind KEY has run (default savepath).
            if nargin < 1
                key = tSetup.CountKey;
            end
            n = getappdata(0, key);
            if isempty(n)
                n = 0;
            end
        end

        function n = builds()
            %BUILDS How often the stub buildMex has run.
            n = tSetup.calls(tSetup.BuildKey);
        end

        function t = savepathStub()
            %SAVEPATHSTUB Source of a savepath that writes nothing.
            t = {'function status = savepath(varargin)', ...
                '%SAVEPATH Test stub from tSetup; writes nothing.', ...
                sprintf('n = getappdata(0, ''%s'');', tSetup.CountKey), ...
                'if isempty(n), n = 0; end', ...
                sprintf('setappdata(0, ''%s'', n + 1);', tSetup.CountKey), ...
                sprintf('status = getappdata(0, ''%s'');', tSetup.StatusKey), ...
                'if isempty(status), status = 0; end', ...
                'end'};
        end

        function t = mexStateStub()
            %MEXSTATESTUB Source of a mexState that reports the chosen staleness.
            t = {'function s = mexState(varargin)', ...
                '%MEXSTATE Test stub from tSetup; inspects nothing.', ...
                sprintf('stale = getappdata(0, ''%s'');', tSetup.StaleKey), ...
                'if isempty(stale), stale = false; end', ...
                ['s = struct(''Gateway'', "stub", ''Exists'', ~stale, ' ...
                 '''Sources'', 1, ''Newest'', "stub.c", ''Stale'', stale, ' ...
                 '''Reason'', "stub state");'], ...
                'end'};
        end

        function t = compilerStub()
            %COMPILERSTUB Source of a compilerName that reports the chosen one.
            t = {'function name = compilerName()', ...
                '%COMPILERNAME Test stub from tSetup; queries nothing.', ...
                sprintf('name = getappdata(0, ''%s'');', tSetup.CompilerKey), ...
                'if isempty(name), name = "stub C compiler"; end', ...
                'end'};
        end

        function t = buildStub()
            %BUILDSTUB Source of a buildMex that counts and compiles nothing.
            t = {'function buildMex()', ...
                '%BUILDMEX Test stub from tSetup; compiles nothing.', ...
                sprintf('n = getappdata(0, ''%s'');', tSetup.BuildKey), ...
                'if isempty(n), n = 0; end', ...
                sprintf('setappdata(0, ''%s'', n + 1);', tSetup.BuildKey), ...
                'disp(''stub build output'');', ...
                sprintf('if isequal(getappdata(0, ''%s''), true)', tSetup.FailKey), ...
                '    error(''tSetup:stub:buildFailed'', ''stub build failed'');', ...
                'end', ...
                'end'};
        end
    end

    methods (Test, TestTags = {'contract'})
        function tSaveDefaultsToTrue(tc)
            %TSAVEDEFAULTSTOTRUE [CONTRACT] Omitting Save calls savepath once.
            tc.verifyWarningFree(@() gjToolboxSetup(RegisterDocs = false, ...
                Verbose = false));
            tc.verifyEqual(tSetup.calls(), 1);
        end

        function tSaveFalseDoesNotSave(tc)
            %TSAVEFALSEDOESNOTSAVE [CONTRACT] Save = false never calls savepath.
            tc.verifyWarningFree(@() gjToolboxSetup(RegisterDocs = false, ...
                Verbose = false, Save = false));
            tc.verifyEqual(tSetup.calls(), 0);
        end

        function tAFailedSaveWarnsAndDoesNotError(tc)
            %TAFAILEDSAVEWARNSANDDOESNOTERROR [CONTRACT] Nonzero status warns.
            setappdata(0, tSetup.StatusKey, 1);
            added = tc.verifyWarning(@() gjToolboxSetup(RegisterDocs = false, ...
                Verbose = false, Save = true), 'gjToolbox:setup:savepath');
            tc.verifyClass(added, 'string');
            tc.verifyEqual(tSetup.calls(), 1);
        end

        function tSaveRefusesANonLogical(tc)
            %TSAVEREFUSESANONLOGICAL [CONTRACT] Save is validated, not coerced.
            tc.verifyError(@() gjToolboxSetup(RegisterDocs = false, ...
                Verbose = false, Save = "yes"), ?MException);
            tc.verifyEqual(tSetup.calls(), 0);
        end

        function tBuildDefaultsToAutoAndBuildsAStaleKernel(tc)
            %TBUILDDEFAULTSTOAUTOANDBUILDSASTALEKERNEL [CONTRACT] Stale -> one build.
            setappdata(0, tSetup.StaleKey, true);
            [~, report] = tc.verifyWarningFree(@() gjToolboxSetup( ...
                RegisterDocs = false, Verbose = false, Save = false));
            tc.verifyEqual(tSetup.builds(), 1);
            tc.verifyEqual(report.Build, "built");
            tc.verifyTrue(contains(report.BuildDetail, "stub C compiler"), ...
                'the report does not name the compiler that built');
        end

        function tAutoLeavesACurrentKernelAlone(tc)
            %TAUTOLEAVESACURRENTKERNELALONE [CONTRACT] Current -> no build.
            setappdata(0, tSetup.StaleKey, false);
            [~, report] = tc.verifyWarningFree(@() gjToolboxSetup( ...
                RegisterDocs = false, Verbose = false, Save = false, ...
                Build = "auto"));
            tc.verifyEqual(tSetup.builds(), 0);
            tc.verifyEqual(report.Build, "current");
        end

        function tAlwaysBuildsACurrentKernel(tc)
            %TALWAYSBUILDSACURRENTKERNEL [CONTRACT] "always" ignores staleness.
            setappdata(0, tSetup.StaleKey, false);
            [~, report] = tc.verifyWarningFree(@() gjToolboxSetup( ...
                RegisterDocs = false, Verbose = false, Save = false, ...
                Build = "always"));
            tc.verifyEqual(tSetup.builds(), 1);
            tc.verifyEqual(report.Build, "built");
        end

        function tNeverDoesNotBuild(tc)
            %TNEVERDOESNOTBUILD [CONTRACT] "never" skips a stale kernel too.
            setappdata(0, tSetup.StaleKey, true);
            [~, report] = tc.verifyWarningFree(@() gjToolboxSetup( ...
                RegisterDocs = false, Verbose = false, Save = false, ...
                Build = "never"));
            tc.verifyEqual(tSetup.builds(), 0);
            tc.verifyEqual(report.Build, "skipped");
        end

        function tNoCompilerWarnsAndContinues(tc)
            %TNOCOMPILERWARNSANDCONTINUES [CONTRACT] No compiler is a warning.
            setappdata(0, tSetup.StaleKey, true);
            setappdata(0, tSetup.CompilerKey, "");
            [added, report] = tc.verifyWarning(@() gjToolboxSetup( ...
                RegisterDocs = false, Verbose = false), ...
                'gjToolbox:setup:noCompiler');
            tc.verifyClass(added, 'string');
            tc.verifyEqual(tSetup.builds(), 0);
            tc.verifyEqual(report.Build, "noCompiler");
            tc.verifyEqual(tSetup.calls(), 1, ...
                'the steps after the build must still run');
        end

        function tAFailedBuildWarnsAndContinues(tc)
            %TAFAILEDBUILDWARNSANDCONTINUES [CONTRACT] A build error is a warning.
            setappdata(0, tSetup.StaleKey, true);
            setappdata(0, tSetup.FailKey, true);
            [~, report] = tc.verifyWarning(@() gjToolboxSetup( ...
                RegisterDocs = false, Verbose = false, Save = false), ...
                'gjToolbox:setup:build');
            tc.verifyEqual(tSetup.builds(), 1);
            tc.verifyEqual(report.Build, "failed");
            tc.verifyTrue(contains(report.BuildDetail, ...
                "tSetup:stub:buildFailed"), ...
                'the report does not quote the build error');
        end

        function tBuildRefusesAnUnknownMode(tc)
            %TBUILDREFUSESANUNKNOWNMODE [CONTRACT] Build is a closed set.
            tc.verifyError(@() gjToolboxSetup(RegisterDocs = false, ...
                Verbose = false, Save = false, Build = "sometimes"), ...
                ?MException);
            tc.verifyEqual(tSetup.builds(), 0);
        end

        function tVerboseReportsEveryStep(tc)
            %TVERBOSEREPORTSEVERYSTEP [CONTRACT] One printed line per step.
            %   And with Verbose = false nothing is printed, the build's own
            %   output included: the stub prints a line, which must not leak.
            setappdata(0, tSetup.StaleKey, true);
            loud = evalc(['gjToolboxSetup(RegisterDocs = false, ' ...
                'Verbose = true, Save = false);']);
            for label = ["path", "saved", "build", "docs", "data"]
                tc.verifyTrue(~isempty(regexp(loud, "\n  " + label + ...
                    " +: ", 'once')), sprintf('no "%s" line in:\n%s', ...
                    label, loud));
            end
            tc.verifyTrue(contains(loud, "build  : built"), loud);
            tc.verifyTrue(contains(loud, "docs   : skipped"), loud);
            quiet = evalc(['gjToolboxSetup(RegisterDocs = false, ' ...
                'Verbose = false, Save = false);']);
            tc.verifyEqual(quiet, '');
            tc.verifyEqual(tSetup.builds(), 2);
        end
    end
end
