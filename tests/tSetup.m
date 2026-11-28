classdef tSetup < matlab.unittest.TestCase
%TSETUP gjToolboxSetup's Save option, without ever writing pathdef.m.
%   Class map (every test declares its class in its own H1 comment):
%     [CONTRACT]  the documented interface: Save, its default, its warning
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
%     The stub keeps its call count and its return status in application
%     data on the root object, cleared by a teardown. Every call to
%     gjToolboxSetup passes RegisterDocs = false and Verbose = false, so the
%     only side effect left is the (stubbed) save; the folders it would add
%     are already on the path, so the path itself does not change.
%
%   EXAMPLE
%     runtests('tSetup')
%
%   See also GJTOOLBOXSETUP, SAVEPATH.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-11-28 12:00 UTC by Claude Opus 5.5 (Anthropic).

    properties (Constant)
        CountKey  = 'gjToolboxTestSavepathCalls'
        StatusKey = 'gjToolboxTestSavepathStatus'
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
        function shadowSavepath(tc)
            %SHADOWSAVEPATH Put a stub savepath.m first on the path, or stop.
            import matlab.unittest.fixtures.PathFixture
            import matlab.unittest.fixtures.SuppressedWarningsFixture
            import matlab.unittest.fixtures.TemporaryFolderFixture
            f = tc.applyFixture(TemporaryFolderFixture);
            stub = fullfile(f.Folder, 'savepath.m');
            fid = fopen(stub, 'w');
            tc.fatalAssertGreaterThan(fid, 0, 'could not write the stub');
            fprintf(fid, '%s\n', ...
                'function status = savepath(varargin)', ...
                '%SAVEPATH Test stub from tSetup; writes nothing.', ...
                sprintf('n = getappdata(0, ''%s'');', tSetup.CountKey), ...
                'if isempty(n), n = 0; end', ...
                sprintf('setappdata(0, ''%s'', n + 1);', tSetup.CountKey), ...
                sprintf('status = getappdata(0, ''%s'');', tSetup.StatusKey), ...
                'if isempty(status), status = 0; end', ...
                'end');
            fclose(fid);
            tc.applyFixture(SuppressedWarningsFixture( ...
                'MATLAB:dispatcher:nameConflict'));
            tc.applyFixture(PathFixture(f.Folder));
            tc.addTeardown(@() tSetup.clearAppdata());
            tSetup.clearAppdata();
            tc.fatalAssertEqual(string(which('savepath')), string(stub), ...
                ['savepath does not resolve to the stub, so calling ' ...
                 'gjToolboxSetup could write the real pathdef.m']);
        end
    end

    methods (Static)
        function clearAppdata()
            %CLEARAPPDATA Remove the stub's state from the root object.
            keys = {tSetup.CountKey, tSetup.StatusKey};
            for k = 1:numel(keys)
                if isappdata(0, keys{k})
                    rmappdata(0, keys{k});
                end
            end
        end

        function n = calls()
            %CALLS How often the stub savepath has run.
            n = getappdata(0, tSetup.CountKey);
            if isempty(n)
                n = 0;
            end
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
    end
end
