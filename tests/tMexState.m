classdef tMexState < matlab.unittest.TestCase
%TMEXSTATE gjToolboxBuild.mexState and compilerName, on a scratch tree.
%   Class map (every test declares its class in its own H1 comment):
%     [CONTRACT]  the documented interface: the fields, missing, stale,
%                 current, no sources; the compiler query's type
%
%   WHY A SCRATCH TREE. The question "is the gateway older than a source"
%   is answered from modification times, so the tests build a temporary
%   root with a csrc/ folder and a gateway file and set the times
%   explicitly. The real tree is never inspected and nothing is compiled
%   (decision D-241): whether the repository's kernel is current depends on
%   the machine, and a default-tier test may not depend on that.
%
%   SYNTAX
%     results = runtests('tMexState')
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
%     Modification times are set with java.io.File.setLastModified, which
%     MATLAB's own file functions cannot do; a test that needs it is
%     filtered by an assumption when the JVM is absent. The two times are an
%     hour apart, far beyond any file system's timestamp resolution.
%
%   EXAMPLE
%     runtests('tMexState')
%
%   See also GJTOOLBOXBUILD.MEXSTATE, GJTOOLBOXBUILD.COMPILERNAME, TSETUP.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-11-28 22:30 UTC by Claude Opus 5.5 (Anthropic).

    properties
        Root
    end

    methods (TestClassSetup)
        function addPaths(tc)
            import matlab.unittest.fixtures.PathFixture
            here = fileparts(mfilename('fullpath'));
            root = fileparts(here);
            tc.applyFixture(PathFixture({fullfile(root, 'toolbox'), ...
                fullfile(root, 'tools')}));
        end
    end

    methods (TestMethodSetup)
        function scratchTree(tc)
            %SCRATCHTREE A root with an empty csrc/ and the gateway's folder.
            import matlab.unittest.fixtures.TemporaryFolderFixture
            f = tc.applyFixture(TemporaryFolderFixture);
            tc.Root = f.Folder;
            mkdir(fullfile(tc.Root, 'csrc'));
            mkdir(fullfile(tc.Root, 'toolbox', '+gjToolbox', 'private'));
        end
    end

    methods
        function p = touch(tc, relative, hoursAgo)
            %TOUCH Write a one-line file and date it HOURSAGO hours back.
            p = fullfile(tc.Root, relative);
            fid = fopen(p, 'w');
            tc.fatalAssertGreaterThan(fid, 0, sprintf('could not write %s', p));
            fprintf(fid, '/* tMexState */\n');
            fclose(fid);
            if nargin > 2
                tc.assumeTrue(usejava('jvm'), ...
                    'setting a file time needs the JVM');
                ms = java.lang.System.currentTimeMillis() - hoursAgo * 3600e3;
                tc.fatalAssertTrue(java.io.File(p).setLastModified(ms), ...
                    sprintf('could not set the time of %s', p));
            end
        end

        function p = gateway(~)
            %GATEWAY The gateway's path RELATIVE to the scratch root.
            p = fullfile('toolbox', '+gjToolbox', 'private', ['gj_stepper.' mexext]);
        end
    end

    methods (Test, TestTags = {'contract'})
        function tAMissingGatewayIsStale(tc)
            %TAMISSINGGATEWAYISSTALE [CONTRACT] Sources, no gateway -> stale.
            tc.touch(fullfile('csrc', 'a.c'));
            s = gjToolboxBuild.mexState(tc.Root);
            tc.verifyEqual(sort(string(fieldnames(s))).', sort(["Gateway", ...
                "Exists", "Sources", "Newest", "Stale", "Reason"]));
            tc.verifyEqual(s.Gateway, string(fullfile(tc.Root, tc.gateway())));
            tc.verifyFalse(s.Exists);
            tc.verifyEqual(s.Sources, 1);
            tc.verifyTrue(s.Stale);
            tc.verifyTrue(contains(s.Reason, "not built"), s.Reason);
        end

        function tAGatewayOlderThanASourceIsStale(tc)
            %TAGATEWAYOLDERTHANASOURCEISSTALE [CONTRACT] A newer header counts.
            tc.touch(fullfile('csrc', 'a.c'), 3);
            tc.touch(fullfile('csrc', 'b.h'), 1);
            tc.touch(tc.gateway(), 2);
            s = gjToolboxBuild.mexState(tc.Root);
            tc.verifyTrue(s.Exists);
            tc.verifyEqual(s.Sources, 2);
            tc.verifyEqual(s.Newest, "b.h");
            tc.verifyTrue(s.Stale);
            tc.verifyTrue(contains(s.Reason, "csrc/b.h is newer"), s.Reason);
        end

        function tAGatewayNewerThanEverySourceIsCurrent(tc)
            %TAGATEWAYNEWERTHANEVERYSOURCEISCURRENT [CONTRACT] Not stale.
            tc.touch(fullfile('csrc', 'a.c'), 3);
            tc.touch(fullfile('csrc', 'b.h'), 2);
            tc.touch(tc.gateway(), 1);
            s = gjToolboxBuild.mexState(tc.Root);
            tc.verifyTrue(s.Exists);
            tc.verifyFalse(s.Stale);
        end

        function tNoSourcesIsNothingToBuild(tc)
            %TNOSOURCESISNOTHINGTOBUILD [CONTRACT] Empty csrc/ is not stale.
            s = gjToolboxBuild.mexState(tc.Root);
            tc.verifyEqual(s.Sources, 0);
            tc.verifyEqual(s.Newest, "");
            tc.verifyFalse(s.Stale);
        end

        function tTheCompilerNameIsAStringScalar(tc)
            %TTHECOMPILERNAMEISASTRINGSCALAR [CONTRACT] Never empty, never char.
            %   Its value depends on the machine; its type does not.
            name = gjToolboxBuild.compilerName();
            tc.verifyClass(name, 'string');
            tc.verifySize(name, [1 1]);
        end
    end
end
