classdef tVersionInfo < matlab.unittest.TestCase
%TVERSIONINFO Tests for gjToolbox.versionInfo.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    a mathematical identity that must hold for all inputs
%     [CONTRACT]    the documented interface: shapes, identifiers, counts
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [PERF]        cost, in force evaluations first and seconds second
%     [REGRESSION]  frozen fixture comparison
%
%   The last [CONTRACT] test is the mechanism that prevents the v1.8
%   provenance drift: it greps the whole repository for semantic-version
%   literals outside gjToolbox.versionInfo.m and fails if it finds one.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-07-31 21:05 UTC by Claude Opus 5 (Anthropic).

    methods (TestClassSetup)
        function addRepoToPath(tc)
            % Put toolbox/ and tools/ on the path for this class only.
            root = fileparts(fileparts(mfilename('fullpath')));
            tc.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                {fullfile(root, 'toolbox'), fullfile(root, 'tools')}));
        end
    end

    methods (Test, TestTags = {'unit'})

        function tStructHasEveryDocumentedField(tc)
            % [UNIT] Every field named in the help text exists, with its type.
            v = gjToolbox.versionInfo();
            tc.verifyClass(v, 'struct');
            tc.verifyTrue(isscalar(v));

            tc.verifyClass(v.Name, 'string');
            tc.verifyClass(v.Version, 'string');
            tc.verifyClass(v.ReleaseDate, 'datetime');
            tc.verifyClass(v.BuildDate, 'datetime');
            tc.verifyClass(v.GeneratedBy, 'string');
            tc.verifyClass(v.MatlabMin, 'string');
            tc.verifyClass(v.Uuid, 'string');
            tc.verifyClass(v.Dependencies, 'struct');

            tc.verifyEqual(v.ReleaseDate.TimeZone, 'UTC');
            tc.verifyEqual(v.BuildDate.TimeZone, 'UTC');
            tc.verifyGreaterThan(strlength(v.Name), 0);
        end

        function tVersionIsSemantic(tc)
            % [UNIT] The version is a three-part semantic version.
            tc.verifyMatches(gjToolbox.versionInfo().Version, '^\d+\.\d+\.\d+$');
        end

        function tUuidIsWellFormed(tc)
            % [UNIT] The UUID is canonical 8-4-4-4-12 lowercase hex.
            tc.verifyMatches(gjToolbox.versionInfo().Uuid, ...
                '^[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}$');
        end

        function tStringFormMatchesStruct(tc)
            % [UNIT] The "string" form is composed from the struct fields.
            v = gjToolbox.versionInfo();
            expected = string(sprintf("%s %s (%s)", v.Name, v.Version, ...
                string(v.ReleaseDate, "uuuu-MM-dd")));
            tc.verifyEqual(gjToolbox.versionInfo("string"), expected);
        end

        function tDefaultModeIsStruct(tc)
            % [UNIT] Calling with no argument equals calling with "struct".
            tc.verifyEqual(gjToolbox.versionInfo(), gjToolbox.versionInfo("struct"));
        end

        function tBuildDateIsNaTInDevTree(tc)
            % [UNIT] Without a build stamp the build date is NaT, not a guess.
            root  = fileparts(fileparts(mfilename('fullpath')));
            stamp = fullfile(root, 'toolbox', '+gjToolbox', 'buildstamp.txt');
            v = gjToolbox.versionInfo();
            if isfile(stamp)
                tc.verifyFalse(isnat(v.BuildDate));
            else
                tc.verifyTrue(isnat(v.BuildDate));
            end
        end

        function tDependenciesListsOnlyParallel(tc)
            % [UNIT] Parallel is the only optional dependency; no Symbolic.
            d = gjToolbox.versionInfo().Dependencies;
            tc.verifyEqual(string(fieldnames(d)), "ParallelToolbox");
            tc.verifyClass(d.ParallelToolbox, 'logical');
        end

        function tCheckPassesOnASupportedRelease(tc)
            % [UNIT] "check" returns true when MATLAB is new enough.
            tc.verifyTrue(gjToolbox.versionInfo("check"));
        end

        function tCachingReturnsIdenticalStructs(tc)
            % [UNIT] The persistent cache does not mutate the metadata.
            tc.verifyEqual(gjToolbox.versionInfo(), gjToolbox.versionInfo());
        end

    end

    methods (Test, TestTags = {'contract'})

        function tUnknownModeErrors(tc)
            % [CONTRACT] An unsupported mode is rejected by the arguments block.
            tc.verifyError(@() gjToolbox.versionInfo("banner"), ...
                'MATLAB:validators:mustBeMember');
        end

        function tNoHardCodedVersionLiteralsInRepository(tc)
            % [CONTRACT] The version literal lives in versionInfo.m and
            % else. This is the anti-drift mechanism of design decision D-10.
            findings = gjToolboxBuild.scanHardcodedVersions();
            if height(findings) > 0
                disp(findings);
            end
            tc.verifyEmpty(findings, ...
                ['Semantic-version literals found outside gjToolbox.versionInfo.m. ' ...
                 'Call gjToolbox.versionInfo() instead, or mark a ' ...
                 'generated line with ' ...
                 'the opt-out comment marker.']);
        end

        function tPlantedVersionLiteralIsDetected(tc)
            % [CONTRACT] The scan is live, not vacuously passing: a planted
            % literal must be found. The literal is COMPOSED at run time
            % rather than written out verbatim, so that this test file itself
            % stays clean and the scan above needs no exception for it.
            literal = sprintf('%d.%d.%d', 9, 9, 9);
            file = tc.writeFixture('tPlantedVersionFixture', ...
                ['% v = ' literal]);
            closer = onCleanup(@() delete(file));                %#ok<NASGU>

            findings = gjToolboxBuild.scanHardcodedVersions();
            tc.verifyTrue(any(contains(findings.File, ...
                'tPlantedVersionFixture.m')), ...
                'A planted version literal was not detected.');
        end

        function tOptOutMarkerSuppressesAFinding(tc)
            % [CONTRACT] The documented opt-out marker works, so a generated
            % fixture may carry a literal without failing the build. The
            % marker is assembled from pieces for the same reason as above:
            % a verbatim marker in this file would exempt this file.
            literal = sprintf('%d.%d.%d', 9, 9, 9);
            marker  = ['version-literal' '-ok'];
            file = tc.writeFixture('tPlantedMarkedFixture', ...
                ['% v = ' literal '  % ' marker]);
            closer = onCleanup(@() delete(file));                %#ok<NASGU>

            findings = gjToolboxBuild.scanHardcodedVersions();
            tc.verifyFalse(any(contains(findings.File, ...
                'tPlantedMarkedFixture.m')), ...
                'The opt-out marker did not suppress the finding.');
        end

        function tEveryDocumentedErrorIdentifierExists(tc)
            % [CONTRACT] Each identifier in the ERRORS help section is thrown
            % in the code, and each thrown identifier is documented.
            file  = string(which('gjToolbox.versionInfo'));
            lines = readlines(file);
            [~, ~, block] = gjToolboxBuild.helpBlock(file);

            pat = 'gjToolbox.versionInfo:[a-zA-Z]\w*';
            documented = unique(string(regexp(strjoin(block, newline), ...
                pat, 'match')));
            isComment = startsWith(strtrim(lines), "%");
            thrown = unique(string(regexp( ...
                strjoin(lines(~isComment), newline), pat, 'match')));

            tc.verifyEqual(sort(documented(:)), sort(thrown(:)), ...
                'Every thrown identifier must be documented and vice versa.');
        end

    end

    methods (Access = private)
        function file = writeFixture(tc, name, bodyLine)
            % Write a one-off .m fixture into tests/ and return its path.
            % Used by the scanner contract tests above; the caller removes it
            % with ONCLEANUP so that a failing assertion leaves no litter.
            root = fileparts(fileparts(mfilename('fullpath')));
            file = fullfile(root, 'tests', [name '.m']);
            fid  = fopen(file, 'w');
            tc.assertGreaterThan(fid, 0, ...
                'Could not create the scanner fixture file.');
            fprintf(fid, 'function %s()\n', name);
            fprintf(fid, '%s\n', bodyLine);
            fprintf(fid, 'end\n');
            fclose(fid);
        end
    end
end
