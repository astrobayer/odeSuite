classdef tRunner < matlab.unittest.TestCase
%TRUNNER Tests for run_gjToolbox, the single test driver.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    an identity that must hold for all inputs in a set
%     [CONTRACT]    the documented interface: shapes, identifiers, gate rules
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [PERF]        cost, in force evaluations first and seconds second
%     [REGRESSION]  frozen fixture comparison
%
%   WHY THIS CLASS NEVER CALLS RUN_GJTOOLBOX
%   Calling the runner from a class the runner is running is re-entrant, and
%   the nesting guard correctly refuses it - so every such test would assert
%   against a zeroed summary instead of against behaviour, and would pass for
%   the wrong reason. The runner therefore exposes its pure helpers through
%   run_gjToolbox('testHook', ...), and this class tests THOSE. The only thing
%   asserted about the whole is that a nested call is refused and says so.
%
%   SYNTAX
%     results = runtests('tRunner')
%     results = run_gjToolbox("Suite", "tRunner")
%
%   INPUTS
%     (none) A test class takes no arguments.
%
%   OUTPUTS
%     (none) Results are reported through the MATLAB unit-test framework.
%
%   ERRORS
%     (none) This class raises no errors of its own; it asserts that run_gjToolbox
%     raises the identifiers documented in its ERRORS section.
%
%   ALGORITHM
%     Fixtures are built in a temporary folder, so no test depends on the
%     repository being in any particular state and none can leave litter
%     behind. The manifest tests write a small tree and a manifest for it,
%     then damage the tree in one specific way per test.
%
%   EXAMPLE
%     runtests('tRunner', 'Tag', 'contract')
%
%   See also RUN_GJTOOLBOX, GJTOOLBOXSETUP.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-07-31 22:12 UTC by Claude Opus 5 (Anthropic).

    methods (TestClassSetup)
        function addPaths(tc)
            % tests/ must be on the path for run_gjToolbox to be callable by name.
            import matlab.unittest.fixtures.PathFixture
            here = fileparts(mfilename('fullpath'));
            root = fileparts(here);
            tc.applyFixture(PathFixture(here));
            tc.applyFixture(PathFixture(fullfile(root, 'toolbox')));
            tc.applyFixture(PathFixture(fullfile(root, 'tools')));
        end
    end

    methods (TestMethodTeardown)
        function clearDepth(~)
            % A test that leaves the nesting counter latched would turn every
            % later run into a no-op, which is exactly the silent
            % nothing-ran failure this project keeps guarding against.
            run_gjToolbox('testHook', 'runDepth', 'reset');
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'unit'})

        function tBaselineIsEmptyAtThisLevel(tc)
            % [UNIT] Nothing in the toolbox warns yet, so every warning is
            % news and the permitted list is empty.
            ids = run_gjToolbox('testHook', 'baselineWarnings');
            tc.verifyClass(ids, 'cell');
            tc.verifyEmpty(ids);
        end

        function tDefaultRunsEveryDeterministicTag(tc)
            % [UNIT] The gate must not silently omit a category.
            %
            % This test exists because the default DID omit two. "regression"
            % and "precision" were excluded for no reason beyond habit, and at
            % L1 that dropped fifteen points from every verdict - including
            % the byte-for-byte test that is the level's acceptance gate.
            % Naming the expected set here means the next change to it has to
            % be deliberate.
            opt = struct('Tag', string.empty(1, 0), 'Full', false);
            tags = run_gjToolbox('testHook', 'resolveTags', opt);
            tc.verifyEqual(sort(tags), sort(["unit", "property", ...
                "contract", "precision", "regression"]));
        end

        function tPerfIsTheOnlyTagOutsideTheDefault(tc)
            % [UNIT] Full adds exactly one tag, and it is the machine-dependent
            % one. If a future category is added outside the default, this
            % fails and asks why - which is the question that went unasked.
            base = run_gjToolbox('testHook', 'resolveTags', ...
                struct('Tag', string.empty(1, 0), 'Full', false));
            full = run_gjToolbox('testHook', 'resolveTags', ...
                struct('Tag', string.empty(1, 0), 'Full', true));
            tc.verifyEqual(setdiff(full, base), "perf");
            tc.verifyEmpty(setdiff(base, full));
        end

        function tExplicitTagWinsOverFull(tc)
            % [UNIT] A caller who names tags has already made the decision.
            opt = struct('Tag', "perf", 'Full', true);
            tc.verifyEqual(run_gjToolbox('testHook', 'resolveTags', opt), "perf");
        end

        function tRunDepthCountsUpAndDown(tc)
            % [UNIT] The guard is a counter, not a flag, so a legitimate
            % second level would still be released correctly.
            tc.verifyEqual(run_gjToolbox('testHook', 'runDepth', 'get'), 0);
            run_gjToolbox('testHook', 'runDepth', 'increment');
            run_gjToolbox('testHook', 'runDepth', 'increment');
            tc.verifyEqual(run_gjToolbox('testHook', 'runDepth', 'get'), 2);
            run_gjToolbox('testHook', 'runDepth', 'decrement');
            tc.verifyEqual(run_gjToolbox('testHook', 'runDepth', 'get'), 1);
        end

        function tRunDepthNeverGoesNegative(tc)
            % [UNIT] An unbalanced decrement must not make the guard useless
            % by driving the counter below zero.
            run_gjToolbox('testHook', 'runDepth', 'decrement');
            tc.verifyEqual(run_gjToolbox('testHook', 'runDepth', 'get'), 0);
        end

        function tInventoryCountsAPlainWarningBlock(tc)
            % [UNIT] The terminal form, without hyperlinks.
            text = {sprintf(['Warning: something happened\n(Type "warning ' ...
                'off gjToolbox:demo:one" to suppress this warning.)\n'])};
            inv = run_gjToolbox('testHook', 'inventoryWarnings', text);
            tc.verifyNumElements(inv, 1);
            tc.verifyEqual(inv(1).identifier, 'gjToolbox:demo:one');
            tc.verifyEqual(inv(1).count, 1);
        end

        function tInventoryDoesNotDoubleCountAHyperlinkedHint(tc)
            % [UNIT] In the desktop the suppression hint is an anchor, so the
            % literal "warning off <id>" appears TWICE per warning - once in
            % the href and once in the link text. A naive count reports 2 for
            % a warning that fired once. Markup is stripped first.
            text = {sprintf(['[Warning: something happened\n(Type "<a ' ...
                'href="matlab:warning off gjToolbox:demo:two">warning off ' ...
                'gjToolbox:demo:two</a>" to suppress this warning.)\n]\n'])};
            inv = run_gjToolbox('testHook', 'inventoryWarnings', text);
            tc.verifyNumElements(inv, 1);
            tc.verifyEqual(inv(1).identifier, 'gjToolbox:demo:two');
            tc.verifyEqual(inv(1).count, 1, ...
                'The hyperlinked hint was counted twice.');
        end

        function tInventoryReportsUnidentifiedWarnings(tc)
            % [UNIT] A warning with no identifier is still a warning; it must
            % not vanish just because there is nothing to name it by.
            text = {sprintf('[Warning: no identifier here\n]\n')};
            inv = run_gjToolbox('testHook', 'inventoryWarnings', text);
            tc.verifyNumElements(inv, 1);
            tc.verifyEqual(inv(1).identifier, '<unidentified>');
        end

        function tInventoryIsEmptyForCleanText(tc)
            % [UNIT] A harvester that always returns something is
            % indistinguishable from one that is broken.
            inv = run_gjToolbox('testHook', 'inventoryWarnings', {'all quiet'});
            tc.verifyEmpty(inv);
        end

        function tInventorySortsByCountDescending(tc)
            % [UNIT] "The same 3 warnings, 41 times" must read differently
            % from "a new identifier", so the loud ones come first.
            one = ['(Type "warning off gjToolbox:demo:one" to suppress this ' ...
                'warning.)'];
            two = ['(Type "warning off gjToolbox:demo:two" to suppress this ' ...
                'warning.)'];
            text = {sprintf('Warning: a\n%s\nWarning: b\n%s\nWarning: c\n%s\n', ...
                two, one, one)};
            inv = run_gjToolbox('testHook', 'inventoryWarnings', text);
            tc.verifyEqual(inv(1).identifier, 'gjToolbox:demo:one');
            tc.verifyEqual(inv(1).count, 2);
            tc.verifyEqual(inv(2).count, 1);
        end

        function tProjectWarningPrefixesAreRecognised(tc)
            % [UNIT] Every prefix this project uses must be recognised, and
            % this test exists because the predicate it covers was ONCE
            % written with a vectorised STRNCMP that MATLAB rejects outright.
            % The failure was invisible in the sandbox and unreachable from
            % the test class, so it survived to the first real run and cost
            % the whole round.
            for id = ["gjToolbox:budget:exceeded", "gjToolbox:runTests:badHook", ...
                      "gjToolbox:version:matlabTooOld", "gjToolboxBuild:check:failed"]
                tc.verifyTrue(run_gjToolbox('testHook', 'isProjectWarning', ...
                    char(id)), char(id));
            end
        end

        function tForeignWarningPrefixesAreLeftAlone(tc)
            % [UNIT] The runner must not touch a user's own preferences or
            % MATLAB's own identifiers. A predicate that says yes to
            % everything would pass the test above and be badly wrong.
            for id = ["MATLAB:rmpath:DirNotFound", "stats:glmfit:IterationLimit", ...
                      "gjother:thing:here", "notgjToolbox:budget:exceeded"]
                tc.verifyFalse(run_gjToolbox('testHook', 'isProjectWarning', ...
                    char(id)), char(id));
            end
        end

        function tAttemptReturnsTheValueWhenTheStepSucceeds(tc)
            % [UNIT] The guard must be transparent on the happy path.
            r = run_gjToolbox('testHook', 'attempt', @() 42, -1);
            tc.verifyEqual(r.value, 42);
            tc.verifyEmpty(r.problems);
        end

        function tAttemptSurvivesAThrowingStep(tc)
            % [UNIT] Instrumentation that throws must cost its own output and
            % nothing else: the fallback comes back and the reason is
            % recorded, so the run proceeds and the gate still turns red.
            r = run_gjToolbox('testHook', 'attempt', ...
                @() error('gjToolbox:demo:boom', 'deliberate'), -1);
            tc.verifyEqual(r.value, -1);
            tc.verifyNumElements(r.problems, 1);
            tc.verifySubstring(r.problems{1}, 'gjToolbox:demo:boom');
        end

        function tAnExplicitLabelIsUsedVerbatim(tc)
            % [UNIT] The build tasks name themselves, and the log must repeat
            % what they said rather than guess.
            tc.verifyEqual(run_gjToolbox('testHook', 'resolveLabel', ...
                "buildtool testFull"), 'buildtool testFull');
        end

        function tAnAbsentLabelIsDerivedNotLeftEmpty(tc)
            % [UNIT] One runner writing one file means the file must say who
            % asked for it, so an unlabelled call still produces a sentence.
            label = run_gjToolbox('testHook', 'resolveLabel', "");
            tc.verifyClass(label, 'char');
            tc.verifyNotEmpty(label);
        end

        function tPrintSummaryRunsOnABlankSummary(tc)
            % [UNIT] A branch that has never executed is not tested, however
            % obviously correct it looks. This drives the printer over an
            % empty run so the format strings are exercised at least once.
            summary = run_gjToolbox('testHook', 'nestedCallSummary', {});
            summary.tags = "unit";
            text = run_gjToolbox('testHook', 'printSummary', summary);
            tc.verifyClass(text, 'char');
            tc.verifySubstring(text, 'GATE');
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'property'})

        function tDigestIgnoresLineEndingStyle(tc)
            % [PROPERTY] A zip round trip through a Windows tool may rewrite
            % LF as CRLF. If the digest saw that as a change, every file in
            % the tree would be reported altered - a check that cries wolf,
            % which is worse than no check at all.
            folder = tc.tempFolder();
            unixFile = fullfile(folder, 'unix.txt');
            dosFile  = fullfile(folder, 'dos.txt');
            tc.writeBytes(unixFile, sprintf('alpha\nbeta\ngamma\n'));
            tc.writeBytes(dosFile,  sprintf('alpha\r\nbeta\r\ngamma\r\n'));

            a = run_gjToolbox('testHook', 'fileDigest', unixFile);
            b = run_gjToolbox('testHook', 'fileDigest', dosFile);
            tc.verifyEqual(b.lines, a.lines);
            tc.verifyEqual(b.s1, a.s1);
            tc.verifyEqual(b.s2, a.s2);
        end

        function tDigestSeesReordering(tc)
            % [PROPERTY] A plain sum is blind to a transposition; the
            % descending weight is what makes reordering visible. Both files
            % hold the same bytes in a different order.
            folder = tc.tempFolder();
            f1 = fullfile(folder, 'ab.txt');
            f2 = fullfile(folder, 'ba.txt');
            tc.writeBytes(f1, sprintf('ab\n'));
            tc.writeBytes(f2, sprintf('ba\n'));

            a = run_gjToolbox('testHook', 'fileDigest', f1);
            b = run_gjToolbox('testHook', 'fileDigest', f2);
            tc.verifyEqual(b.s1, a.s1, ...
                'The unweighted sum is expected to be blind to order.');
            tc.verifyNotEqual(b.s2, a.s2, ...
                'The weighted sum must see a transposition.');
        end

        function tDigestOfAMissingFileIsMarked(tc)
            % [PROPERTY] An unreadable file yields -1 everywhere rather than
            % a zero that could be mistaken for an empty file.
            d = run_gjToolbox('testHook', 'fileDigest', ...
                fullfile(tc.tempFolder(), 'not_here.txt'));
            tc.verifyEqual(d.lines, -1);
            tc.verifyEqual(d.s1, -1);
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'contract'})

        function tUnknownHookNameIsRejected(tc)
            % [CONTRACT] The documented identifier fires and the message
            % lists what is available.
            tc.verifyError(@() run_gjToolbox('testHook', 'noSuchHelper'), ...
                'gjToolbox:runTests:badHook');
        end

        function tUnknownDepthActionIsRejected(tc)
            % [CONTRACT] A typo in the guard must be loud, not silent.
            tc.verifyError(@() run_gjToolbox('testHook', 'runDepth', 'wobble'), ...
                'gjToolbox:runTests:badDepthAction');
        end

        function tUnexpectedWarningsRejectsANonInventory(tc)
            % [CONTRACT] The gate helper refuses input it cannot interpret
            % rather than quietly reporting "nothing unexpected".
            tc.verifyError(@() run_gjToolbox('testHook', 'unexpectedWarnings', ...
                struct('count', 3)), 'gjToolbox:runTests:badInventory');
        end

        function tUnexpectedWarningsFiltersTheBaseline(tc)
            % [CONTRACT] With an empty baseline every identifier is
            % unexpected, which is the intended state at level L0.
            inv = struct('identifier', {'gjToolbox:a:b', 'gjToolbox:c:d'}, ...
                'count', {1, 2});
            ids = run_gjToolbox('testHook', 'unexpectedWarnings', inv);
            tc.verifyEqual(sort(ids), {'gjToolbox:a:b', 'gjToolbox:c:d'});
        end

        function tEmptyInventoryHasNothingUnexpected(tc)
            % [CONTRACT] The empty case must not be an error.
            ids = run_gjToolbox('testHook', 'unexpectedWarnings', ...
                struct('identifier', {}, 'count', {}));
            tc.verifyEmpty(ids);
        end

        function tNestedSummaryIsShapedLikeARunAndIsNotGreen(tc)
            % [CONTRACT] A nested call did no work. It must be indexable
            % without a special case AND impossible to read as a pass.
            summary = run_gjToolbox('testHook', 'nestedCallSummary', ...
                {'/x/tAlpha.m', '/x/tBeta.m'});
            tc.verifyTrue(summary.nested);
            tc.verifyFalse(summary.green);
            tc.verifyEqual(summary.passed, 0);
            tc.verifyEqual({summary.suite.name}, {'tAlpha', 'tBeta'});
            tc.verifyFalse(any([summary.suite.loaded]));
        end

        function tDiscoverySkipsAFileThatIsNotAClass(tc)
            % [CONTRACT] A fixture left behind by a crashed earlier run
            % matches the glob. It must be REPORTED, not run and not silently
            % dropped, or it reappears as a mysterious load error.
            folder = tc.tempFolder();
            tc.writeBytes(fullfile(folder, 'tRealClass.m'), ...
                sprintf('classdef tRealClass < handle\nend\n'));
            tc.writeBytes(fullfile(folder, 'tLeftover.m'), ...
                sprintf('function tLeftover()\nend\n'));

            found = run_gjToolbox('testHook', 'discoverSuites', folder, "");
            tc.verifyNumElements(found.files, 1);
            tc.verifySubstring(found.files{1}, 'tRealClass');
            tc.verifyNumElements(found.skipped, 1);
            tc.verifySubstring(found.skipped{1}, 'tLeftover');
        end

        function tDiscoveryToleratesALicenceHeader(tc)
            % [CONTRACT] The judgement is on the first CODE line, so a class
            % that opens with a comment block is still a class.
            folder = tc.tempFolder();
            tc.writeBytes(fullfile(folder, 'tHeaded.m'), ...
                sprintf('%% a header\n\nclassdef tHeaded < handle\nend\n'));
            found = run_gjToolbox('testHook', 'discoverSuites', folder, "");
            tc.verifyNumElements(found.files, 1);
        end

        function tDiscoveryRejectsAnUnknownSuiteName(tc)
            % [CONTRACT] The documented identifier fires and the message says
            % what does exist, so the user is not left guessing.
            folder = tc.tempFolder();
            tc.writeBytes(fullfile(folder, 'tOnly.m'), ...
                sprintf('classdef tOnly < handle\nend\n'));
            tc.verifyError(@() run_gjToolbox('testHook', 'discoverSuites', ...
                folder, "tMissing"), 'gjToolbox:runTests:noSuchSuite');
        end

        function tManifestVerifierRejectsANonFolder(tc)
            % [CONTRACT] A caller bug is an error, not a false negative.
            tc.verifyError(@() run_gjToolbox('testHook', 'verifyManifest', ...
                fullfile(tc.tempFolder(), 'nope')), 'gjToolbox:runTests:badManifest');
        end

        function tMissingManifestIsNotOk(tc)
            % [CONTRACT] Every zip carries a manifest, so its absence means
            % the transfer did not arrive complete.
            report = run_gjToolbox('testHook', 'verifyManifest', tc.tempFolder());
            tc.verifyFalse(report.ok);
            tc.verifyEmpty(report.path);
            tc.verifyNotEmpty(report.findings);
        end

        function tIntactTreeVerifies(tc)
            % [CONTRACT] The positive case, so a verifier that always fails
            % cannot masquerade as a strict one.
            folder = tc.buildManifestFixture();
            report = run_gjToolbox('testHook', 'verifyManifest', folder);
            tc.verifyTrue(report.ok, strjoin(report.findings, ' | '));
            tc.verifyEqual(report.checked, 2);
        end

        function tMissingFileIsReported(tc)
            % [CONTRACT] This is the transfer-loss failure mode itself: a
            % file that never arrived must be named in one plain sentence.
            folder = tc.buildManifestFixture();
            delete(fullfile(folder, 'toolbox', 'alpha.m'));
            report = run_gjToolbox('testHook', 'verifyManifest', folder);
            tc.verifyFalse(report.ok);
            tc.verifySubstring(strjoin(report.findings, ' '), 'alpha.m');
        end

        function tTruncatedFileIsReported(tc)
            % [CONTRACT] A half-transferred file has the wrong line count.
            folder = tc.buildManifestFixture();
            tc.writeBytes(fullfile(folder, 'toolbox', 'alpha.m'), ...
                sprintf('one\n'));
            report = run_gjToolbox('testHook', 'verifyManifest', folder);
            tc.verifyFalse(report.ok);
            tc.verifySubstring(strjoin(report.findings, ' '), 'truncated');
        end

        function tAlteredContentIsReported(tc)
            % [CONTRACT] Right line count, wrong bytes: the case a line-count
            % check alone would pass. This is what the checksum is for.
            folder = tc.buildManifestFixture();
            tc.writeBytes(fullfile(folder, 'toolbox', 'alpha.m'), ...
                sprintf('one\ntwo\nXXX\n'));
            report = run_gjToolbox('testHook', 'verifyManifest', folder);
            tc.verifyFalse(report.ok);
            tc.verifySubstring(strjoin(report.findings, ' '), 'wrong content');
        end

        function tEmptyManifestIsNotAVerifiedTree(tc)
            % [CONTRACT] A manifest that lists nothing is an empty check
            % reporting success, so it is refused on the structural reason.
            folder = tc.tempFolder();
            mkdir(fullfile(folder, 'docs_src'));
            tc.writeBytes(fullfile(folder, 'docs_src', 'MANIFEST.txt'), ...
                sprintf('# only a comment\n'));
            report = run_gjToolbox('testHook', 'verifyManifest', folder);
            tc.verifyFalse(report.ok);
        end
    end

    % =====================================================================
    methods (Access = private)

        function folder = tempFolder(tc)
            % A fresh temporary folder, removed when the test ends.
            import matlab.unittest.fixtures.TemporaryFolderFixture
            f = tc.applyFixture(TemporaryFolderFixture);
            folder = f.Folder;
        end

        function writeBytes(tc, file, text)
            % Write TEXT verbatim, with no line-ending translation, so that
            % the CRLF fixture really contains CRLF on every platform.
            fid = fopen(file, 'w');
            tc.assertGreaterThan(fid, 0, 'Could not create the fixture file.');
            fwrite(fid, unicode2native(text, 'UTF-8'), 'uint8');
            fclose(fid);
        end

        function folder = buildManifestFixture(tc)
            % A miniature repository with a matching manifest: two files
            % whose digests are computed the same way the verifier will.
            folder = tc.tempFolder();
            mkdir(fullfile(folder, 'docs_src'));
            mkdir(fullfile(folder, 'toolbox'));
            files = {'toolbox/alpha.m', 'toolbox/beta.m'};
            bodies = {sprintf('one\ntwo\nthree\n'), sprintf('only one line\n')};
            lines = strings(1, numel(files));
            for k = 1:numel(files)
                full = fullfile(folder, strrep(files{k}, '/', filesep));
                tc.writeBytes(full, bodies{k});
                d = run_gjToolbox('testHook', 'fileDigest', full);
                lines(k) = sprintf('%s  %05d-%010d  %d  %s', ...
                    repmat('0', 1, 12), d.s1, d.s2, d.lines, files{k});
            end
            body = char(strjoin(["# fixture manifest", lines], newline));
            tc.writeBytes(fullfile(folder, 'docs_src', 'MANIFEST.txt'), ...
                [body newline]);
        end
    end
end
