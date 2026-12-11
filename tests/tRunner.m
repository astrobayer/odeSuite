classdef tRunner < matlab.unittest.TestCase
%TRUNNER Tests for runTest_odeSuite, the single test driver.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    an identity that must hold for all inputs in a set
%     [CONTRACT]    the documented interface: shapes, identifiers, gate rules
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [COST]        a deterministic cost law: force evaluations, memory (D-328)
%     [SPEED]       cost in seconds, against a baseline on the same machine
%     [REGRESSION]  frozen fixture comparison
%
%   WHY THIS CLASS NEVER CALLS RUNTEST_ODESUITE
%   Calling the runner from a class the runner is running is re-entrant, and
%   the nesting guard correctly refuses it - so every such test would assert
%   against a zeroed summary instead of against behaviour, and would pass for
%   the wrong reason. The runner therefore exposes its pure helpers through
%   runTest_odeSuite('testHook', ...), and this class tests THOSE. The only thing
%   asserted about the whole is that a nested call is refused and says so.
%
%   SYNTAX
%     results = runtests('tRunner')
%     results = runTest_odeSuite("Suite", "tRunner")
%
%   INPUTS
%     (none) A test class takes no arguments.
%
%   OUTPUTS
%     (none) Results are reported through the MATLAB unit-test framework.
%
%   ERRORS
%     (none) This class raises no errors of its own; it asserts that runTest_odeSuite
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
%   See also RUNTEST_ODESUITE, SETUP_ODESUITE.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-07-31 22:12 UTC by Claude Opus 5 (Anthropic).
%   Revised 2026-12-11 14:20 UTC by Claude Fable 5.2 (Anthropic): the tier
%   argument, Exit and the two root entry points (D-329).

    methods (TestClassSetup)
        function addPaths(tc)
            % The repository root must be on the path for runTest_odeSuite
            % to be callable by name: the runner lives there since D-329.
            import matlab.unittest.fixtures.PathFixture
            here = fileparts(mfilename('fullpath'));
            root = fileparts(here);
            tc.applyFixture(PathFixture(root));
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
            runTest_odeSuite('testHook', 'runDepth', 'reset');
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'unit'})

        function tBaselineIsEmptyAtThisLevel(tc)
            % [UNIT] Nothing in the toolbox warns yet, so every warning is
            % news and the permitted list is empty.
            ids = runTest_odeSuite('testHook', 'baselineWarnings');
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
            %
            % AND IT OMITTED A THIRD, "reference", which is in the list below
            % because the same thing happened again: a class carrying the
            % external coefficient oracle was written, ran green by hand, and
            % contributed nothing to the gate. THE LIST IS A TRIPWIRE, NOT A
            % SECOND AUTHORITY - iKnownTags owns the tags, and the test
            % immediately below ties this literal to it - but a tripwire is
            % the point: the set the gate judges should not be able to change
            % without someone editing a line that says so (decision D-212).
            opt = struct('Tag', string.empty(1, 0), 'Tier', "fast");
            tags = runTest_odeSuite('testHook', 'resolveTags', opt);
            tc.verifyEqual(sort(tags), sort(["unit", "property", ...
                "contract", "precision", "regression", "reference", ...
                "external", "cost"]));
        end

        function tPerfIsTheOnlyTagOutsideTheDefault(tc)
            % [UNIT] "deep" adds exactly one tag, and it is the machine-dependent
            % one. If a future category is added outside the default, this
            % fails and asks why - which is the question that went unasked.
            base = runTest_odeSuite('testHook', 'resolveTags', ...
                struct('Tag', string.empty(1, 0), 'Tier', "fast"));
            full = runTest_odeSuite('testHook', 'resolveTags', ...
                struct('Tag', string.empty(1, 0), 'Tier', "deep"));
            tc.verifyEqual(setdiff(full, base), "speed");
            tc.verifyEmpty(setdiff(base, full));
        end

        function tBothTiersAreBuiltFromTheRegistry(tc)
            % [UNIT] The literal above is a tripwire; THIS is the tie that
            % stops it becoming a second authority. Both tiers must be exactly
            % what iKnownTags says they are, so a tag added to the registry
            % reaches the gate without anyone remembering to edit a list, and
            % a tag removed from it leaves.
            reg = runTest_odeSuite('testHook', 'knownTags');
            base = runTest_odeSuite('testHook', 'resolveTags', ...
                struct('Tag', string.empty(1, 0), 'Tier', "fast"));
            full = runTest_odeSuite('testHook', 'resolveTags', ...
                struct('Tag', string.empty(1, 0), 'Tier', "deep"));
            tc.verifyEqual(sort(full), sort(reg.Tag(:).'), ...
                'the deep tier is every registered tag');
            tc.verifyEqual(sort(base), sort(reg.Tag(~reg.FullOnly).'), ...
                'the default is every registered deterministic tag');
        end

        function tTheRegistrySaysWhyEachTagExists(tc)
            % [UNIT] A registry of bare names would not survive contact with
            % the next person deciding where a new test belongs. Every row
            % carries the sentence that answers that, and an empty one is the
            % row that will be guessed at.
            reg = runTest_odeSuite('testHook', 'knownTags');
            tc.verifyGreaterThan(height(reg), 0);
            tc.verifyTrue(all(strlength(reg.Why) > 0), ...
                'every registered tag says what it is for');
            tc.verifyEqual(numel(unique(reg.Tag)), height(reg), ...
                'and no tag is registered twice');
        end

        function tExplicitTagWinsOverTheTier(tc)
            % [UNIT] A caller who names tags has already made the decision.
            opt = struct('Tag', "speed", 'Tier', "deep");
            tc.verifyEqual(runTest_odeSuite('testHook', 'resolveTags', opt), "speed");
        end

        function tTheTierIsPositionalAndDefaultsToFast(tc)
            % [UNIT] D-329: runTest_odeSuite(tier). No argument is "fast";
            % the tier may be char or string; the options follow it.
            opt = runTest_odeSuite('testHook', 'parseOptions');
            tc.verifyEqual(opt.Tier, "fast");
            opt = runTest_odeSuite('testHook', 'parseOptions', 'deep');
            tc.verifyEqual(opt.Tier, "deep");
            opt = runTest_odeSuite('testHook', 'parseOptions', "deep", ...
                "Strict", true, "Suite", "tRat");
            tc.verifyEqual(opt.Tier, "deep");
            tc.verifyTrue(opt.Strict);
            tc.verifyEqual(opt.Suite, "tRat");
            tc.verifyFalse(opt.Exit, 'Exit defaults to false');
        end

        function tPairsWithoutATierAreNotTakenForOne(tc)
            % [UNIT] The call every class header documents,
            % runTest_odeSuite("Suite", "tRat"), has no tier and must not
            % have its first name read as one.
            opt = runTest_odeSuite('testHook', 'parseOptions', ...
                "Suite", "tRat");
            tc.verifyEqual(opt.Tier, "fast");
            tc.verifyEqual(opt.Suite, "tRat");
        end

        function tTheTierSelectsTheTags(tc)
            % [UNIT] The parsed tier is what IRESOLVETAGS reads: the two
            % helpers are joined here, as the runner joins them.
            fast = runTest_odeSuite('testHook', 'resolveTags', ...
                runTest_odeSuite('testHook', 'parseOptions', "fast"));
            deep = runTest_odeSuite('testHook', 'resolveTags', ...
                runTest_odeSuite('testHook', 'parseOptions', "deep"));
            tc.verifyEqual(setdiff(deep, fast), "speed");
        end

        function tExitCodeIsZeroOnlyForAGreenGate(tc)
            % [UNIT] Exit = true ends MATLAB with this status, so a batch
            % caller sees a red gate. A summary without a verdict is red.
            tc.verifyEqual(runTest_odeSuite('testHook', 'exitCode', ...
                struct('green', true)), 0);
            tc.verifyEqual(runTest_odeSuite('testHook', 'exitCode', ...
                struct('green', false)), 1);
            tc.verifyEqual(runTest_odeSuite('testHook', 'exitCode', ...
                struct()), 1);
        end

        function tRunDepthCountsUpAndDown(tc)
            % [UNIT] The guard is a counter, not a flag, so a legitimate
            % second level would still be released correctly.
            tc.verifyEqual(runTest_odeSuite('testHook', 'runDepth', 'get'), 0);
            runTest_odeSuite('testHook', 'runDepth', 'increment');
            runTest_odeSuite('testHook', 'runDepth', 'increment');
            tc.verifyEqual(runTest_odeSuite('testHook', 'runDepth', 'get'), 2);
            runTest_odeSuite('testHook', 'runDepth', 'decrement');
            tc.verifyEqual(runTest_odeSuite('testHook', 'runDepth', 'get'), 1);
        end

        function tRunDepthNeverGoesNegative(tc)
            % [UNIT] An unbalanced decrement must not make the guard useless
            % by driving the counter below zero.
            runTest_odeSuite('testHook', 'runDepth', 'decrement');
            tc.verifyEqual(runTest_odeSuite('testHook', 'runDepth', 'get'), 0);
        end

        function tInventoryCountsAPlainWarningBlock(tc)
            % [UNIT] The terminal form, without hyperlinks.
            text = {sprintf(['Warning: something happened\n(Type "warning ' ...
                'off gjToolbox:demo:one" to suppress this warning.)\n'])};
            inv = runTest_odeSuite('testHook', 'inventoryWarnings', text);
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
            inv = runTest_odeSuite('testHook', 'inventoryWarnings', text);
            tc.verifyNumElements(inv, 1);
            tc.verifyEqual(inv(1).identifier, 'gjToolbox:demo:two');
            tc.verifyEqual(inv(1).count, 1, ...
                'The hyperlinked hint was counted twice.');
        end

        function tInventoryReportsUnidentifiedWarnings(tc)
            % [UNIT] A warning with no identifier is still a warning; it must
            % not vanish just because there is nothing to name it by.
            text = {sprintf('[Warning: no identifier here\n]\n')};
            inv = runTest_odeSuite('testHook', 'inventoryWarnings', text);
            tc.verifyNumElements(inv, 1);
            tc.verifyEqual(inv(1).identifier, '<unidentified>');
        end

        function tInventoryIsEmptyForCleanText(tc)
            % [UNIT] A harvester that always returns something is
            % indistinguishable from one that is broken.
            inv = runTest_odeSuite('testHook', 'inventoryWarnings', {'all quiet'});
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
            inv = runTest_odeSuite('testHook', 'inventoryWarnings', text);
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
                tc.verifyTrue(runTest_odeSuite('testHook', 'isProjectWarning', ...
                    char(id)), char(id));
            end
        end

        function tForeignWarningPrefixesAreLeftAlone(tc)
            % [UNIT] The runner must not touch a user's own preferences or
            % MATLAB's own identifiers. A predicate that says yes to
            % everything would pass the test above and be badly wrong.
            for id = ["MATLAB:rmpath:DirNotFound", "stats:glmfit:IterationLimit", ...
                      "gjother:thing:here", "notgjToolbox:budget:exceeded"]
                tc.verifyFalse(runTest_odeSuite('testHook', 'isProjectWarning', ...
                    char(id)), char(id));
            end
        end

        function tAttemptReturnsTheValueWhenTheStepSucceeds(tc)
            % [UNIT] The guard must be transparent on the happy path.
            r = runTest_odeSuite('testHook', 'attempt', @() 42, -1);
            tc.verifyEqual(r.value, 42);
            tc.verifyEmpty(r.problems);
        end

        function tAttemptSurvivesAThrowingStep(tc)
            % [UNIT] Instrumentation that throws must cost its own output and
            % nothing else: the fallback comes back and the reason is
            % recorded, so the run proceeds and the gate still turns red.
            r = runTest_odeSuite('testHook', 'attempt', ...
                @() error('gjToolbox:demo:boom', 'deliberate'), -1);
            tc.verifyEqual(r.value, -1);
            tc.verifyNumElements(r.problems, 1);
            tc.verifySubstring(r.problems{1}, 'gjToolbox:demo:boom');
        end

        function tAnExplicitLabelIsUsedVerbatim(tc)
            % [UNIT] The build tasks name themselves, and the log must repeat
            % what they said rather than guess.
            tc.verifyEqual(runTest_odeSuite('testHook', 'resolveLabel', ...
                "buildtool testDeep"), 'buildtool testDeep');
        end

        function tAnAbsentLabelIsDerivedNotLeftEmpty(tc)
            % [UNIT] One runner writing one file means the file must say who
            % asked for it, so an unlabelled call still produces a sentence.
            label = runTest_odeSuite('testHook', 'resolveLabel', "");
            tc.verifyClass(label, 'char');
            tc.verifyNotEmpty(label);
        end

        function tPrintSummaryRunsOnABlankSummary(tc)
            % [UNIT] A branch that has never executed is not tested, however
            % obviously correct it looks. This drives the printer over an
            % empty run so the format strings are exercised at least once.
            summary = runTest_odeSuite('testHook', 'nestedCallSummary', {});
            summary.tags = "unit";
            text = runTest_odeSuite('testHook', 'printSummary', summary);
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

            a = runTest_odeSuite('testHook', 'fileDigest', unixFile);
            b = runTest_odeSuite('testHook', 'fileDigest', dosFile);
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

            a = runTest_odeSuite('testHook', 'fileDigest', f1);
            b = runTest_odeSuite('testHook', 'fileDigest', f2);
            tc.verifyEqual(b.s1, a.s1, ...
                'The unweighted sum is expected to be blind to order.');
            tc.verifyNotEqual(b.s2, a.s2, ...
                'The weighted sum must see a transposition.');
        end

        function tDigestOfAMissingFileIsMarked(tc)
            % [PROPERTY] An unreadable file yields -1 everywhere rather than
            % a zero that could be mistaken for an empty file.
            d = runTest_odeSuite('testHook', 'fileDigest', ...
                fullfile(tc.tempFolder(), 'not_here.txt'));
            tc.verifyEqual(d.lines, -1);
            tc.verifyEqual(d.s1, -1);
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'contract'})

        function tEveryTagTheTreeUsesIsOneTheGateSelects(tc)
            % [CONTRACT] THE GUARD THAT WAS MISSING BOTH TIMES. A test point
            % whose tag no tier names is not skipped and not reported: it is
            % never selected, and the run prints GREEN over it. That has now
            % happened twice, and both times the evidence was a test that
            % passed by hand and contributed nothing.
            %
            % This runs over the REAL tests folder, because that is the tree
            % whose tags matter, and it is the one check that fails the moment
            % somebody invents a tag.
            here = fileparts(mfilename('fullpath'));
            d = dir(fullfile(here, 't*.m'));
            files = fullfile({d.folder}, {d.name});
            tags = runTest_odeSuite('testHook', 'resolveTags', ...
                struct('Tag', string.empty(1, 0), 'Tier', "deep"));
            audit = runTest_odeSuite('testHook', 'scanTags', files, tags);
            tc.verifyEmpty(audit.failed, 'every class had to be readable');
            if ~audit.ok
                tc.verifyTrue(false, sprintf( ...
                    'unregistered tag(s): %s', strjoin(compose('%s in %s', ...
                    audit.unknown.Tag, audit.unknown.Class).', '; ')));
            end
            tc.verifyTrue(audit.ok, 'no tag outside iKnownTags');
            % AND DEEP REALLY IS EVERYTHING, which is the claim that makes
            % "deep is the complete verdict" true rather than customary.
            tc.verifyEqual(audit.excluded, 0, ...
                'the deep tier leaves nothing behind');
        end

        function tAnUnknownTierIsRefused(tc)
            % [CONTRACT] The tier is a closed set, and the names that tiers
            % had before D-329 are not in it.
            for bad = {"speed", "full", "Fast", 42}
                tc.verifyError(@() runTest_odeSuite('testHook', ...
                    'parseOptions', bad{1}), 'gjToolbox:runTests:badTier');
            end
        end

        function tFullIsNoLongerAnOption(tc)
            % [CONTRACT] D-329 removed "Full" without an alias: the deep
            % tier is asked for by name, and the old spelling is an error,
            % not a silently ignored pair.
            tc.verifyError(@() runTest_odeSuite('testHook', ...
                'parseOptions', "Full", true), ?MException);
        end

        function tTheTwoEntryPointsAreInTheRootAndNowhereElse(tc)
            % [CONTRACT] One setup and one test entry point, named after the
            % repository, in its root (docs/DATA_POOL.md section 5). The
            % names they replaced are gone, so nothing can call a stale copy.
            root = fileparts(fileparts(mfilename('fullpath')));
            tc.verifyTrue(isfile(fullfile(root, 'setup_odeSuite.m')));
            tc.verifyTrue(isfile(fullfile(root, 'runTest_odeSuite.m')));
            old = ["gjToolbox" + "Setup.m", "run_" + "gjToolbox.m"];
            for name = old
                hits = dir(fullfile(root, '**', char(name)));
                tc.verifyEmpty(hits, sprintf('%s is still in the tree', name));
            end
            tc.verifyEqual(numel(dir(fullfile(root, 'setup_*.m'))), 1);
            tc.verifyEqual(numel(dir(fullfile(root, 'runTest_*.m'))), 1);
        end

        function tAnUnregisteredTagIsNotGreen(tc)
            % [CONTRACT] The instrument fires. Written as a real class in a
            % temporary folder rather than a stubbed table, because what is
            % being tested is that the TAG SURVIVES THE FRAMEWORK - the audit
            % reads tags from the built suite, so a check that never built one
            % would be testing the wrong thing.
            import matlab.unittest.fixtures.TemporaryFolderFixture
            f = tc.applyFixture(TemporaryFolderFixture);
            file = fullfile(f.Folder, 'tInventedTag.m');
            fid = fopen(file, 'w');
            tc.assertNotEqual(fid, -1);
            fprintf(fid, '%s\n', ...
                'classdef tInventedTag < matlab.unittest.TestCase', ...
                '    methods (Test, TestTags = {''smoke''})', ...
                '        function tOne(tc), tc.verifyTrue(true); end', ...
                '        function tTwo(tc), tc.verifyTrue(true); end', ...
                '    end', ...
                'end');
            fclose(fid);
            tags = runTest_odeSuite('testHook', 'resolveTags', ...
                struct('Tag', string.empty(1, 0), 'Tier', "deep"));
            audit = runTest_odeSuite('testHook', 'scanTags', {file}, tags);
            tc.verifyFalse(audit.ok, 'an unregistered tag is not green');
            tc.verifyEqual(audit.unknown.Tag, "smoke", 'and it is named');
            tc.verifyEqual(audit.unknown.Class, "tInventedTag", ...
                'and so is the class carrying it');
            tc.verifyEqual(audit.unknown.Points, 2, ...
                'and how many points would have been lost');
        end

        function tADeliberateExclusionIsReportedNotJudged(tc)
            % [CONTRACT] The other half, and the one a reader needs in order
            % to reconcile a predicted count: leaving "speed" out of the
            % default tier is a decision, not a defect, so it must be COUNTED
            % and REPORTED while the gate stays green.
            here = fileparts(mfilename('fullpath'));
            d = dir(fullfile(here, 't*.m'));
            files = fullfile({d.folder}, {d.name});
            base = runTest_odeSuite('testHook', 'resolveTags', ...
                struct('Tag', string.empty(1, 0), 'Tier', "fast"));
            audit = runTest_odeSuite('testHook', 'scanTags', files, base);
            tc.verifyTrue(audit.ok, 'an excluded tag is still a known tag');
            tc.verifyGreaterThan(audit.excluded, 0, ...
                'and the points it leaves out are counted');
            left = audit.counts.Tag(~audit.counts.Selected);
            tc.verifyEqual(sort(left(:).'), "speed", ...
                'and speed is the only thing the default leaves out');
        end

        function tUnknownHookNameIsRejected(tc)
            % [CONTRACT] The documented identifier fires and the message
            % lists what is available.
            tc.verifyError(@() runTest_odeSuite('testHook', 'noSuchHelper'), ...
                'gjToolbox:runTests:badHook');
        end

        function tUnknownDepthActionIsRejected(tc)
            % [CONTRACT] A typo in the guard must be loud, not silent.
            tc.verifyError(@() runTest_odeSuite('testHook', 'runDepth', 'wobble'), ...
                'gjToolbox:runTests:badDepthAction');
        end

        function tUnexpectedWarningsRejectsANonInventory(tc)
            % [CONTRACT] The gate helper refuses input it cannot interpret
            % rather than quietly reporting "nothing unexpected".
            tc.verifyError(@() runTest_odeSuite('testHook', 'unexpectedWarnings', ...
                struct('count', 3)), 'gjToolbox:runTests:badInventory');
        end

        function tUnexpectedWarningsFiltersTheBaseline(tc)
            % [CONTRACT] With an empty baseline every identifier is
            % unexpected, which is the intended state at level L0.
            inv = struct('identifier', {'gjToolbox:a:b', 'gjToolbox:c:d'}, ...
                'count', {1, 2});
            ids = runTest_odeSuite('testHook', 'unexpectedWarnings', inv);
            tc.verifyEqual(sort(ids), {'gjToolbox:a:b', 'gjToolbox:c:d'});
        end

        function tEmptyInventoryHasNothingUnexpected(tc)
            % [CONTRACT] The empty case must not be an error.
            ids = runTest_odeSuite('testHook', 'unexpectedWarnings', ...
                struct('identifier', {}, 'count', {}));
            tc.verifyEmpty(ids);
        end

        function tNestedSummaryIsShapedLikeARunAndIsNotGreen(tc)
            % [CONTRACT] A nested call did no work. It must be indexable
            % without a special case AND impossible to read as a pass.
            summary = runTest_odeSuite('testHook', 'nestedCallSummary', ...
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

            found = runTest_odeSuite('testHook', 'discoverSuites', folder, "");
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
            found = runTest_odeSuite('testHook', 'discoverSuites', folder, "");
            tc.verifyNumElements(found.files, 1);
        end

        function tDiscoveryRejectsAnUnknownSuiteName(tc)
            % [CONTRACT] The documented identifier fires and the message says
            % what does exist, so the user is not left guessing.
            folder = tc.tempFolder();
            tc.writeBytes(fullfile(folder, 'tOnly.m'), ...
                sprintf('classdef tOnly < handle\nend\n'));
            tc.verifyError(@() runTest_odeSuite('testHook', 'discoverSuites', ...
                folder, "tMissing"), 'gjToolbox:runTests:noSuchSuite');
        end

        function tManifestVerifierRejectsANonFolder(tc)
            % [CONTRACT] A caller bug is an error, not a false negative.
            tc.verifyError(@() runTest_odeSuite('testHook', 'verifyManifest', ...
                fullfile(tc.tempFolder(), 'nope')), 'gjToolbox:runTests:badManifest');
        end

        function tMissingManifestIsNotOk(tc)
            % [CONTRACT] Every zip carries a manifest, so its absence means
            % the transfer did not arrive complete.
            report = runTest_odeSuite('testHook', 'verifyManifest', tc.tempFolder());
            tc.verifyFalse(report.ok);
            tc.verifyEmpty(report.path);
            tc.verifyNotEmpty(report.findings);
        end

        function tIntactTreeVerifies(tc)
            % [CONTRACT] The positive case, so a verifier that always fails
            % cannot masquerade as a strict one.
            folder = tc.buildManifestFixture();
            report = runTest_odeSuite('testHook', 'verifyManifest', folder);
            tc.verifyTrue(report.ok, strjoin(report.findings, ' | '));
            tc.verifyEqual(report.checked, 2);
        end

        function tMissingFileIsReported(tc)
            % [CONTRACT] This is the transfer-loss failure mode itself: a
            % file that never arrived must be named in one plain sentence.
            folder = tc.buildManifestFixture();
            delete(fullfile(folder, 'toolbox', 'alpha.m'));
            report = runTest_odeSuite('testHook', 'verifyManifest', folder);
            tc.verifyFalse(report.ok);
            tc.verifySubstring(strjoin(report.findings, ' '), 'alpha.m');
        end

        function tTruncatedFileIsReported(tc)
            % [CONTRACT] A half-transferred file has the wrong line count.
            folder = tc.buildManifestFixture();
            tc.writeBytes(fullfile(folder, 'toolbox', 'alpha.m'), ...
                sprintf('one\n'));
            report = runTest_odeSuite('testHook', 'verifyManifest', folder);
            tc.verifyFalse(report.ok);
            tc.verifySubstring(strjoin(report.findings, ' '), 'truncated');
        end

        function tAlteredContentIsReported(tc)
            % [CONTRACT] Right line count, wrong bytes: the case a line-count
            % check alone would pass. This is what the checksum is for.
            folder = tc.buildManifestFixture();
            tc.writeBytes(fullfile(folder, 'toolbox', 'alpha.m'), ...
                sprintf('one\ntwo\nXXX\n'));
            report = runTest_odeSuite('testHook', 'verifyManifest', folder);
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
            report = runTest_odeSuite('testHook', 'verifyManifest', folder);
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
                d = runTest_odeSuite('testHook', 'fileDigest', full);
                lines(k) = sprintf('%s  %05d-%010d  %d  %s', ...
                    repmat('0', 1, 12), d.s1, d.s2, d.lines, files{k});
            end
            body = char(strjoin(["# fixture manifest", lines], newline));
            tc.writeBytes(fullfile(folder, 'docs_src', 'MANIFEST.txt'), ...
                [body newline]);
        end
    end
end
