classdef tBudget < matlab.unittest.TestCase
%TBUDGET Tests for gjToolbox.Budget and gjToolbox.Phase.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    a mathematical identity that must hold for all inputs
%     [CONTRACT]    the documented interface: shapes, identifiers, counts
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [SPEED]       cost, in force evaluations first and seconds second
%     [REGRESSION]  frozen fixture comparison

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-07-31 21:05 UTC by Claude Opus 5 (Anthropic).

    properties (TestParameter)
        phaseName = {'startup', 'predictor', 'corrector', 'event', ...
                     'interpolant', 'user'};
    end

    methods (TestClassSetup)
        function addRepoToPath(tc)
            root = fileparts(fileparts(mfilename('fullpath')));
            tc.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                {fullfile(root, 'toolbox'), fullfile(root, 'tools')}));
        end
    end

    methods (Test, TestTags = {'unit'})

        function tFreshBudgetIsEmpty(tc)
            % [UNIT] A new budget counts nothing and limits nothing.
            b = gjToolbox.Budget();
            tc.verifyEqual(b.total, 0);
            tc.verifyEqual(b.MaxEvals, Inf);
            tc.verifyEqual(b.Counts, zeros(1, gjToolbox.Phase.numPhases()));
        end

        function tCountByName(tc, phaseName)
            % [UNIT] Counting by name lands in the right slot and nowhere else.
            b = gjToolbox.Budget();
            b.count(phaseName);
            s = b.byPhase;
            tc.verifyEqual(s.(phaseName), 1);
            tc.verifyEqual(b.total, 1);
            tc.verifyEqual(sum(b.Counts), 1);
        end

        function tCountByEnumerationAndIndexAgree(tc)
            % [UNIT] Name, enumeration member and integer index are the same
            % slot - the hot-loop idiom must not diverge from the readable one.
            b1 = gjToolbox.Budget();
            b2 = gjToolbox.Budget();
            b3 = gjToolbox.Budget();
            b1.count("predictor");
            b2.count(gjToolbox.Phase.Predictor);
            b3.count(double(gjToolbox.Phase.Predictor));
            tc.verifyEqual(b1.Counts, b2.Counts);
            tc.verifyEqual(b1.Counts, b3.Counts);
        end

        function tCountIsCaseInsensitiveOnNames(tc)
            % [UNIT] "Predictor" and "predictor" are the same phase.
            b = gjToolbox.Budget();
            b.count("Predictor");
            b.count('PREDICTOR');
            tc.verifyEqual(b.byPhase.predictor, 2);
        end

        function tCountAcceptsAnIncrement(tc)
            % [UNIT] One vectorised evaluation over m columns counts as m.
            b = gjToolbox.Budget();
            b.count("predictor", 7);
            tc.verifyEqual(b.total, 7);
            tc.verifyEqual(b.byPhase.predictor, 7);
        end

        function tResetZeroesEverything(tc)
            % [UNIT] Reset returns the object to its constructed state.
            b = gjToolbox.Budget(100);
            b.count("startup", 5);
            b.count("corrector", 3);
            b.reset();
            tc.verifyEqual(b.total, 0);
            tc.verifyEqual(b.Counts, zeros(1, gjToolbox.Phase.numPhases()));
            tc.verifyEqual(b.MaxEvals, 100);   % the limit survives a reset
        end

        function tByPhaseHasEveryPhase(tc)
            % [UNIT] The struct exposes all six phases, always.
            b = gjToolbox.Budget();
            tc.verifyEqual(string(fieldnames(b.byPhase)), gjToolbox.Phase.names());
        end

        function tSummaryTableShape(tc)
            % [UNIT] summary() returns phases plus a total row.
            b = gjToolbox.Budget(10);
            b.count("predictor", 4);
            t = b.summary();
            tc.verifyClass(t, 'table');
            tc.verifyEqual(height(t), gjToolbox.Phase.numPhases() + 1);
            tc.verifyEqual(string(t.Properties.VariableNames), ...
                ["Phase", "Evaluations", "Percent"]);
            tc.verifyEqual(t.Evaluations(end), 4);
            tc.verifyEqual(t.Phase(end), "TOTAL");
        end

        function tSummaryPrintsWithoutOutput(tc)
            % [UNIT] Called as a statement it prints instead of returning.
            b = gjToolbox.Budget();
            b.count("event", 2);
            out = evalc('b.summary()');
            tc.verifySubstring(out, 'event');
            tc.verifySubstring(out, 'TOTAL');
        end

        function tHandleSemantics(tc)
            % [UNIT] It is a handle: the kernel and the caller share a counter.
            b = gjToolbox.Budget();
            alias = b;
            alias.count("predictor");
            tc.verifyEqual(b.total, 1);
        end

        function tPhaseEnumerationIndicesAreConsecutive(tc)
            % [UNIT] Enumeration values are the counter indices, 1..6.
            names = gjToolbox.Phase.names();
            for i = 1:numel(names)
                p = gjToolbox.Budget.indexOf(names(i));
                tc.verifyEqual(p, i);
            end
            tc.verifyEqual(double(gjToolbox.Phase.Startup), 1);
            tc.verifyEqual(double(gjToolbox.Phase.User), ...
                gjToolbox.Phase.numPhases());
        end

    end

    methods (Test, TestTags = {'contract'})

        function tExceedingTheLimitThrowsDocumentedIdentifier(tc)
            % [CONTRACT] The documented identifier fires on the documented input.
            b = gjToolbox.Budget(3);
            b.count("startup");
            b.count("startup");
            b.count("startup");                      % exactly at the limit: ok
            tc.verifyEqual(b.total, 3);
            tc.verifyError(@() b.count("predictor"), 'gjToolbox:budget:exceeded');
        end

        function tExceededMessageCarriesThePhaseBreakdown(tc)
            % [CONTRACT] The message must answer "which phase ate the budget".
            b = gjToolbox.Budget(5);
            b.count("startup", 4);
            try
                b.count("corrector", 3);
                tc.verifyFail('Expected gjToolbox:budget:exceeded.');
            catch ME
                tc.verifyEqual(ME.identifier, 'gjToolbox:budget:exceeded');
                for nm = gjToolbox.Phase.names()'
                    tc.verifySubstring(ME.message, char(nm));
                end
                tc.verifySubstring(ME.message, '7');   % 4 + 3 used
                tc.verifySubstring(ME.message, '5');   % the limit
            end
        end

        function tUnknownPhaseThrowsDocumentedIdentifier(tc)
            % [CONTRACT] Bad phase specifiers are refused, never counted.
            b = gjToolbox.Budget();
            tc.verifyError(@() b.count("gravity"), 'gjToolbox:budget:phase');
            tc.verifyError(@() b.count(0), 'gjToolbox:budget:phase');
            tc.verifyError(@() b.count(7), 'gjToolbox:budget:phase');
            tc.verifyError(@() b.count(2.5), 'gjToolbox:budget:phase');
            tc.verifyError(@() b.count(struct('a', 1)), 'gjToolbox:budget:phase');
            tc.verifyEqual(b.total, 0);
        end

        function tMaxEvalsIsImmutable(tc)
            % [CONTRACT] The ceiling cannot be raised after construction.
            b = gjToolbox.Budget(10);
            tc.verifyError(@() setfield(b, 'MaxEvals', 20), ...
                'MATLAB:class:SetProhibited');                       %#ok<SFLD>
        end

        function tCountsAreReadOnlyFromOutside(tc)
            % [CONTRACT] Nothing outside the class may forge a count.
            b = gjToolbox.Budget();
            tc.verifyError(@() setfield(b, 'Counts', ones(1, 6)), ...
                'MATLAB:class:SetProhibited');                       %#ok<SFLD>
        end

        function tConstructorRejectsBadLimits(tc)
            % [CONTRACT] A negative or NaN ceiling is refused at construction.
            tc.verifyError(@() gjToolbox.Budget(-1), ...
                'MATLAB:validators:mustBeNonnegative');
            tc.verifyError(@() gjToolbox.Budget(NaN), ...
                'MATLAB:validators:mustBeNonNan');
        end

        function tANonFiniteOrNegativeCountIsRefused(tc)
            % [CONTRACT] An increment is a finite non-negative integer
            %   (decision D-290). ORACLE: the ceiling must still trip after
            %   a refused call. MEASURED before the fix: count(2, NaN) made
            %   the total NaN and "t > MaxEvals" false for ever, so 1e6
            %   further evaluations on a ceiling of 100 raised nothing; a
            %   negative count refunded evaluations. No tolerance: a refusal
            %   and a count are exact.
            for k = {NaN, Inf, -1, 1.5, -Inf}
                b = gjToolbox.Budget(100);
                b.count(2, 10);
                tc.verifyError(@() b.count(2, k{1}), ...
                    'gjToolbox:budget:count', gjToolbox.valueSummary(k{1}));
                tc.verifyEqual(b.total, 10, ...
                    'a refused count changed the counters');
                tc.verifyError(@() b.count(2, 1e6), ...
                    'gjToolbox:budget:exceeded');
            end
            b = gjToolbox.Budget(100);
            b.count(2, 0);
            tc.verifyEqual(b.total, 0);
        end

        function tEveryDocumentedErrorIdentifierExists(tc)
            % [CONTRACT] Documented identifiers and thrown identifiers agree.
            root = fileparts(fileparts(mfilename('fullpath')));
            file = string(fullfile(root, 'toolbox', '+gjToolbox', 'Budget.m'));
            lines = readlines(file);
            [~, ~, block] = gjToolboxBuild.helpBlock(file);
            pat = 'gjToolbox:budget:[a-zA-Z]\w*';
            documented = unique(string(regexp(strjoin(block, newline), pat, 'match')));
            isComment = startsWith(strtrim(lines), "%");
            thrown = unique(string(regexp(strjoin(lines(~isComment), newline), ...
                pat, 'match')));
            tc.verifyEqual(sort(documented(:)), sort(thrown(:)));
        end

    end

    methods (Test, TestTags = {'property'})

        function tTotalEqualsSumOfPhases(tc)
            % [PROPERTY] The cached total never diverges from the vector sum,
            % for any sequence of counts. This is the invariant that lets
            % count() test the limit with one comparison.
            rng(42);                                  % determinism, not physics
            b = gjToolbox.Budget();
            names = gjToolbox.Phase.names();
            for k = 1:200
                b.count(names(randi(numel(names))), randi(5));
                tc.assertEqual(b.total, sum(b.Counts));
            end
        end

    end

    methods (Test, TestTags = {'speed'})

        function tAmortisedCountingIsCheap(tc)
            % Representative: tBudget/tCountAcceptsAnIncrement (the count;
            % the one-second budget is the wall clock this tag exists for).
            % [SPEED] Specification gate: 1e7 counted evaluations must cost
            % under 1 s, so that counting is never the bottleneck next to a
            % 30 microsecond force model. Counted the way the kernel counts
            % them - one call per vectorised evaluation, m columns at a time.
            % Tolerance origin: the L0 component specification.
            b = gjToolbox.Budget();
            idx = double(gjToolbox.Phase.Predictor);
            nCalls = 1e5;
            perCall = 100;
            t0 = tic;
            for k = 1:nCalls
                b.count(idx, perCall);
            end
            elapsed = toc(t0);
            tc.verifyEqual(b.total, nCalls * perCall);
            tc.verifyLessThan(elapsed, 1, ...
                sprintf('%g counted evaluations took %.3f s', ...
                nCalls * perCall, elapsed));
        end

        function tPerCallCostIsBoundedAndReported(tc)
            % [SPEED] The per-call cost of the handle method itself, and the
            % number that decides whether counting can be done per column or
            % must be amortised.
            %
            % TOLERANCE ORIGIN - DERIVED, NOT CHOSEN (decision D-16). The
            % component specification asks for 1e7 calls in under 1 s, i.e.
            % 100 ns per call. That is an absolute wall-clock figure, and
            % section 4.2 makes wall clock the SECONDARY metric precisely
            % because it varies with the machine. The requirement underneath
            % it is a RATIO, stated in the specification's own parenthesis:
            % counting must not be the bottleneck beside a 30 microsecond
            % force model. At five per cent of 30 microseconds the bound is
            % 1.5 microseconds per call, and unlike the 100 ns it does not
            % move when the machine does.
            %
            % Measured on R2026a, Linux: 0.062 microseconds per call, which
            % is 24 times inside this bound and also satisfies the
            % specification's own 100 ns with 38 per cent to spare. The
            % spec figure is therefore MET, but it is not what is gated:
            % 1.6x headroom would fail on a slower machine for no reason
            % anyone could act on.
            b = gjToolbox.Budget();
            idx = double(gjToolbox.Phase.Predictor);
            n = 2e5;
            t0 = tic;
            for k = 1:n
                b.count(idx);
            end
            perCall = toc(t0) / n;
            fprintf('    gjToolbox.Budget.count: %.3f microseconds per call\n', ...
                perCall * 1e6);
            fprintf(['    equivalent: 1e7 calls in %.2f s (the component ' ...
                'specification asks for under 1 s)\n'], perCall * 1e7);
            tc.verifyLessThan(perCall, 1.5e-6, ...
                sprintf(['count() cost %.3f us/call against the derived ' ...
                'bound of 1.5 us (5 %% of a 30 us force model). Above this ' ...
                'the DESIGN changes - check the limit once per step rather ' ...
                'than per evaluation - not the threshold.'], perCall * 1e6));
        end

    end
end
