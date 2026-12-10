classdef tPerformance < matlab.unittest.TestCase
%TPERFORMANCE The performance suite of component L9.5.
%   Class map (every test declares its class in its own H1 comment):
%     [COST]   a cost, gated where it is deterministic and reported where it
%             is not. Tagged "cost" since D-328: every assertion is on a
%             count, so the class runs on every pull request; the times are
%             printed only.
%
%   THE GATING RULE IS THE COMPONENT'S OWN, AND IT IS FOLLOWED LITERALLY.
%   L9.5 says to gate on FORCE EVALUATIONS, which are deterministic and
%   machine-independent, and to report wall-clock. Every assertion below is on
%   a count. Every time is printed.
%
%   AND THE COMPONENT'S REMEDY FOR TIMES IS NOT SUFFICIENT HERE. It suggests
%   gating wall-clock against a stored baseline with a 3x margin "so CI does
%   not fail on a busy machine". Measured on the machine that recorded
%   resources/perfBaseline: the interpreter overhead taken seven times in one
%   session spread from 12.43 to 192.41 microseconds per step - a factor of
%   FIFTEEN. No 3x margin survives that, so nothing here gates on a time at
%   all (decision D-222).
%
%   WHAT IS POINTED AT RATHER THAN REPEATED:
%     PECE = 2N and PECEC = 3N   tStep.tForceEvaluationsAreExact, which
%                                already asserts them exactly
%     reseed = order + 1         tReseed.tInterpolateCostsOnePerStencilNode
%     event location cost        tEvents.tLocatingEventsCostsNoForceEvaluations,
%                                which asserts ZERO extra evaluations - a
%                                strictly stronger claim than the "<= 12 per
%                                event" the component asks for, so restating
%                                the weaker one would lose ground
%     work-precision             tWorkPrecision and tAlternatives, which run
%                                the study and assert the crossovers
%
%   SYNTAX
%     results = runtests('tPerformance')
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
%     The counted quantities are read from Diagnostics.ForceEvals, which the
%     integrator maintains for its own budget, so the test and the toolbox
%     cannot disagree about what was spent.
%
%   EXAMPLE
%     runtests('tPerformance', 'Tag', 'speed')
%
%   See also TSTEP, TRESEED, TEVENTS, TWORKPRECISION.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-17 13:00 UTC by Claude (Anthropic).

    methods (TestClassSetup)
        function addPaths(tc)
            import matlab.unittest.fixtures.PathFixture
            here = fileparts(mfilename('fullpath'));
            % resources/ IS NOT ON THE PATH AND CANNOT BE: MATLAB refuses
            % to add a folder of that name, which is reserved for packaging.
            % That is why the component asked for a DATA file there - a data
            % file is read by path and needs no path entry (decision D-222).
            tc.applyFixture(PathFixture(fullfile(fileparts(here), ...
                'toolbox')));
            tc.applyFixture(PathFixture(here));
        end
    end

    methods (Static)
        function b = baseline()
            %BASELINE The recorded performance numbers, read by path.
            %   JSON RATHER THAN .mat, for the reason tRegression's frozen
            %   answers are literals: a number a reviewer can see in the diff
            %   is a number a reviewer can question, and a binary changes
            %   silently in a pull request. The file carries its own
            %   explanation of why nothing gates on it.
            here = fileparts(mfilename('fullpath'));
            file = fullfile(fileparts(here), 'resources', ...
                'perfBaseline.json');
            b = jsondecode(fileread(file));
        end

        function src = zeroCost(n)
            %ZEROCOST A model that costs nothing, so what is left is the
            %   integrator. The gradient is supplied so no fallback warning
            %   is raised.
            src = gjToolbox.FunctionHandleSource( ...
                @(t, R, V) zeros(size(R)), StateSize = n, ...
                Gradient = @(t, r, v) deal(zeros(n), zeros(n)));
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'cost'})
        % D-328: deterministic cost laws, out of the Full-only tier.
        function tTheStartupCostsExactlyWhatItsStencilAndIterationsCost(tc)
            % [COST] L9.5 ITEM 1's ONE MISSING COUNT. PECE, PECEC and the
            % reseed are already asserted exactly elsewhere; the startup was
            % only ever bounded - tStartup asserts "> 60" and a ratio.
            %
            % THE LAW IS EXACT AND IT WAS MEASURED, NOT ASSUMED:
            %
            %     startup evaluations = (5M - 4) + iterations x M
            %
            % The constant is the Runge-Kutta seed and the rest is one
            % evaluation per stencil node per iteration. Checked here over
            % orders 4 to 14 and two step sizes; measured, it also explains
            % the zero-cost case, where the iteration converges immediately
            % and the count is 6M - 4 - which is the same law at one
            % iteration.
            %
            % WHY IT IS WORTH AN EXACT ASSERTION. The startup is the only
            % phase whose cost depends on something the caller cannot see,
            % and a change that quietly added a sweep over the stencil would
            % raise the cost by M per iteration while every bound-style test
            % kept passing.
            s = fixtures.leoState();
            dyn = gjToolbox.Dynamics(gjToolbox.referenceTwoBody(s.Mu));
            dyn = dyn.prepare(struct());
            for order = 4:2:14
                C = gjToolbox.coeffTables(order);
                for h = [240 120]
                    g = gjToolbox.Grid.fromSeconds(h, C.M - 1 + 6);
                    [~, rep] = gjToolbox.internal.coreStartup(dyn, g, s.R0, s.V0, C);
                    want = (5 * C.M - 4) + rep.Iterations * C.M;
                    tc.verifyEqual(rep.ForceEvals, want, sprintf( ...
                        ['order %d, h %d: %d evaluations for %d ' ...
                         'iterations on a %d-node stencil; the law gives ' ...
                         '%d'], order, h, rep.ForceEvals, rep.Iterations, ...
                        C.M, want));
                end
            end
        end

        function tSteppingCostsExactlyTwoEvaluationsPerStep(tc)
            % [COST] L9.5 ITEM 3's FIRST HALF, and O(N) as an IDENTITY rather
            % than an asymptotic claim. The total is the startup plus two
            % evaluations for every step the stepper takes, so doubling the
            % arc adds exactly 2 per extra step and nothing else.
            %
            % MEASURED 2.000 PER EXTRA STEP at N = 100, 200, 400 and 800 with
            % a zero-cost model at order 8. Asserting the identity rather
            % than a fitted slope means a change that added one evaluation
            % every hundred steps fails immediately instead of hiding inside
            % a tolerance on a regression line.
            src = tPerformance.zeroCost(3);
            r0 = [1; 0; 0];
            v0 = zeros(3, 1);
            half = (gjToolbox.coeffTables(8).M - 1) / 2;
            prev = [];
            for N = [100 200 400 800]
                sol = gjToolbox.propagate(src, [0 N], r0, v0, ...
                    gjToolbox.Options(Order = 8, Step = 1, ...
                    OutputSelection = "final"));
                b = sol.Diagnostics.ForceEvals;
                stepped = N - half;
                tc.verifyEqual(b.byPhase.predictor, stepped, sprintf( ...
                    'N = %d: %d predictor evaluations for %d steps', ...
                    N, b.byPhase.predictor, stepped));
                tc.verifyEqual(b.byPhase.corrector, stepped, sprintf( ...
                    'N = %d: %d corrector evaluations for %d steps', ...
                    N, b.byPhase.corrector, stepped));
                if ~isempty(prev)
                    tc.verifyEqual((b.total - prev.total) / ...
                        (N - prev.N), 2, sprintf( ...
                        'N %d to %d: %.4f evaluations per extra step', ...
                        prev.N, N, (b.total - prev.total) / (N - prev.N)));
                end
                prev = struct('N', N, 'total', b.total);
            end
        end

        function tTheMemoryEstimateIsTheArithmeticItClaims(tc)
            % [COST] L9.5 ITEM 7's GATEABLE HALF. The measured PEAK is not
            % assertable here and the record says why: D-178 records that
            % Plan.summary prints MemoryEstimate as "peak memory" while
            % counting only the stored history and the stencil, so a run's
            % real peak is the stored history plus its longest span. That
            % debt is open and this test does not pretend to close it.
            %
            % WHAT IS EXACT is the estimate's own arithmetic: three arrays,
            % one per stored node, n components, eight bytes. For the 30-day
            % 5 s arc the component names, "all" estimates 37 324 872 bytes
            % of history and "final" estimates 72 - a ratio of 97 201, which
            % is the reduced policy's whole point.
            %
            % AND THE MEASURED FOOTPRINT IS PRINTED BESIDE IT, because it
            % does not match: the same arc leaves 71.2 MB resident against an
            % estimate of 35.6 MB. The estimate counts R, V and A and not T,
            % Nodes, RColumns or VColumns, so it understates what a user's workspace
            % actually holds by about a factor of two. That is a second gap
            % beyond D-178's, recorded rather than asserted.
            src = mockDynamicsSource( ...
                Gradient = @(t, r, v) deal(zeros(3), zeros(3)));
            dyn = gjToolbox.Dynamics(src, ValidateGradient = false);
            span = [0 2592000];
            got = struct();
            for sel = ["all", "final"]
                plan = gjToolbox.internal.corePlan(dyn, span, gjToolbox.Options( ...
                    Order = 8, Step = 5, OutputSelection = sel));
                got.(sel) = plan.MemoryEstimate;
                stored = 1;
                if sel == "all"
                    stored = 518401;
                end
                tc.verifyEqual(got.(sel).HistoryBytes, 3 * stored * 3 * 8, ...
                    sprintf('%s: %d bytes of history for %d stored nodes', ...
                    sel, got.(sel).HistoryBytes, stored));
            end
            tc.verifyGreaterThan(got.all.TotalBytes / got.final.TotalBytes, ...
                1e4, 'the reduced policy must be orders of magnitude smaller');
            fprintf(['    [perf] 30-day h=5 estimate: all %.1f MB, final ' ...
                '%d bytes; measured resident for "all" was %.1f MB when ' ...
                'recorded\n'], got.all.TotalBytes / 2 ^ 20, ...
                got.final.TotalBytes, tPerformance.baseline().ThirtyDayAllMB);
        end

        function tDenseOutputIsReportedAgainstItsBaseline(tc)
            % [COST] L9.5 ITEM 5. The component asks for 2e5 queries under
            % 50 ms. THEY ARE NOT, and the record says so with a measurement
            % rather than leaving it to be found: 270 ms after decision
            % D-221 removed the part of the cost that scaled with the arc,
            % down from 686 ms before it. What remains is per-group - 1441
            % distinct base nodes means 1441 interpolant calls at about 53 us
            % each - and reaching 50 ms needs the interpolation batched
            % across groups, which is a much larger change.
            %
            % SO THE TIME IS REPORTED AND THE COUNT IS ASSERTED. Dense
            % evaluation must cost NO force evaluations at all: it reads the
            % stored history and interpolates it. That is the claim a user
            % actually relies on when they ask for a million output times,
            % and it is deterministic.
            s = fixtures.leoState();
            sol = gjToolbox.propagate(gjToolbox.referenceTwoBody(s.Mu), ...
                [0 86400], s.R0, s.V0, gjToolbox.Options(Order = 8, ...
                Step = 60, OutputSelection = "all"));
            before = sol.Diagnostics.ForceEvals.total;
            tq = linspace(10, 86390, 2e5).';
            sol.eval(tq(1:100));
            t0 = tic;
            sol.eval(tq);
            ms = toc(t0) * 1000;
            tc.verifyEqual(sol.Diagnostics.ForceEvals.total, before, ...
                'dense output must cost no force evaluations');
            b = tPerformance.baseline();
            fprintf(['    [perf] dense output 2e5 queries: %.0f ms; ' ...
                'baseline %.0f on %s/%s (spread %.0f-%.0f). The ' ...
                'component asks for 50; see D-221.\n'], ms, ...
                b.DenseMsFor2e5, b.Machine, b.Release, b.DenseSpread(1), ...
                b.DenseSpread(2));
        end

        function tTheInterpreterOverheadIsReportedAgainstItsBaseline(tc)
            % [COST] L9.5 ITEM 2, AND IT IS REPORTED RATHER THAN GATED. This
            % is the number that decides whether a MEX kernel is worth
            % writing, and it is pure wall-clock.
            %
            % NOTHING IS ASSERTED ABOUT THE TIME, and the reason is measured:
            % seven repeats of this exact measurement in one session spread
            % from 12.43 to 192.41 microseconds per step. A 3x margin against
            % a stored baseline - which is what the component suggests -
            % would fail or pass on which other process happened to wake up.
            % What IS asserted is that the measurement ran and that the
            % force-evaluation count behind it is the expected one, so a
            % change that made the loop cheaper by doing less work would
            % still be caught.
            N = 2000;
            src = tPerformance.zeroCost(6);
            r0 = zeros(6, 1);
            r0(1) = 1;
            v0 = zeros(6, 1);
            us = zeros(1, 5);
            for rep = 1:5
                t0 = tic;
                sol = gjToolbox.propagate(src, [0 N], r0, v0, ...
                    gjToolbox.Options(Order = 8, Step = 1, ...
                    OutputSelection = "final"));
                us(rep) = toc(t0) / N * 1e6;
            end
            half = (gjToolbox.coeffTables(8).M - 1) / 2;
            tc.verifyEqual(sol.Diagnostics.ForceEvals.byPhase.predictor, ...
                N - half, 'the run behind the timing did the expected work');
            b = tPerformance.baseline();
            fprintf(['    [perf] interpreter overhead n=6 m=1: %.2f us/step ' ...
                '(spread %.2f-%.2f); baseline %.2f on %s/%s, spread ' ...
                '%.2f-%.2f\n'], median(us), min(us), max(us), ...
                b.OverheadUsPerStep, b.Machine, b.Release, ...
                b.OverheadSpread(1), b.OverheadSpread(2));
            tc.verifyGreaterThan(median(us), 0, 'the timing must have run');
        end

        function tThePerformancePointersStillLand(tc)
            % [COST] The counts this class points at rather than repeating.
            % A POINTER THAT ROTS IS WORSE THAN NO POINTER, and the event
            % one matters most: tEvents asserts that locating an event costs
            % ZERO extra force evaluations, which is strictly stronger than
            % the "<= 12 per event" L9.5 asks for. If that test were removed
            % this class would be pointing at a claim nobody makes.
            here = fileparts(mfilename('fullpath'));
            expected = [ ...
                "tStep",    "tForceEvaluationsAreExact"
                "tReseed",  "tInterpolateCostsOnePerStencilNode"
                "tEvents",  "tLocatingEventsCostsNoForceEvaluations"
                "tWorkPrecision", "tTheDefaultStudyIsTheDeliverable"];
            for k = 1:size(expected, 1)
                file = fullfile(here, expected(k, 1) + ".m");
                tc.verifyTrue(isfile(file), sprintf( ...
                    'perf pointer: %s is gone', expected(k, 1)));
                names = string({matlab.unittest.TestSuite.fromFile(file).Name});
                tc.verifyTrue(any(contains(names, expected(k, 2))), sprintf( ...
                    'perf pointer: %s no longer has %s', ...
                    expected(k, 1), expected(k, 2)));
            end
        end
    end
end
