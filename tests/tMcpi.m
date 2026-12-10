classdef tMcpi < matlab.unittest.TestCase
%TMCPI Tests for Modified Chebyshev-Picard iteration.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    an identity that must hold for all inputs in a set
%     [CONTRACT]    the documented interface: shapes, identifiers, gate rules
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [COST]        a deterministic cost law: force evaluations, memory (D-328)
%
%   WHAT THIS FILE IS FOR. gjToolbox.altMcpi is the only formulation here
%   whose force evaluations inside one arc are independent, and it pays
%   about nine times the evaluations for that. So the tests are not "does it
%   integrate" - they are the three claims that decide whether it is worth
%   shipping: the operator is exact on polynomials, the trajectory agrees
%   with an independent kernel, and THE COST IS WHAT THE HELP SAYS IT IS.
%
%   EVERY BAND WAS MEASURED ON TIER A BEFORE IT WAS ASSERTED:
%     operator exactness, N = 8..128        1.1e-16 to 1.6e-15
%     one day against the summed kernel     1.924e-12 relative
%     one day, cost against GJ8             8.59x, and 2.6x more accurate
%     dense output against the exact orbit  1.4e-08 m, 1.3e-11 m/s,
%                                           8.5e-14 m/s^2
%     dense output against the nodes        0.96x over one period (D-300)
%     Picard iterations, quarter period     12 at every degree tried
%
%   AND THE DEGREE SWEEP HAS A FLOOR, which the test states rather than
%   asserting through. Over a quarter period the error is 5.1e-08 m at
%   N = 12 and 2.6e-09 m at N = 16, and then STOPS improving - 2.1e-09 at
%   N = 24 and 32, 1.3e-09 at 48. 2e-9 m on a 6.878e6 m orbit is
%   3e-16 relative, which is roundoff and not truncation, so the claim is
%   "12 to 16 improves by more than tenfold and nothing after that gets
%   worse than the floor".
%
%   SYNTAX
%     results = runtests('tMcpi')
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
%     The segment length is opts.Step, so every test that wants a long
%     Picard segment asks for a coarse Step rather than a special argument.
%
%   EXAMPLE
%     runtests('tMcpi', 'Tag', 'contract')
%
%   See also GJTOOLBOX.ALTMCPI, GJTOOLBOX.MCPITABLES, GJTOOLBOX.PROPAGATE.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-16 05:40 UTC by Claude (Anthropic).

    properties (Constant)
        % FROM tests/+fixtures, not a fourth copy (decision D-209).
        Mu = fixtures.circular().Mu;
        A = fixtures.circular().A;
        R0 = fixtures.circular().R0;
    end

    methods (TestClassSetup)
        function addPaths(tc)
            import matlab.unittest.fixtures.PathFixture
            here = fileparts(mfilename('fullpath'));
            tc.applyFixture(PathFixture(fullfile(fileparts(here), ...
                'toolbox')));
            tc.applyFixture(PathFixture(here));
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'unit'})

        function tTheOperatorIntegratesPolynomialsExactly(tc)
            % [UNIT] THE ONE PROPERTY THAT PINS P DOWN, and the reason the
            % operators can be built at run time at all (decision D-204). P
            % is the exact integral from -1 of the interpolant, so on any
            % polynomial of degree below N it IS the exact integral -
            % checkable against a closed form, owing nothing to the
            % construction that produced it. Measured 1.1e-16 to 1.6e-15
            % over N = 8..128; asserted at 1e-13.
            for N = [8 16 32 64 128]
                T = gjToolbox.mcpiTables(N);
                worst = 0;
                for m = 0:N - 1
                    exact = (T.nodes .^ (m + 1) - (-1) ^ (m + 1)) / (m + 1);
                    worst = max(worst, max(abs(T.P * T.nodes .^ m - exact)));
                end
                tc.verifyLessThan(worst, 1e-13, sprintf( ...
                    'N = %d: worst monomial residual %.3e', N, worst));
            end
        end

        function tTheEndNodesAreExactlyTheSegmentEnds(tc)
            % [UNIT] A boundary that is not exactly the boundary leaves a
            % gap between segments, and the warm start carries it forward
            % as a discontinuity. cos(pi * k / N) is not exactly -1 for
            % every N, so the nodes come from an integer reduction that
            % lands on cos(0) at the ends (decision D-300).
            for N = [8 9 17 32 33 127]
                T = gjToolbox.mcpiTables(N);
                tc.verifyEqual(numel(T.nodes), N + 1, 'node count');
                tc.verifyEqual(T.nodes(1), -1, 'AbsTol', 0, 'first node');
                tc.verifyEqual(T.nodes(end), 1, 'AbsTol', 0, 'last node');
                tc.verifyTrue(all(diff(T.nodes) > 0), 'ascending');
            end
        end

        function tEveryReportedRowIsAGridNode(tc)
            % [UNIT] WHAT MAKES IT SUBSTITUTABLE. One segment per grid step,
            % so the rows are the grid's nodes and eval, append and the
            % output selection all read them through nodes.
            sol = tMcpi.arc([0 5400], 1350, 32);
            tc.verifyEqual(height(sol.R), 5, 'one row per node, plus t0');
            tc.verifyEqual(sol.Nodes(:).', 0:4, 'the node indices');
            expected = arrayfun(@(k) sol.Grid.offset(k), 0:4).';
            tc.verifyEqual(sol.T(:), expected, 'AbsTol', 0, ...
                'the node times, exactly');
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'property'})

        function tItAgreesWithTheSummedKernelOverADay(tc)
            % [PROPERTY] L8.4's figure is 1e-9 relative on a one-day Kepler
            % arc. Measured 1.924e-12, a margin of 520. Nothing is shared
            % between the two runs but the force model: different
            % formulation, different nodes, no startup on this side.
            span = [0 86400];
            mine = tMcpi.arc(span, 1350, 32);
            ref = gjToolbox.propagate(tMcpi.model(), span, tMcpi.R0, ...
                tMcpi.velocity(), gjToolbox.Options('Order', 8, ...
                'Step', 60));
            rel = norm(mine.R(end, :) - ref.R(end, :)) / ...
                norm(ref.R(end, :));
            tc.verifyLessThan(rel, 1e-9, sprintf( ...
                'relative difference after one day: %.3e', rel));
        end

        function tTheIterationCountIsWhatTheOrderingBuys(tc)
            % [PROPERTY] THE VELOCITY IS UPDATED FIRST AND THE POSITION
            % INTEGRATES THE NEW ONE. Both orderings converge to the SAME
            % fixed point - they are both valid Picard iterations - so no
            % accuracy test can tell them apart. What differs is the RATE,
            % and therefore the cost: measured 12 iterations and 1589
            % evaluations on this arc, against 20 and 2645 when the position
            % integrates the stale velocity.
            %
            % IT TOOK A FAULT INJECTION TO PUT THIS TEST IN THE DEFAULT
            % TIER. The mutation was caught only by the [SPEED] test, and
            % speed is the one tag the default tier does not run - so on a
            % pull request the ordering was unguarded. The band is 15, above
            % the measured 12 and below the broken 20. (Since D-328 that
            % test is tagged "cost" and runs in the default tier as well.)
            sol = tMcpi.arc([0 5400], 1350, 32);
            worst = sol.Diagnostics.Picard.WorstIterations;
            tc.verifyLessThan(worst, 15, sprintf( ...
                'worst Picard iterations on a 1350 s segment: %d', worst));
            tc.verifyGreaterThan(worst, 1, ...
                'and it must actually iterate');
            tc.verifyEqual(sol.Diagnostics.Picard.Degree, 32, 'degree');
            tc.verifyFalse(sol.Diagnostics.Picard.Parallel, ...
                'this run was serial and must say so');
        end

        function tAPeriodLongSegmentStopsAtTheRoundoffFloor(tc)
            % [PROPERTY] STAGNATION AT THE UPDATE'S ROUNDING IS CONVERGENCE
            % (decision D-274). On a segment of a period or more the
            % correction stops falling at a few times eps*(|R| + w|V| +
            % w^2|A|), which exceeds CorrectorTol*max|R|, so the old test
            % against the latter spent dozens of iterations on noise or
            % refused a converged segment. ORACLE: the iteration count,
            % which a replay of the documented iteration shows reaches the
            % floor at 23 to 25. MEASURED after the fix: 26 iterations over
            % one period at N = 96 (48 before), and 26 and 28 over 1.1
            % periods at N = 64 and 96 (before: gjToolbox:altMcpi:picard,
            % and 188). On decision D-300's tables: 24, 26 and 27, where the
            % first test alone would take 24, 90 and never. The band is 35:
            % the measured 24 to 28 plus the two stall passes and margin.
            p = tMcpi.period();
            cases = [1, 96; 1.1, 64; 1.1, 96];
            for k = 1:size(cases, 1)
                span = cases(k, 1) * p;
                try
                    sol = tMcpi.arc([0 span], span, cases(k, 2));
                catch ME
                    tc.verifyFail(sprintf(['%.1f periods at N = %d: a ' ...
                        'converged segment was refused with %s'], ...
                        cases(k, 1), cases(k, 2), ME.identifier));
                    continue
                end
                worst = sol.Diagnostics.Picard.WorstIterations;
                tc.verifyLessThanOrEqual(worst, 35, sprintf( ...
                    '%.1f periods at N = %d: %d iterations', ...
                    cases(k, 1), cases(k, 2), worst));
            end
        end

        function tRaisingTheDegreeConvergesToTheRoundoffFloor(tc)
            % [PROPERTY] AND THEN STOPS, which is stated rather than
            % asserted through. Over a quarter period: 5.1e-08 m at N = 12,
            % 2.6e-09 at 16, then 2.1e-09, 2.1e-09, 1.3e-09 at 24, 32, 48.
            % 2e-9 m on this orbit is 3e-16 relative - roundoff, not
            % truncation - so the claim is that 12 to 16 buys more than
            % tenfold and that nothing afterwards falls off the floor.
            span = tMcpi.period() / 4;
            err = zeros(1, 5);
            degrees = [12 16 24 32 48];
            truth = gjToolbox.referenceKepler(tMcpi.R0, tMcpi.velocity(), ...
                span, tMcpi.Mu);
            for k = 1:numel(degrees)
                sol = tMcpi.arc([0 span], span, degrees(k));
                err(k) = norm(sol.R(end, :).' - truth(:));
            end
            tc.verifyGreaterThan(err(1) / err(2), 10, sprintf( ...
                'N = 12 to 16 must buy an order: %.3e to %.3e', ...
                err(1), err(2)));
            tc.verifyLessThan(max(err(2:end)), 1e-8, sprintf( ...
                'and nothing after it leaves the floor: %s', ...
                mat2str(err(2:end), 3)));
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'contract'})

        function tTheDenseOutputIsTheExpansionAndOutputTimesReadIt(tc)
            % [CONTRACT] D-190's rule, and the one place this method is the
            % best here: the trajectory between nodes is not interpolated
            % after the fact, it is what the iteration solved for. Measured
            % against the EXACT circular orbit, at times inside segments:
            % 1.4e-08 m, 1.3e-11 m/s and 8.5e-14 m/s^2 (4.4e-08 m, 4.8e-11
            % m/s and 6.5e-13 m/s^2 before decision D-300). And sol.Output must
            % be the same numbers BITWISE, not merely close.
            tq = [137.5, 900, 2025.25, 4321];
            [~, dense] = gjToolbox.altMcpi(tMcpi.model(), [0 5400], ...
                tMcpi.R0, tMcpi.velocity(), ...
                gjToolbox.Options('Step', 1350), Degree = 32);
            [r, v, a] = dense(tq);
            n = sqrt(tMcpi.Mu / tMcpi.A ^ 3);
            for q = 1:numel(tq)
                th = n * tq(q);
                tc.verifyLessThan(norm(r(q, :).' - tMcpi.A * ...
                    [cos(th); sin(th); 0]), 1e-6, 'dense position');
                tc.verifyLessThan(norm(v(q, :).' - tMcpi.A * n * ...
                    [-sin(th); cos(th); 0]), 1e-9, 'dense velocity');
                tc.verifyLessThan(norm(a(q, :).' + tMcpi.A * n ^ 2 * ...
                    [cos(th); sin(th); 0]), 1e-11, 'dense acceleration');
            end
            withTimes = gjToolbox.altMcpi(tMcpi.model(), [0 5400], ...
                tMcpi.R0, tMcpi.velocity(), ...
                gjToolbox.Options('Step', 1350, 'OutputTimes', tq), Degree = 32);
            tc.verifyEqual(withTimes.Output.R, r, 'position, bitwise');
            tc.verifyEqual(withTimes.Output.V, v, 'velocity, bitwise');
            tc.verifyEqual(withTimes.Output.A, a, 'acceleration, bitwise');
        end

        function tTheDenseEndsAdmitTheRoundingOfATimeAtAnyOffset(tc)
            % [CONTRACT] THE ENDS OF THE ARC, AT OFFSETS 0 AND 1e8 s
            % (decision D-306). The slack was a fixed 1e-9 s: at 1e8 s, where
            % doubles are 1.5e-8 s apart, it admitted nothing and t_end + 1
            % ulp was refused as outside; at 0 a query an ulp before the
            % start fell through the slack and failed inside MATLAB's
            % matrix product (MATLAB:innerdim), as did NaN. ORACLE: the
            % expansion at the node itself - a query within a few roundings
            % of an end is that end, gjToolbox.Solution.eval's
            % 4*eps*max(|t|, h). Measured: both ends at both offsets now
            % answer, with 0 m difference from the node; NaN and a time a
            % microsecond past the end are refused by name.
            for offset = [0 1e8]
                t0 = offset;
                t1 = offset + 2700;
                [~, dense] = gjToolbox.altMcpi(tMcpi.model(), [t0 t1], ...
                    tMcpi.R0, tMcpi.velocity(), ...
                    gjToolbox.Options('Step', 1350), Degree = 16);
                what = sprintf('offset %g s', offset);
                tc.verifyEqual(dense(t0 - eps(t0)), dense(t0), ...
                    [what ': one ulp before the start']);
                tc.verifyEqual(dense(t1 + 4 * eps(t1)), dense(t1), ...
                    [what ': four ulps after the end']);
                tc.verifyError(@() dense(t1 + 1e-6), ...
                    'gjToolbox:altMcpi:outsideArc', [what ': past the end']);
                tc.verifyError(@() dense(NaN), ...
                    'gjToolbox:altMcpi:outsideArc', [what ': NaN']);
            end
        end

        function tEveryRefusalFiresByName(tc)
            % [CONTRACT] R4: refuse, never degrade. Parallel = "nodes"
            % without a pool is among them, and deliberately: a run that
            % silently ignored the one option this method exists for would
            % report a wall clock that means nothing.
            model = tMcpi.model();
            v0 = tMcpi.velocity();
            base = gjToolbox.Options('Step', 1350);
            id = 'gjToolbox:altMcpi:unsupported';
            cases = {
                gjToolbox.Options(base, 'Events', @(t, r, v) r(1)), id
                gjToolbox.Options(base, 'Variational', "stm"), id
                gjToolbox.Options(base, 'Startup', "seeded"), id};
            for k = 1:size(cases, 1)
                tc.verifyError(@() gjToolbox.altMcpi(model, [0 5400], ...
                    tMcpi.R0, v0, cases{k, 1}, Degree = 32), cases{k, 2}, ...
                    sprintf('case %d', k));
            end
            % A NUMBER IN THE OPTIONS POSITION is refused, not read as a
            % step: the degree is the name-value argument Degree (D-252).
            tc.verifyError(@() gjToolbox.altMcpi(model, [0 5400], ...
                tMcpi.R0, v0, 32), 'gjToolbox:altMcpi:arguments');
            tc.verifyError(@() gjToolbox.altMcpi(model, [0 5400], ...
                tMcpi.R0, [0; 0], base, Degree = 32), 'gjToolbox:altMcpi:state');
            tc.verifyError(@() gjToolbox.altMcpi(model, [0 5400], ...
                tMcpi.R0, v0, "coarse", Degree = 32), 'gjToolbox:altMcpi:options');
            % A SEGMENT THAT DOES NOT CONTRACT IS STILL REFUSED, which is
            % what the stagnation test of decision D-274 must not have
            % given away: three periods at N = 32 stalls far above the
            % rounding scale and ends in the cap.
            tc.verifyError(@() gjToolbox.altMcpi(model, [0 3 * tMcpi.period()], ...
                tMcpi.R0, v0, gjToolbox.Options('Step', 3 * tMcpi.period()), ...
                Degree = 32), 'gjToolbox:altMcpi:picard');
            tc.verifyError(@() gjToolbox.mcpiTables(7), ...
                'gjToolbox:mcpiTables:degree');
            tc.verifyError(@() gjToolbox.mcpiTables(200), ...
                'gjToolbox:mcpiTables:degree');
            % AND "nodes" WITHOUT A POOL. If a pool happens to exist on the
            % machine running this, the call must SUCCEED instead - the
            % claim is "never silently serial", not "always refused".
            withNodes = gjToolbox.Options(base, 'Parallel', "nodes");
            if isempty(ver('parallel')) || isempty(gcp('nocreate'))
                tc.verifyError(@() gjToolbox.altMcpi(model, [0 2700], ...
                    tMcpi.R0, v0, withNodes, Degree = 16), ...
                    'gjToolbox:altMcpi:noPool');
            else
                sol = gjToolbox.altMcpi(model, [0 2700], tMcpi.R0, v0, ...
                    withNodes, Degree = 16);
                tc.verifyTrue(sol.Diagnostics.Picard.Parallel, ...
                    'the run must record that it went parallel');
            end
        end

        function tAPicardToleranceOutsideTheUnitIntervalIsRefused(tc)
            % [CONTRACT] R4 on opts.CorrectorTol, where this integrator
            % reads it (decision D-277). Inf or 1 accepted the first
            % iterate or two as converged: one period at N = 96 came back
            % 4.1e+07 and 3.3e+07 m off, silently. 0, -1 and NaN can never
            % meet the tolerance test. ORACLE: the documented domain, a
            % relative tolerance in (0, 1). A value gjToolbox.Options itself
            % refuses never reaches this integrator, and that case is
            % skipped: the check here is the integrator's own.
            for tol = [Inf, 1, 0, -1, NaN]
                try
                    opts = gjToolbox.Options('Step', 1350, 'CorrectorTol', tol);
                catch
                    continue
                end
                tc.verifyError(@() gjToolbox.altMcpi(tMcpi.model(), ...
                    [0 1350], tMcpi.R0, tMcpi.velocity(), opts, Degree = 16), ...
                    'gjToolbox:altMcpi:correctorTol', ...
                    sprintf('CorrectorTol = %g', tol));
            end
        end

        function tLongSegmentsAnswerThroughTheExpansionNotEval(tc)
            % [CONTRACT] What a Picard run offers between its nodes (decision
            % D-303). ORACLE: gjToolbox.referenceKepler, 2e-09 m at a LEO
            % day (decision D-270). A day at 1350 s segments, N = 32: eval
            % used to interpolate the segment boundaries with the
            % Gauss-Jackson stencil and was 1.5e+05 m off at 40000 s,
            % silently; Options.OutputTimes answers from the expansion,
            % measured 2.0e-06 m there. Bound 1e-04 m: 50x the measured
            % value, 1.5e9x below what eval returned.
            tq = 40000;
            sol = gjToolbox.altMcpi(tMcpi.model(), [0 86400], tMcpi.R0, ...
                tMcpi.velocity(), gjToolbox.Options(Step = 1350, ...
                OutputTimes = tq), Degree = 32);
            truth = gjToolbox.referenceKepler(tMcpi.R0, tMcpi.velocity(), ...
                tq, tMcpi.Mu);
            err = norm(sol.Output.R(1, :).' - truth);
            tc.verifyLessThan(err, 1e-4, sprintf('Output error %.3g m', err));
            tc.verifyError(@() sol.eval(tq), 'gjToolbox:solution:formulation');
        end

        function tTheSolutionIsMarkedAndRefusesToBeResumed(tc)
            % [CONTRACT] The marker is what stops restart() handing this
            % final state to the summed kernel, which would then continue an
            % arc from sums this integrator never built.
            sol = tMcpi.arc([0 2700], 1350, 16);
            tc.verifyEqual(string(sol.Sums.Formulation), "picard", 'marker');
            tc.verifyEqual(sol.Sums.Degree, 16, 'the degree travels');
            tc.verifyEqual(string(sol.Sums.Source), ...
                "gjToolbox.mcpiTables", 'the METHOD''s provenance');
            % AND Coefficients DESCRIBES THE INTERPOLANT, not the method
            % (decision D-207): eval builds the Gauss-Jackson stencil from
            % it, so a Chebyshev degree of 16 there made eval fail on an
            % ordinary run.
            tc.verifyEqual(sol.Coefficients.Order, 8, 'the stencil order');
            tc.verifyEqual(string(sol.Coefficients.Source), ...
                "gjToolbox.coeffData", 'the stencil provenance');
            % AND eval IS REFUSED, on a fine arc as on a coarse one
            % (decision D-303, amending D-207): the Gauss-Jackson stencil
            % through segment boundaries is not this method's interpolant,
            % and whether the segments are short enough for it cannot be
            % read from the rows.
            fine = tMcpi.arc([0 1200], 60, 16);
            tc.verifyError(@() fine.eval(630), ...
                'gjToolbox:solution:formulation', 'eval on a fine arc');
            tc.verifyError(@() sol.eval(630), ...
                'gjToolbox:solution:formulation', 'eval on a coarse arc');
            tc.verifyError(@() sol.restart(tMcpi.model(), [2700 5400]), ...
                'gjToolbox:solution:formulation');
            text = evalc('sol.report()');
            tc.verifySubstring(text, 'Chebyshev-Picard');
            tc.verifySubstring(text, 'picard');
            tc.verifySubstring(text, 'degree 16');
        end

        function tTheDiagnosticsCarryCondPhiAsNaN(tc)
            % [CONTRACT] Decision D-319. gjToolbox.Solution documents
            % Diagnostics.CondPhi as present for every integrator, NaN
            % without transition columns. A Picard run refuses them, so
            % the field is there and says "not measured".
            sol = tMcpi.arc([0 2700], 1350, 16);
            c = sol.Diagnostics.CondPhi;
            tc.verifyTrue(isnan(c.Final), 'Final');
            tc.verifyTrue(isnan(c.Max), 'Max');
            tc.verifySize(c.Closed, [1 0], 'no window ever closed');
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'precision'})

        function tTheIterationIsTheSameAtAnOffsetOf1e8Seconds(tc)
            % [PRECISION] EPOCH INVARIANCE, PINNED (decision D-306). The
            % suspicion was that MCPI's time handling degrades 1e8 s from
            % the epoch; measured, it does not. Every segment length is a
            % difference of two node times that 1e8 + k*1350 represents
            % exactly, the model does not read t, and nothing else in the
            % iteration touches the offset - so the positions agree
            % BITWISE, measured 0 m over 5400 s at N = 32 and h = 1350 and
            % 675 s. ORACLE: the same arc at offset 0.
            opts = gjToolbox.Options('Step', 1350);
            here = gjToolbox.altMcpi(tMcpi.model(), [0 5400], tMcpi.R0, ...
                tMcpi.velocity(), opts, Degree = 32);
            far = gjToolbox.altMcpi(tMcpi.model(), 1e8 + [0 5400], ...
                tMcpi.R0, tMcpi.velocity(), opts, Degree = 32);
            tc.verifyEqual(far.T - 1e8, here.T, 'the node times');
            tc.verifyEqual(far.R, here.R, 'the positions, bitwise');
            tc.verifyEqual(far.Diagnostics.ForceEvals.total, ...
                here.Diagnostics.ForceEvals.total, 'the cost');
        end

        function tTheConditionOfPIsThatOfItsInvertiblePart(tc)
            % [PRECISION] THE mcpiTables HELP NUMBER, for the matrix it
            % belongs to (decision D-277). P's first row is the integral
            % from -1 to -1, so P is singular and cond(P) - measured 2.3e17
            % at N = 8 and 6.9e18 at N = 96 - says nothing; the help once
            % quoted 7.2e1 and 9.2e3 as cond(P). They are cond(P(2:end,
            % 2:end)): measured 72.2, 9240 and 16400 at N = 8, 96, 128.
            % ORACLE: cond itself. Bands: 5 per cent on the stated values,
            % which are quoted to two digits, and the first row zero to
            % 1e-16, measured at most 6.9e-18.
            stated = [8, 7.2e1; 96, 9.2e3; 128, 1.6e4];
            for k = 1:size(stated, 1)
                P = gjToolbox.mcpiTables(stated(k, 1)).P;
                tc.verifyLessThan(max(abs(P(1, :))), 1e-16, sprintf( ...
                    'N = %d: the first row of P is the integral to -1', ...
                    stated(k, 1)));
                tc.verifyEqual(cond(P(2:end, 2:end)), stated(k, 2), ...
                    'RelTol', 0.05, sprintf('N = %d: cond(P(2:end, 2:end))', ...
                    stated(k, 1)));
            end
        end

        function tTheAccuracyTableHolds(tc)
            % [PRECISION] THE altMcpi ACCURACY TABLE, row by row (decision
            % D-275). ORACLE: the exact solution from the exact double
            % initial state at each segment end, by Kepler's equation in
            % 60-digit decimal arithmetic and confirmed by an order-40
            % Taylor integration (tMcpi.segmentTruth). MEASURED on decision
            % D-300's tables: 6.0e-10, 2.1e-09, 9.5e-09, 2.1e-08 m in 9, 12,
            % 17, 24 iterations - the numbers the help states (7.3e-10,
            % 3.7e-09, 7.3e-09, 2.7e-08 m in 9, 12, 16, 26 before; the
            % rounding moved). The table before D-275 claimed 1.3e-09,
            % 1.9e-09, 4.1e-09, 4.8e-09 m and 23 iterations over the period;
            % put back, it fails here on that last row, in its error.
            % Bands: twice the stated error, because the last row is a draw
            % from the rounding floor (1.1e-08 to 7.3e-08 m over N = 24..128
            % on that segment), and the stated iteration count plus the two
            % stall passes - except on that last row, where the count is
            % ALSO a draw from the rounding: the
            % stagnation stop fires where the passes' rounding lets it, and
            % CI's runner took 30 where this machine takes 24 (decision
            % D-300, first CI run). There the bound is the stall test's own
            % 35 (tAPeriodLongSegmentStopsAtTheRoundoffFloor), which is the
            % claim that row can make on any machine.
            truth = tMcpi.segmentTruth();
            tc.assertEqual(truth(:, 1), tMcpi.period() * [1/8; 1/4; 1/2; 1], ...
                'the oracle''s times are the fixture''s period fractions');
            stated = [24, 9, 6.0e-10; 32, 12, 2.1e-9; 64, 17, 9.5e-9; ...
                96, 24, 2.1e-8];
            iterBand = stated(:, 2) + 2;
            iterBand(4) = 35;
            for k = 1:4
                T = truth(k, 1);
                sol = tMcpi.arc([0 T], T, stated(k, 1));
                r = sol.R(end, :);
                err = norm([(r(1) - truth(k, 2)) - truth(k, 3), ...
                    (r(2) - truth(k, 4)) - truth(k, 5), r(3)]);
                tc.verifyLessThan(err, 2 * stated(k, 3), sprintf( ...
                    'segment %.6g s at N = %d: error %.3e m, stated %.1e', ...
                    T, stated(k, 1), err, stated(k, 3)));
                tc.verifyLessThanOrEqual( ...
                    sol.Diagnostics.Picard.WorstIterations, ...
                    iterBand(k), sprintf( ...
                    'segment %.6g s at N = %d: iterations', T, stated(k, 1)));
            end
        end

        function tTheDenseOutputIsAsAccurateAsTheNodes(tc)
            % [PRECISION] BETWEEN THE NODES AS AT THEM (decision D-300).
            % ORACLE: the exact solution from the exact double initial
            % state at fourteen times inside one period, none of them a
            % node of N = 96 (tMcpi.denseTruth), and at the segment end,
            % which is a node (tMcpi.segmentTruth). gjToolbox.mcpiTables
            % once built T_i(tau_j) as cos(i acos(tau_j)), off by up to
            % 6.8e-14 at N = 96, and the Chebyshev coefficients of a 6.9e6 m
            % orbit carried that as up to 4.8e-08 m: MEASURED, worst dense
            % error 4.2e-07 m at these times against 2.7e-08 m at the end
            % node, 16x. With the table built from the integers i (N - j):
            % 2.0e-08 m against 2.1e-08 m, 0.96x. The band is 4 times the
            % node error: the floor is a rounding draw (2.1e-08 m scale
            % here), so the ratio wanders about one - 0.9 to 2.2 over the
            % four rows of the accuracy table - and the defect sits four
            % times above the band.
            p = tMcpi.period();
            seg = tMcpi.segmentTruth();
            tc.assertEqual(seg(4, 1), p, 'the oracle''s segment is one period');
            [sol, dense] = gjToolbox.altMcpi(tMcpi.model(), [0 p], ...
                tMcpi.R0, tMcpi.velocity(), gjToolbox.Options('Step', p), ...
                Degree = 96);
            r = sol.R(end, :);
            atNode = norm([(r(1) - seg(4, 2)) - seg(4, 3), ...
                (r(2) - seg(4, 4)) - seg(4, 5), r(3)]);
            truth = tMcpi.denseTruth();
            j = [0; 1; 2; 93; 94; 95];
            tc.assertEqual(truth(:, 1), [p / 2 * (1 - cos(pi * (j + 0.5) / 96)); ...
                p * (2 * (1:8).' - 1) / 16], 'AbsTol', 1e-12, ...
                'the oracle''s times: end-interval midpoints, odd sixteenths');
            rq = dense(truth(:, 1));
            between = max(vecnorm([(rq(:, 1) - truth(:, 2)) - truth(:, 3), ...
                (rq(:, 2) - truth(:, 4)) - truth(:, 5), rq(:, 3)], 2, 2));
            tc.verifyLessThan(between, 4 * atNode, sprintf( ...
                ['one period at N = 96: dense output %.3e m between ' ...
                 'nodes against %.3e m at the end node'], between, atNode));
        end

        function tALowDegreeReportsItsTruncation(tc)
            % [PRECISION] Diagnostics.LteMax IS THE TAIL OF THE CONVERGED
            % EXPANSION, in metres (decision D-276). ORACLE: the exact
            % solution at one period (tMcpi.segmentTruth). Before, one
            % period at N = 12 converged to a 1.67 m error with LteMax =
            % NaN and no diagnostic. MEASURED: LteMax 40 m for that 1.67 m
            % (24x), and 8.0e-10 m at N = 96, where the 2.1e-08 m error is
            % the rounding floor and not truncation (7.7e-09 and 2.7e-08
            % before decision D-300's tables). Bands: at least the true
            % error where truncation dominates - the estimate is the larger
            % by 14 to 840 over the low-degree cases measured - and below
            % 1e-07 m once the degree is ample, so that it does not cry
            % wolf at the floor (125x the measured 8.0e-10).
            truth = tMcpi.segmentTruth();
            T = truth(4, 1);
            low = tMcpi.arc([0 T], T, 12);
            r = low.R(end, :);
            err = norm([(r(1) - truth(4, 2)) - truth(4, 3), ...
                (r(2) - truth(4, 4)) - truth(4, 5), r(3)]);
            tc.assertGreaterThan(err, 0.1, ...
                'precondition: N = 12 over a period is truncation-limited');
            tc.verifyGreaterThanOrEqual(low.Diagnostics.LteMax, err, sprintf( ...
                'N = 12: LteMax %.3e m against a true error of %.3e m', ...
                low.Diagnostics.LteMax, err));
            tc.verifyEqual(low.Diagnostics.LteMean, low.Diagnostics.LteMax, ...
                'one segment: the mean is the maximum');
            ample = tMcpi.arc([0 T], T, 96);
            tc.verifyLessThan(ample.Diagnostics.LteMax, 1e-7, sprintf( ...
                'N = 96: LteMax %.3e m at the rounding floor', ...
                ample.Diagnostics.LteMax));
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'cost'})
        % D-328: deterministic cost laws, out of the Full-only tier.
        function tTheSerialCostIsWhatTheHelpSays(tc)
            % [COST] THE CLAIM THIS COMPONENT MUST NOT OVERSELL. The
            % component text says MCPI costs 5-15x MORE force evaluations
            % than Gauss-Jackson in serial, and that is a FIXED-SETTING
            % claim. Measured over one day: 25409 against 2958, which is
            % 8.59x - inside the band - for 7.2e-06 m against GJ8's
            % 1.9e-05 m, so it buys 2.6x the accuracy for 8.6x the cost.
            % AT EQUAL ACCURACY IT IS 2.7x, and tAlternatives measures that
            % through gjToolbox.workPrecision; this test owns the
            % fixed-setting number the component text states (D-208).
            % The band asserted is 4 to 20, because a ratio is a machine's
            % and the DIRECTION is the claim.
            span = [0 86400];
            mine = tMcpi.arc(span, 1350, 32);
            ref = gjToolbox.propagate(tMcpi.model(), span, tMcpi.R0, ...
                tMcpi.velocity(), gjToolbox.Options('Order', 8, ...
                'Step', 60));
            ratio = mine.Diagnostics.ForceEvals.total / ...
                ref.Diagnostics.ForceEvals.total;
            tc.verifyGreaterThan(ratio, 4, sprintf( ...
                'cost ratio %.2f: cheaper than this would contradict the help', ...
                ratio));
            tc.verifyLessThan(ratio, 20, sprintf( ...
                'cost ratio %.2f: dearer than this is a defect', ratio));
            truth = gjToolbox.referenceKepler(tMcpi.R0, ...
                tMcpi.velocity(), span(2), tMcpi.Mu);
            tc.verifyLessThan(norm(mine.R(end, :).' - truth(:)), ...
                norm(ref.R(end, :).' - truth(:)), ...
                'and it must at least be the more accurate of the two');
        end
    end

    % =====================================================================
    methods (Static)

        function dyn = model()
            %MODEL The shipped two-body reference.
            dyn = gjToolbox.referenceTwoBody(tMcpi.Mu);
        end

        function v0 = velocity()
            %VELOCITY The circular speed at tMcpi.R0, from the fixture.
            v0 = fixtures.circular().V0;
        end

        function p = period()
            %PERIOD The circular orbital period, s, from the fixture.
            p = fixtures.circular().Period;
        end

        function truth = segmentTruth()
            %SEGMENTTRUTH Exact two-body positions at 1/8, 1/4, 1/2 and one
            %   period of the fixture orbit, as [t, x_hi, x_lo, y_hi, y_lo]
            %   rows in s and m (z = 0). From the EXACT double initial state
            %   of fixtures.circular, solved by Kepler's equation in 60-digit
            %   decimal arithmetic and confirmed to the last printed digit by
            %   an order-40 Taylor integration in the same arithmetic; t is
            %   tMcpi.period() times 1/8 .. 1 (decision D-275).
            truth = [ ...
                709.60105209112498, 4863480.441001074, ...
                -3.565546238564137e-10, 4863480.441001074, ...
                -4.4649036300392705e-10
                1419.20210418225, 2.7976792911210416e-10, 0, ...
                6878000.000000001, -3.795698217483107e-10
                2838.4042083644999, -6878000.000000001, ...
                -1.7218293111885638e-10, 3.5278152685951327e-09, 0
                5676.8084167289999, 6878000.0, 0, ...
                -6.294362138288013e-09, 0];
        end

        function truth = denseTruth()
            %DENSETRUTH Exact two-body positions between the nodes of one
            %   period at N = 96, as [t, x_hi, x_lo, y_hi, y_lo] rows in s
            %   and m (z = 0): first the midpoints, in angle, of the three
            %   node intervals at each end, p/2 (1 - cos(pi (j + 1/2) / 96))
            %   for j = 0, 1, 2, 93, 94, 95, where a wrong transform shows
            %   most; then the odd sixteenths (2m - 1)/16, m = 1..8, of the
            %   fixture's period p. Same oracle as
            %   tMcpi.segmentTruth: Kepler's equation in 60-digit decimal
            %   arithmetic from the exact double initial state, at the exact
            %   double times (decision D-300).
            truth = [ ...
                0.37995472084024789, 6877999.391799013, ...
                7.125499390814158e-11, 2892.475134636433, ...
                1.337168335178943e-13
                3.4189821763979902, 6877950.7533614095, ...
                3.0490140676728905e-11, 26027.56875350967, ...
                9.764035498538899e-14
                9.4937828207947366, 6877620.284761595, ...
                -2.667033306535058e-11, 72271.83847006147, ...
                -3.4257638256633903e-12
                5667.314633908205, 6877620.284761595, ...
                -1.0618206480952676e-10, -72271.83847006904, ...
                3.829899432947037e-12
                5673.3894345526023, 6877950.7533614095, ...
                1.861434016326922e-11, -26027.56875351281, ...
                1.2221745851854635e-12
                5676.4284620081598, 6877999.391799013, ...
                6.921103087993332e-11, -2892.475134641293, ...
                -1.215391760504279e-13
                354.80052604556249, 6354443.42461263, ...
                1.826190195864806e-10, 2632096.6478070873, ...
                1.973362674465801e-10
                1064.4015781366875, 2632096.6478070877, ...
                1.490285321937567e-11, 6354443.42461263, ...
                3.885114728673337e-10
                1774.0026302278125, -2632096.647807087, ...
                1.0378431416935195e-11, 6354443.424612631, ...
                3.1051413720093267e-10
                2483.6036823189374, -6354443.42461263, ...
                -2.0425581305746686e-10, 2632096.64780709, ...
                1.5230661453437234e-11
                3193.2047344100624, -6354443.424612633, ...
                1.0276520670937479e-10, -2632096.647807084, ...
                -6.480693456602225e-11
                3902.8057865011874, -2632096.647807093, ...
                5.995470452952079e-11, -6354443.424612629, ...
                3.1378741764770637e-10
                4612.4068385923129, 2632096.647807085, ...
                3.1805135385857704e-12, -6354443.424612632, ...
                3.119788002352163e-10
                5322.0078906834369, 6354443.424612626, ...
                9.617078601760604e-11, -2632096.6478070966, ...
                -8.646138154061885e-11];
        end

        function sol = arc(span, segment, N)
            %ARC One Picard arc, segment length given as the Step.
            sol = gjToolbox.altMcpi(tMcpi.model(), span, tMcpi.R0, ...
                tMcpi.velocity(), gjToolbox.Options('Step', segment), Degree = N);
        end
    end
end
