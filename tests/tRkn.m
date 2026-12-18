classdef tRkn < matlab.unittest.TestCase
%TRKN Tests for the adaptive Runge-Kutta-Nystrom 12(10) integrator.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    an identity that must hold for all inputs in a set
%     [CONTRACT]    the documented interface: shapes, identifiers, gate rules
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [COST]        a deterministic cost law: force evaluations, memory (D-328)
%
%   WHAT THIS FILE IS FOR. gjToolbox.altRkn1210 is the toolbox's ONE-STEP
%   witness. It shares no startup, no difference table, no reseed and no
%   coefficients with the summed kernel, so where the two agree they agree
%   for reasons that cannot cancel, and the two things it can do that the
%   kernel cannot - run without a startup, and choose its own step - are
%   what the tests below measure.
%
%   EVERY BAND WAS MEASURED ON TIER A BEFORE IT WAS ASSERTED, at the
%   tolerances each test names:
%     order of convergence, h = 1350 .. 675 s   11.77, 11.93, 12.03
%     one-day Kepler arc against the kernel     2.3e-12 relative
%     Phi against the kernel's, 2400 s          8.7e-12 relative
%     det(Phi) - 1, two-body                    1.4e-14 (the kernel: 8.5e-12)
%     symplectic defect of Phi                  1.8e-12 (the kernel: 3.5e-8)
%     step range on an e = 0.7 orbit            76.5 s to 2312.6 s, 30x
%     backward round trip over 5400 s           5.2e-8 m
%     row condition of the shipped tableau      2.3e-15
%   The asserted bands are these with a margin, never tighter, and widening
%   one to pass would be a finding (rule R6).
%
%   THE ORDER IS MEASURED BY HALVING THE STEP, not by tightening the
%   tolerance, and the reason is in decision D-200: with a working controller
%   the global error of a tolerance-driven run behaves like tol^(p/(p+1)), so
%   the slope such a run reports is about 0.92 whatever the tableau is, and
%   an order-8 tableau would report the same. Loose tolerances make this
%   integrator fixed-step - every step is clipped to the next node and
%   accepted - so halving opts.Step halves the real step. The tolerance
%   sweep is here too, as a statement about the CONTROLLER rather than about
%   the method.
%
%   SYNTAX
%     results = runtests('tRkn')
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
%     The convergence sweep runs at steps that all divide the span exactly,
%     because gjToolbox.Grid refuses a span that is not a whole number of
%     steps - correctly, and the sweep is chosen to respect it rather than
%     to work around it.
%
%     AND THE SWEEP STARTS AT 1350 s, NOT AT 60 s, WHICH LOOKS BACKWARDS.
%     Order 12 reaches the roundoff floor of a 7e6 m orbit almost at once:
%     at h = 675 s the error is already 2.7e-6 m and by h = 169 s it is
%     4.3e-9 m, which is 6e-16 relative and is no longer truncation. A sweep
%     over the steps this toolbox actually uses would measure roundoff and
%     report an order near zero. Measured: 2.70e-6, 7.74e-9, 4.27e-9,
%     6.33e-8 at 675, 338, 169, 84 s - the last two rising, which is the
%     floor being reported as an order.
%
%   EXAMPLE
%     runtests('tRkn', 'Tag', 'contract')
%
%   See also GJTOOLBOX.ALTRKN1210, GJTOOLBOX.RKNDATA, GJTOOLBOX.PROPAGATE,
%   GJTOOLBOX.ALTIRKGAUSS, GJTOOLBOX.ALTSTORMERCOWELL.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-16 03:05 UTC by Claude (Anthropic).

    properties (Constant)
        % THE STATES COME FROM tests/+fixtures, NOT FROM HERE (decision
        % D-209). This class was one of the twenty-one that held its own
        % copy of Mu, and one of the three that added a copy in the very
        % session which noticed. The values are identical - that is what
        % makes the conversion a no-op and every band below still the band
        % it was measured as.
        Mu = fixtures.circular().Mu;
        Radius = fixtures.circular().A;
        R0 = fixtures.circular().R0;
        EccA = fixtures.eccentricState().A;
        Ecc = fixtures.eccentricState().Eccentricity;
    end

    methods (TestClassSetup)
        function addPaths(tc)
            import matlab.unittest.fixtures.PathFixture
            here = fileparts(mfilename('fullpath'));
            tc.applyFixture(PathFixture(fileparts(here)));
            tc.applyFixture(PathFixture(here));
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'unit'})

        function tTheShippedTableauSatisfiesItsOwnConditions(tc)
            % [UNIT] THE DATA FILE, CHECKED IN MATLAB, independently of the
            % Python that wrote it. tools/python/rkn_reference.py verifies
            % the digits in 60-digit decimals and test_l0_mirror binds the
            % two files; this is the same question asked in the arithmetic
            % that will actually run, which is the only place a transcription
            % or a reshape error could still hide.
            C = gjToolbox.rknData();
            tc.verifyEqual(C.stages, 17, 'stages');
            tc.verifyEqual(C.order, 12, 'order');
            tc.verifyEqual(C.embeddedOrder, 10, 'embedded order');
            tc.verifyEqual(size(C.A), [17 17], 'A is 17 by 17');
            tc.verifyEqual(nnz(triu(C.A)), 0, 'A is strictly lower');
            % Every row integrates the constant 1 twice over [0, c_i].
            tc.verifyLessThan(max(abs(sum(C.A, 2) - C.c .^ 2 / 2)), 1e-13, ...
                'row condition sum_j A(i,j) = c_i^2/2');
            % And both pairs are exact on the monomials their order claims.
            for m = 0:10
                tc.verifyEqual(sum(C.bhat .* C.c .^ m), ...
                    1 / ((m + 1) * (m + 2)), 'AbsTol', 1e-14, ...
                    sprintf('bhat on u^%d', m));
            end
            for m = 0:11
                tc.verifyEqual(sum(C.bphat .* C.c .^ m), 1 / (m + 1), ...
                    'AbsTol', 1e-14, sprintf('bphat on u^%d', m));
            end
        end

        function tTheEmbeddedPairStopsWhereItsOrderSays(tc)
            % [UNIT] WHAT MAKES THE PAIR A PAIR. If the embedded weights were
            % exact one degree further they would be the same order as the
            % high-order ones and would estimate nothing - the step control
            % would then be reading noise and calling it an error estimate.
            % Measured: the embedded b first misses at degree 9, by 6.9e-7.
            C = gjToolbox.rknData();
            for m = 0:8
                tc.verifyEqual(sum(C.b .* C.c .^ m), ...
                    1 / ((m + 1) * (m + 2)), 'AbsTol', 1e-14, ...
                    sprintf('embedded b on u^%d', m));
            end
            tc.verifyGreaterThan( ...
                abs(sum(C.b .* C.c .^ 9) - 1 / (10 * 11)), 1e-9, ...
                'the embedded b must NOT be exact at degree 9');
            tc.verifyGreaterThan( ...
                abs(sum(C.bhat .* C.c .^ 11) - 1 / (12 * 13)), 1e-12, ...
                'the high-order b must NOT be exact at degree 11');
        end

        function tOneDayKeplerArcAgreesWithTheSummedKernel(tc)
            % [UNIT] THE CROSS-CHECK THIS FILE EXISTS FOR, at L8.1's figure
            % of 1e-10 relative. Measured 2.3e-12 in position and 2.3e-12 in
            % velocity over 86400 s at h = 60 s, a margin of 43. Nothing but
            % the physics is shared between the two runs: different
            % coefficients, different formulation, no startup on this side
            % and no difference table.
            sol = tRkn.circular([0 86400], 60, RelTol = 1e-12);
            ref = gjToolbox.propagate(tRkn.twoBody(), [0 86400], ...
                tRkn.R0, tRkn.velocity(), ...
                gjToolbox.Options(Order = 8, Step = 60));
            scale = max(vecnorm(ref.R, 2, 2));
            tc.verifyLessThan(max(vecnorm(sol.R - ref.R, 2, 2)) / scale, ...
                1e-10, 'position, relative to the orbit radius');
            vScale = max(vecnorm(ref.V, 2, 2));
            tc.verifyLessThan(max(vecnorm(sol.V - ref.V, 2, 2)) / vScale, ...
                1e-10, 'velocity, relative to the orbit speed');
        end

        function tTheCachedFirstStageIsActuallyReused(tc)
            % [UNIT] THE STAGE COUNT, IN THE DEFAULT TIER. Stage 1 sits at
            % c = 0, so it IS the acceleration at the node the step starts
            % from, and re-evaluating it would spend an 18th call per step
            % on a number already in hand.
            %
            % THIS TEST EXISTS BECAUSE THE SWEEP D-205 PROMPTED FOUND THE
            % CLAIM UNGUARDED HERE. tTheCostPerAcceptedStepIsSeventeen
            % asserts the same arithmetic, but it is tagged [SPEED] and speed
            % is the one tag the default tier does not run - so the mutation
            % that stops re-using the cached stage failed 0 of the 20
            % default-tier tests and only 1 of the 22 with speed included.
            % A pull request could not have seen it (decision D-206). Since
            % D-328 that test is tagged "cost" and runs in the default tier
            % too; this one stays as the cached-stage guard it was written as.
            sol = tRkn.circular([0 5400], 60, RelTol = 1e-11);
            d = sol.Diagnostics;
            tc.verifyEqual(d.Steps.Rejected, 0, 'a smooth arc rejects none');
            tc.verifyEqual(d.ForceEvals.total, 17 * d.Steps.Taken + 2, ...
                sprintf(['17 per accepted step, plus the initial node and ' ...
                         'the velocity probe: %d steps, %d evaluations'], ...
                        d.Steps.Taken, d.ForceEvals.total));
        end

        function tEveryReportedRowIsAGridNode(tc)
            % [UNIT] THE PROPERTY THAT MAKES IT SUBSTITUTABLE. The step is
            % adaptive and the REPORTING grid is not: every internal step is
            % clipped so that it lands on the next node, so eval, stm,
            % OutputTimes, append and the output selection - all of which
            % read rows through nodes - work on this Solution unchanged.
            sol = tRkn.circular([0 1800], 60, RelTol = 1e-11);
            tc.verifyEqual(height(sol.R), 31, 'one row per node, plus t0');
            tc.verifyEqual(sol.Nodes(:).', 0:30, 'the node indices');
            expected = arrayfun(@(k) sol.Grid.offset(k), 0:30).';
            tc.verifyEqual(sol.T(:), expected, 'AbsTol', 0, ...
                'the node times, exactly - not t + h accumulated');
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'property'})

        function tTheOrderOfConvergenceIsTwelve(tc)
            % [PROPERTY] ORDER 12, MEASURED IN THE STEP. Loose tolerances
            % make the run fixed-step - every step is clipped to the next
            % node and accepted - so this sweep varies the real step and
            % nothing else. Measured 11.77, 11.93, 12.03 over 1350, 1080,
            % 900, 675 s; asserted at 11, which no lower-order tableau could
            % reach and which leaves room for the roundoff floor creeping up
            % from below. The class ALGORITHM says why the sweep is coarse.
            span = 5400;
            steps = [1350 1080 900 675];
            truth = gjToolbox.referenceKepler(tRkn.R0, tRkn.velocity(), ...
                span, tRkn.Mu);
            err = zeros(size(steps));
            for k = 1:numel(steps)
                sol = tRkn.circular([0 span], steps(k), RelTol = 1, ...
                    AbsTol = 1e6, OutputSelection = "final");
                err(k) = norm(sol.R(end, :).' - truth(:));
            end
            rates = log(err(1:end - 1) ./ err(2:end)) ./ ...
                log(steps(1:end - 1) ./ steps(2:end));
            for k = 1:numel(rates)
                tc.verifyGreaterThan(rates(k), 11, sprintf( ...
                    'order between h = %g and %g s', steps(k), ...
                    steps(k + 1)));
            end
        end

        function tLooseTolerancesLeaveTheRunFixedStep(tc)
            % [PROPERTY] THE PREMISE THE ORDER TEST RESTS ON, asserted rather
            % than assumed. If a loose-tolerance run took two steps to a node
            % instead of one, the sweep above would be measuring something
            % other than the step it thinks it varies, and the order it
            % reported would be a coincidence.
            span = 5400;
            for h = [1350 675]
                sol = tRkn.circular([0 span], h, RelTol = 1, ...
                    AbsTol = 1e6, OutputSelection = "final");
                steps = sol.Diagnostics.Steps;
                tc.verifyEqual(steps.Taken, span / h, sprintf( ...
                    'one step per node at h = %g s', h));
                tc.verifyEqual(steps.Rejected, 0, 'no rejection');
                tc.verifyEqual(steps.Min, h, 'AbsTol', 1e-9, 'shortest');
                tc.verifyEqual(steps.Max, h, 'AbsTol', 1e-9, 'longest');
            end
        end

        function tTighteningTheToleranceTightensTheAnswer(tc)
            % [PROPERTY] THE CONTROLLER, not the tableau. Over six decades of
            % tolerance the error falls monotonically and the step count
            % rises monotonically, and the end-to-end slope is 1.09 - near
            % the p/(p+1) = 0.92 the theory gives, and NOT near 12, which is
            % exactly why this sweep cannot be the order measurement.
            % Per-pair slopes vary (1.50, 1.15, 0.63 measured) because the
            % arc is eccentric and the error does not accumulate uniformly,
            % so the claim is made end to end.
            tols = [1e-7 1e-9 1e-11 1e-13];
            [r0, v0, period] = tRkn.eccentricState();
            truth = gjToolbox.referenceKepler(r0, v0, period, tRkn.Mu);
            err = zeros(size(tols));
            taken = zeros(size(tols));
            for k = 1:numel(tols)
                sol = tRkn.eccentric(period / 8, RelTol = tols(k), ...
                    AbsTol = tols(k) * 1e3);
                err(k) = norm(sol.R(end, :).' - truth(:));
                taken(k) = sol.Diagnostics.Steps.Taken;
            end
            tc.verifyTrue(all(diff(err) < 0), ...
                sprintf('the error must fall: %s', mat2str(err, 3)));
            tc.verifyTrue(all(diff(taken) > 0), ...
                sprintf('the step count must rise: %s', mat2str(taken)));
            slope = log(err(1) / err(end)) / log(tols(1) / tols(end));
            tc.verifyGreaterThan(slope, 0.7, 'end-to-end tolerance slope');
            tc.verifyLessThan(slope, 1.4, 'end-to-end tolerance slope');
        end

        function tTheStepAdaptsOverAnEccentricOrbit(tc)
            % [PROPERTY] THE WHOLE REASON THE COMPONENT EXISTS. On an e = 0.7
            % orbit the step must be short at perigee and long at apogee;
            % measured 76.5 s to 2312.6 s, a ratio of 30. Asserted at 10,
            % which no fixed-step run can reach - and a run that lost the
            % adaptive step by reading its own clip as the controller's
            % answer (decision D-200) would report a ratio of exactly 1.
            [~, ~, period] = tRkn.eccentricState();
            sol = tRkn.eccentric(period / 16, RelTol = 1e-11, ...
                AbsTol = 1e-6);
            steps = sol.Diagnostics.Steps;
            tc.verifyGreaterThan(steps.Max / steps.Min, 10, ...
                sprintf('step range [%.4g, %.4g] s', steps.Min, steps.Max));
            tc.verifyGreaterThan(steps.Rejected, 0, ...
                'a genuinely adaptive arc rejects at least one step');
            tc.verifyLessThan(steps.Taken, 4 * period / (period / 16), ...
                'and does not do it by taking a step per node anyway');
        end

        function tTheCostIsSetByTheArcAndNotByHowOftenItReports(tc)
            % [PROPERTY] THE CLIP MUST NOT BE READ AS THE CONTROLLER'S
            % ANSWER (decision D-200), and this is the test that can tell.
            % An adaptive run asked to report four times more often must
            % still cost what the ARC costs: the only extra work is the
            % partial step each new node cuts off.
            %
            % IT TOOK A FAULT INJECTION TO FIND THIS TEST, which is worth
            % recording. Dropping the guard - letting hCur become the
            % CLIPPED step times the controller's factor - passed all
            % twenty-one tests written before it, because the step RANGE and
            % the accuracy both survive the mutation. What does not survive
            % is the cost: measured over one e = 0.7 period, 742 evaluations
            % reporting every period/4 and 779 every period/16, a ratio of
            % 1.05, against 744 and 935 with the guard removed - 1.26. The
            % band is 1.15, which sits about four extra steps above the
            % healthy number and ten per cent below the broken one.
            coarse = tRkn.eccentric(tRkn.periodOf() / 4, RelTol = 1e-11, ...
                AbsTol = 1e-6);
            often = tRkn.eccentric(tRkn.periodOf() / 16, RelTol = 1e-11, ...
                AbsTol = 1e-6);
            ratio = often.Diagnostics.ForceEvals.total / ...
                coarse.Diagnostics.ForceEvals.total;
            tc.verifyLessThan(ratio, 1.15, sprintf( ...
                ['reporting 4x more often cost %.2fx the force ' ...
                 'evaluations (%d against %d)'], ratio, ...
                often.Diagnostics.ForceEvals.total, ...
                coarse.Diagnostics.ForceEvals.total));
        end

        function tABackwardArcReturnsToItsStart(tc)
            % [PROPERTY] A one-step method has no history to reverse, so the
            % round trip is a statement about the tableau and the clipping
            % alone. Measured 5.2e-8 m over 5400 s out and back, on a 6.878e6
            % m orbit; asserted at 1e-5 m.
            out = tRkn.circular([0 5400], 60, RelTol = 1e-12);
            back = gjToolbox.altRkn1210(tRkn.twoBody(), [5400 0], ...
                out.R(end, :).', out.V(end, :).', ...
                gjToolbox.Options(Order = 8, Step = -60, RelTol = 1e-12));
            tc.verifyEqual(height(back.R), height(out.R), 'rows');
            tc.verifyLessThan(norm(back.R(end, :).' - tRkn.R0), 1e-5, ...
                'position after out and back');
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'contract'})

        function tOutputTimesEqualEvalExactly(tc)
            % [CONTRACT] D-190's rule, and it is EXACT equality rather than a
            % tolerance: sol.Output is read through the same node interpolant
            % eval reads, so a difference of any size would mean two
            % interpolants, which is the defect the rule exists to prevent.
            times = [125 1000 3333.5];
            sol = tRkn.circular([0 5400], 60, OutputTimes = times);
            tc.verifyEqual(height(sol.Output.R), 3, 'three answers');
            tc.verifyEqual(sol.Output.T(:), times(:), 'the times asked for');
            [r, v, a] = sol.eval(times);
            tc.verifyEqual(sol.Output.R, r, 'position, bitwise');
            tc.verifyEqual(sol.Output.V, v, 'velocity, bitwise');
            tc.verifyEqual(sol.Output.A, a, 'acceleration, bitwise');
        end

        function tBreakpointsAreAcceptedAndLandedOn(tc)
            % [CONTRACT] UNLIKE gjToolbox.altStormerCowell, WHICH REFUSES
            % THEM. A breakpoint is a grid node, every step is clipped to a
            % node, and there is no difference table to reseed, so honouring
            % one costs nothing (decision D-200). What must be true is that
            % the arc has a row exactly there.
            % THE SUPPRESSION COMES FIRST, because the warning fires during
            % CONSTRUCTION: turning it off afterwards leaves it in the run's
            % warning inventory and the gate is then not green.
            warning('off', 'gjToolbox:dynamics:fdGradient');
            restore = onCleanup(@() warning('on', ...
                'gjToolbox:dynamics:fdGradient'));                %#ok<NASGU>
            src = gjToolbox.FunctionHandleSource(@tRkn.pull, ...
                StateSize = 3, Breakpoints = 1800);
            sol = gjToolbox.altRkn1210(gjToolbox.Dynamics(src), ...
                [0 3600], tRkn.R0, tRkn.velocity(), ...
                gjToolbox.Options(Order = 8, Step = 60, RelTol = 1e-11));
            tc.verifyEqual(height(sol.Plan.Breakpoints), 1, 'declared');
            tc.verifyTrue(any(sol.T == 1800), 'a row exactly at 1800 s');
        end

        function tTheSolutionIsMarkedAndRefusesToBeResumed(tc)
            % [CONTRACT] THE MARKER IS WHAT STOPS A WRONG RESUME. Without it
            % restart() would hand this final state to the summed kernel,
            % which would then continue an arc from sums this integrator
            % never built.
            sol = tRkn.circular([0 600], 60);
            tc.verifyEqual(string(sol.Sums.Formulation), "rkn", 'marker');
            tc.verifyEqual(sol.Sums.Stages, 17, 'the stage count travels');
            % COEFFICIENTS DESCRIBE THE INTERPOLANT, which comes from
            % gjToolbox.coeffTables, so the label names that table and not
            % the RKN tableau (decision D-319).
            tc.verifyEqual(string(sol.Coefficients.Source), ...
                "gjToolbox.coeffData", 'provenance of the interpolant');
            tc.verifyError(@() sol.restart(tRkn.twoBody(), [600 1200]), ...
                'gjToolbox:solution:formulation');
            text = evalc('sol.report()');
            tc.verifySubstring(text, 'Runge-Kutta-Nystrom 12(10)');
            tc.verifySubstring(text, 'steps        10 taken');
        end

        function tTheTableauSpellsItsProvenanceSource(tc)
            % [CONTRACT] ONE SPELLING ACROSS THE TABLES (decision D-320).
            % rknData's provenance field is .Source, as mcpiTables'; the
            % lower-case .source is gone. Oracle: the field names themselves.
            C = gjToolbox.rknData();
            tc.verifyTrue(isfield(C, 'Source'), '.Source is present');
            tc.verifyFalse(isfield(C, 'source'), '.source is gone');
            tc.verifyClass(C.Source, 'string');
            tc.verifyTrue(isfield(gjToolbox.mcpiTables(8), 'Source'), ...
                'the sibling spells it the same way');
        end

        function tEveryRefusalFiresByName(tc)
            % [CONTRACT] R4: refuse, never degrade. Each of these is accepted
            % by gjToolbox.Options and honoured by gjToolbox.propagate, so
            % silence here would mean integrating something other than what
            % was asked for.
            base = {tRkn.twoBody(), [0 600], tRkn.R0, tRkn.velocity()};
            cases = { ...
                gjToolbox.Options(Step = 60, Events = @(t, r, v) r(1)), ...
                    'gjToolbox:altRkn1210:unsupported'
                gjToolbox.Options(Step = 60, Variational = "params"), ...
                    'gjToolbox:altRkn1210:unsupported'
                gjToolbox.Options(Step = 60, Variational = "stm+params"), ...
                    'gjToolbox:altRkn1210:unsupported'
                gjToolbox.Options(Step = 60, Startup = "seeded"), ...
                    'gjToolbox:altRkn1210:unsupported'
                gjToolbox.Options(Step = 60, MaxForceEvals = 100), ...
                    'gjToolbox:altRkn1210:budget'
                gjToolbox.Options(Step = 60, RelTol = 1e-300, ...
                    AbsTol = 1e-300), 'gjToolbox:altRkn1210:stepFloor'};
            for k = 1:size(cases, 1)
                tc.verifyError(@() gjToolbox.altRkn1210(base{:}, ...
                    cases{k, 1}), cases{k, 2}, sprintf('case %d', k));
            end
            tc.verifyError(@() gjToolbox.altRkn1210(base{1:3}, ...
                [0; 0], 60), 'gjToolbox:altRkn1210:state');
            tc.verifyError(@() gjToolbox.altRkn1210(base{:}, "sixty"), ...
                'gjToolbox:altRkn1210:options');
        end

        function tAVelocityDependentModelIsRefusedOnBothBranches(tc)
            % [CONTRACT] THE CORRECTION D-200 RECORDS. This tableau is a
            % SPECIAL Runge-Kutta-Nystrom - one stage matrix, no stage
            % velocities - so a model reading v cannot be stepped by it, and
            % the refusal is MEASURED on whichever branch the model's
            % gradient mode selects. Both branches are exercised, because a
            % branch no test enters is a branch with no evidence behind it.
            % THE SUPPRESSION COMES FIRST: the fallback warns during
            % CONSTRUCTION, and this test constructs the fallback on purpose.
            warning('off', 'gjToolbox:dynamics:fdGradient');
            restore = onCleanup(@() warning('on', ...
                'gjToolbox:dynamics:fdGradient'));                %#ok<NASGU>
            drag = @(t, r, v) tRkn.pull(t, r, v) - 1e-9 * v;
            withGradient = gjToolbox.Dynamics(drag);
            tc.verifyEqual(withGradient.GradientMode, "finiteDifference", ...
                'the branch this case is meant to take');
            tc.verifyError(@() gjToolbox.altRkn1210(withGradient, ...
                [0 600], tRkn.R0, tRkn.velocity(), 60), ...
                'gjToolbox:altRkn1210:velocityDependent', 'gradient branch');

            bare = gjToolbox.Dynamics(drag, ...
                FiniteDifferenceFallback = false);
            tc.verifyEqual(bare.GradientMode, "none", 'no partials at all');
            tc.verifyError(@() gjToolbox.altRkn1210(bare, [0 600], ...
                tRkn.R0, tRkn.velocity(), 60), ...
                'gjToolbox:altRkn1210:velocityDependent', 'probe branch');

            % AND THE PROBE MUST NOT REFUSE A MODEL THAT IGNORES v: the
            % central difference of such a model is exactly zero, and so is
            % the bitwise comparison. A refusal here would make the whole
            % integrator unreachable.
            clean = gjToolbox.Dynamics(@tRkn.pull, ...
                FiniteDifferenceFallback = false);
            sol = gjToolbox.altRkn1210(clean, [0 600], tRkn.R0, ...
                tRkn.velocity(), 60);
            tc.verifyEqual(height(sol.R), 11, 'the clean model runs');
        end

        function tTheToleranceOptionsAreValidatedWhereTheyAreWritten(tc)
            % [CONTRACT] RelTol and AbsTol are read by this integrator alone,
            % and refused by gjToolbox.Options, which is where they are
            % written. Zero is refused rather than read as "as tight as
            % possible": a controller dividing by it would meet the step
            % floor and report a refusal naming the arc when the fault is in
            % the option set.
            for bad = {0, -1, Inf, NaN, [1e-9 1e-9]}
                tc.verifyError(@() gjToolbox.Options(RelTol = bad{1}), ...
                    'gjToolbox:options:tolerance', ...
                    sprintf('RelTol %s', gjToolbox.valueSummary(bad{1})));
                tc.verifyError(@() gjToolbox.Options(AbsTol = bad{1}), ...
                    'gjToolbox:options:tolerance', ...
                    sprintf('AbsTol %s', gjToolbox.valueSummary(bad{1})));
            end
            % Text is of another class: the engine refuses it (D-332).
            tc.verifyError(@() gjToolbox.Options(RelTol = "tight"), ...
                'gjToolbox:options:badType');
            tc.verifyError(@() gjToolbox.Options(AbsTol = "tight"), ...
                'gjToolbox:options:badType');
            d = gjToolbox.Options.defaults();
            tc.verifyEqual(d.RelTol, 1e-10, 'the documented default');
            tc.verifyEqual(d.AbsTol, 1e-9, 'the documented default');
        end

        function tAStepClippedToANodeIsNeverRefused(tc)
            % [CONTRACT] stepFloor MEANS "NO PROGRESS IS POSSIBLE", and a
            % step clipped to a node always makes progress: it ends on the
            % node by assignment (decision D-306). An unclipped step landing
            % a few ulps short of a node left a remainder below the floor
            % of 16*eps*5400 = 1.9e-11 s, and the run was refused.
            % ORACLE: a model that is exactly zero (error estimate 0, the
            % controller grows by its clamp of 5) except a 1e20 kick at the
            % stage-10 time of chosen attempts (error 6.5e14 at RelTol
            % 1e-15, it shrinks by its clamp of 0.1) - which drives the
            % controller down a path found by replaying its arithmetic, and
            % the exact answer is r0 + v0 t. Measured: path A lands
            % 9.1e-12 s short of 2400 s and the old code refused it; path B
            % takes a clipped step of 5.5e-12 s. Both now finish with the
            % exact state at the exact node times.
            c10 = gjToolbox.rknData().c(10);
            r0 = [7e6; 0; 0];
            v0 = [0; 7.5e3; 0];
            opts = gjToolbox.Options(Step = 600, RelTol = 1e-15);
            paths = { ...
                [0 600; 360 240; 504 96; 561.6 38.39999999999998; ...
                 1175.9999999999998 24.000000000000227; ...
                 1560.0000000000036 239.99999999999636], ...
                [0 600; 0 60; 0 6; 600 600; 660 300; 840 360; 1056 144; ...
                 1560.0000000000023 239.99999999999773]};
            for p = 1:2
                kicked = paths{p};
                marks = kicked(:, 1) + c10 * kicked(:, 2);
                dyn = gjToolbox.Dynamics(@(t, r, ~) tRkn.kick(t, r, marks), ...
                    FiniteDifferenceFallback = false);
                sol = gjToolbox.altRkn1210(dyn, [0 5400], r0, v0, opts);
                what = sprintf('path %d', p);
                tc.verifyEqual(sol.Diagnostics.Steps.Rejected, ...
                    size(kicked, 1), [what ': every kick hit, the path held']);
                tc.verifyEqual(sol.T(:), (0:600:5400).', [what ': nodes']);
                tc.verifyEqual(sol.R(end, :), (r0 + 5400 * v0).', ...
                    'AbsTol', 1e-6, [what ': r0 + v0 t']);
            end
            tc.verifyLessThan(sol.Diagnostics.Steps.Min, 16 * eps * 5400, ...
                'path B took a clipped step below the floor');
        end

        function tTheStepFloorScalesWithTheTimesOfTheArc(tc)
            % [CONTRACT] THE FLOOR IS THE SPACING OF DOUBLES AT THE ARC'S
            % TIMES (decision D-306). At an offset of 1e8 s that spacing is
            % 1.5e-8 s, and a floor of 16*eps*span = 1.9e-11 s let the
            % controller ask for steps that t + h could not represent.
            % ORACLE: the floor the refusal names, against 16*eps*1e8.
            try
                gjToolbox.altRkn1210(tRkn.twoBody(), 1e8 + [0 600], ...
                    tRkn.R0, tRkn.velocity(), gjToolbox.Options(Step = 60, ...
                    RelTol = 1e-300, AbsTol = 1e-300));
                tc.verifyFail('a tolerance of 1e-300 must be refused');
            catch err
                tc.verifyEqual(err.identifier, 'gjToolbox:altRkn1210:stepFloor');
                named = regexp(err.message, 'resolution of (\S+) s', ...
                    'tokens', 'once');
                tc.verifyNotEmpty(named, 'the message names the floor');
                tc.verifyGreaterThanOrEqual(str2double(named{1}), ...
                    0.999 * 16 * eps * 1e8, 'the floor at the arc''s times');
            end
        end

        function tTheBudgetIsRefusedBeforeItIsSpent(tc)
            % [CONTRACT] D-200: gjToolbox.internal.corePlanLayout compares its own
            % prediction against MaxForceEvals, and that prediction is the
            % SUMMED kernel's two evaluations per step - eight times short of
            % this method's 17. The refusal must therefore come from the
            % integrator, and it must come BEFORE the step is spent.
            cap = 500;
            try
                gjToolbox.altRkn1210(tRkn.twoBody(), [0 5400], tRkn.R0, ...
                    tRkn.velocity(), gjToolbox.Options(Step = 60, ...
                    MaxForceEvals = cap));
                tc.verifyFail('the cap must be refused');
            catch err
                tc.verifyEqual(err.identifier, ...
                    'gjToolbox:altRkn1210:budget');
                spent = regexp(err.message, '(\d+) have been spent', ...
                    'tokens', 'once');
                tc.verifyNotEmpty(spent, 'the message names what was spent');
                tc.verifyLessThanOrEqual(str2double(spent{1}), cap, ...
                    'nothing past the cap was spent when it was raised');
            end
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'precision'})

        function tTheStateTransitionMatrixMatchesTheSummedKernel(tc)
            % [PRECISION] TWO KERNELS, ONE Phi. The variational columns are
            % carried by the same stages as the trajectory, which is only
            % sound because a model this integrator accepts has Gv = 0 - so
            % its extended system is velocity-independent too (decision
            % D-200). Measured 8.7e-12 relative against the summed kernel
            % over 2400 s; asserted at 1e-9.
            opts = gjToolbox.Options(Order = 8, Step = 60, ...
                Variational = "stm", RelTol = 1e-12);
            mine = gjToolbox.altRkn1210(tRkn.twoBody(), [0 2400], ...
                tRkn.R0, tRkn.velocity(), opts);
            ref = gjToolbox.propagate(tRkn.twoBody(), [0 2400], ...
                tRkn.R0, tRkn.velocity(), opts);
            P1 = mine.stm(0, 2400);
            P2 = ref.stm(0, 2400);
            tc.verifyEqual(size(P1), [6 6], 'shape');
            tc.verifyLessThan(max(abs(P1 - P2) ./ max(abs(P2), 1e-6), ...
                [], 'all'), 1e-9, 'Phi against the summed kernel');
            tc.verifyEqual(mine.Diagnostics.CondPhi.Final, ...
                ref.Diagnostics.CondPhi.Final, 'RelTol', 1e-6, ...
                'cond(Phi) agrees too');
        end

        function tPhiIsSymplecticAndUnitDeterminant(tc)
            % [PRECISION] THE TWO IDENTITIES A TRANSITION MATRIX OF A
            % CONSERVATIVE FIELD MUST SATISFY, and neither is asserted
            % anywhere in the arithmetic that produces it - so they are
            % evidence about the columns rather than a restatement of them.
            % Measured: det - 1 = 1.4e-14 and a symplectic defect of 1.8e-12,
            % against the summed kernel's 8.5e-12 and 3.5e-8 on the same arc.
            opts = gjToolbox.Options(Order = 8, Step = 60, ...
                Variational = "stm", RelTol = 1e-12);
            sol = gjToolbox.altRkn1210(tRkn.twoBody(), [0 2400], ...
                tRkn.R0, tRkn.velocity(), opts);
            Phi = sol.stm(0, 2400);
            tc.verifyEqual(det(Phi), 1, 'AbsTol', 1e-10, 'det(Phi)');
            J = [zeros(3), eye(3); -eye(3), zeros(3)];
            tc.verifyLessThan(max(abs(Phi.' * J * Phi - J), [], 'all'), ...
                1e-9, 'the symplectic defect of Phi');
        end

        function tTheArcIsAsAccurateAtAnOffsetOf1e8Seconds(tc)
            % [PRECISION] EPOCH INVARIANCE (decision D-306). Two-body
            % physics does not read t, so the same arc 1e8 s from the epoch
            % must be as accurate as at 0. It was not: the state was stepped
            % by h while t rounded to the spacing of doubles, 1.5e-8 s there.
            % ORACLE: gjToolbox.referenceKepler over the arc's own span.
            % Measured at RelTol 1e-13, 5400 s: reporting step 5400 s, 3.1e-8
            % m (old code 9.6e-5 m) against 2.8e-8 m at offset 0; step 600
            % s, 1.9e-8 m (old 3.6e-5 m) against 2.1e-8 m. Asserted at 1e-6
            % m: thirty times the healthy figure, 36 below the defect.
            for h = [5400 600]
                opts = gjToolbox.Options(Order = 8, Step = h, ...
                    RelTol = 1e-13, AbsTol = 1e-13);
                sol = gjToolbox.altRkn1210(tRkn.twoBody(), 1e8 + [0 5400], ...
                    tRkn.R0, tRkn.velocity(), opts);
                truth = gjToolbox.referenceKepler(tRkn.R0, tRkn.velocity(), ...
                    sol.T(end) - sol.T(1), tRkn.Mu);
                tc.verifyLessThan(norm(sol.R(end, :).' - truth(:)), 1e-6, ...
                    sprintf('end error at offset 1e8 s, step %g s', h));
            end
        end

        function tTheLocalErrorEstimateIsInMetresAndReal(tc)
            % [PRECISION] Diagnostics.LteMax MEANS THE SAME THING HERE AS IN
            % gjToolbox.propagate - the largest position error estimate of a
            % step, in metres - and not the dimensionless number the step
            % control reads. gjToolbox.altStormerCowell reports NaN because
            % it has no error constants of its own; this method carries its
            % estimate by construction, so a NaN here would be a defect.
            sol = tRkn.circular([0 5400], 60, RelTol = 1e-12);
            d = sol.Diagnostics;
            tc.verifyTrue(isfinite(d.LteMax) && d.LteMax > 0, ...
                'a real estimate, not NaN');
            tc.verifyLessThanOrEqual(d.LteMean, d.LteMax, 'mean <= max');
            % A METRE IS A METRE: the estimate must be far below the arc's
            % own agreement with the truth, and far above zero. Measured
            % 8.6e-12 m per step against a 3.0e-6 m one-day error.
            tc.verifyLessThan(d.LteMax, 1e-6, 'per step, in metres');
        end
    end

    % =====================================================================

    methods (Test, TestTags = {'cost'})
        % D-328: deterministic cost laws, out of the Full-only tier.
        function tTheCostPerAcceptedStepIsSeventeen(tc)
            % [COST] THE STAGE COUNT, MEASURED RATHER THAN DECLARED. 17 per
            % accepted step - 16 stages plus the acceleration at the node
            % reached, which is the next step's first stage and the row this
            % integrator reports - and 16 per rejected one. A method that
            % silently stopped re-using the cached first stage would cost 18
            % and still pass every accuracy test in this file.
            sol = tRkn.circular([0 5400], 60, RelTol = 1e-11);
            d = sol.Diagnostics;
            tc.verifyEqual(d.Steps.Rejected, 0, 'a smooth arc rejects none');
            % Plus one for the initial node's acceleration, and one for the
            % velocity probe that cleared the model before the run.
            tc.verifyEqual(d.ForceEvals.total, 17 * d.Steps.Taken + 2, ...
                'force evaluations against the stage count');
        end

        function tTheCrossoverAgainstTheSummedKernelIsWhereItIsClaimed(tc)
            % [COST] IN FORCE EVALUATIONS, BOTH SIDES MEASURED IN THIS RUN,
            % and the claim is a RATIO and a direction rather than a time.
            % L8's crossover: the summed kernel wins on a circular orbit,
            % this method wins on an eccentric one.
            %
            % Measured on Tier A, at the accuracy each pair reaches:
            %   circular, 5400 s   GJ8 258 evals for 9.1e-8 m
            %                      RKN 1532 evals for 7.0e-8 m     GJ8 5.9x
            %   e = 0.7, one period
            %                      GJ8 2537 evals for 3.1e-4 m
            %                      RKN 779 evals for 1.1e-4 m      RKN 3.3x
            % Asserted with a margin of 2 on each side: the direction is the
            % claim, the exact ratio is a machine's.
            circGj = gjToolbox.propagate(tRkn.twoBody(), [0 5400], ...
                tRkn.R0, tRkn.velocity(), ...
                gjToolbox.Options(Order = 8, Step = 60));
            circRkn = tRkn.circular([0 5400], 60, RelTol = 1e-11);
            truth = gjToolbox.referenceKepler(tRkn.R0, tRkn.velocity(), ...
                5400, tRkn.Mu);
            gjErr = norm(circGj.R(end, :).' - truth(:));
            rknErr = norm(circRkn.R(end, :).' - truth(:));
            tc.verifyLessThan(rknErr, 10 * gjErr, ...
                'the two must be at comparable accuracy to be compared');
            ratio = circRkn.Diagnostics.ForceEvals.total / ...
                circGj.Diagnostics.ForceEvals.total;
            tc.verifyGreaterThan(ratio, 2, sprintf( ...
                'circular: the summed kernel must win, ratio %.2f', ratio));

            [r0, v0, period] = tRkn.eccentricState();
            eccRkn = tRkn.eccentric(period / 16, RelTol = 1e-11, ...
                AbsTol = 1e-6);
            eccGj = gjToolbox.propagate(tRkn.twoBody(), [0 period], ...
                r0, v0, gjToolbox.Options(Order = 8, ...
                Step = period / 1234));
            eccTruth = gjToolbox.referenceKepler(r0, v0, period, tRkn.Mu);
            rknEcc = norm(eccRkn.R(end, :).' - eccTruth(:));
            gjEcc = norm(eccGj.R(end, :).' - eccTruth(:));
            tc.verifyLessThan(rknEcc, gjEcc, ...
                'and this method must be the more accurate of the two');
            eccRatio = eccGj.Diagnostics.ForceEvals.total / ...
                eccRkn.Diagnostics.ForceEvals.total;
            tc.verifyGreaterThan(eccRatio, 1.5, sprintf( ...
                'eccentric: this method must win, ratio %.2f', eccRatio));
        end
    end

    % =====================================================================
    methods (Static)

        function a = pull(~, r, ~)
            %PULL Two-body acceleration, as a bare handle: no v anywhere.
            a = -tRkn.Mu * r ./ vecnorm(r) .^ 3;
        end

        function dyn = twoBody()
            %TWOBODY The shipped reference model, with analytic gradients.
            dyn = gjToolbox.referenceTwoBody(tRkn.Mu);
        end

        function a = kick(t, r, marks)
            %KICK Zero, except 1e20 at the listed stage times (D-306).
            a = zeros(size(r));
            if any(abs(t - marks) <= 1e-9)
                a(:) = 1e20;
            end
        end

        function v0 = velocity()
            %VELOCITY The circular speed at tRkn.R0, from the fixture.
            v0 = fixtures.circular().V0;
        end

        function sol = circular(tspan, h, varargin)
            %CIRCULAR One run on the circular orbit, options by name.
            %   THE PAIRS ARE QUOTED, NOT name=value: MATLAB requires
            %   name=value arguments to come last, and varargin{:} follows
            %   them here.
            opts = gjToolbox.Options('Order', 8, 'Step', h, varargin{:});
            sol = gjToolbox.altRkn1210(tRkn.twoBody(), tspan, tRkn.R0, ...
                tRkn.velocity(), opts);
        end

        function [r0, v0, period] = eccentricState()
            %ECCENTRICSTATE Perigee state and period of the e = 0.7 orbit.
            s = fixtures.eccentricState();
            r0 = s.R0;
            v0 = s.V0;
            period = s.Period;
        end

        function period = periodOf()
            %PERIODOF The e = 0.7 orbit's period, s.
            [~, ~, period] = tRkn.eccentricState();
        end

        function sol = eccentric(h, varargin)
            %ECCENTRIC One period of the e = 0.7 orbit, options by name.
            [r0, v0, period] = tRkn.eccentricState();
            opts = gjToolbox.Options('Order', 8, 'Step', h, ...
                'OutputSelection', "final", varargin{:});
            sol = gjToolbox.altRkn1210(tRkn.twoBody(), [0 period], r0, ...
                v0, opts);
        end
    end
end
