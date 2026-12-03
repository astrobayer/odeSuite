classdef tGjPropagate < matlab.unittest.TestCase
%TGJPROPAGATE End-to-end tests for the toolbox's single point of access.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    an identity that must hold for all inputs in a set
%     [CONTRACT]    the documented interface: shapes, identifiers, gate rules
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [SPEED]       cost, in force evaluations first and seconds second
%     [REGRESSION]  frozen fixture comparison
%
%   THE STATE-TRANSITION IDENTITIES LIVE HERE, and not in tVariational,
%   because they need a propagator. Phi(t,t) = I, the composition rule, the
%   inverse, symplecticity and agreement with finite differences of the
%   propagated trajectory are statements about an ARC, and writing them
%   against a mock would have made tVariational a second untested copy of
%   this driver.
%
%   WITH ANALYTIC GRADIENTS THE TOLERANCES ARE TIGHT (decision Q2): 1e-12
%   and not 1e-6. A finite-differenced gradient caps the state transition
%   matrix at about 1e-8, so a loose tolerance here would hide a real sign
%   error behind the fallback's own noise.
%
%   SYNTAX
%     results = runtests('tGjPropagate')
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
%     Symplecticity is the strongest single check available: Phi'*J*Phi = J
%     holds for the true flow of any Hamiltonian system and is preserved by
%     no accident of implementation.
%
%   EXAMPLE
%     runtests('tGjPropagate', 'Tag', 'precision')
%
%   See also GJTOOLBOX.PROPAGATE, GJTOOLBOX.SOLUTION, GJTOOLBOX.PLAN.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-11 08:00 UTC by Claude Opus 5 (Anthropic).

    properties (Constant)
        Mu = 3.986004418e14;
        R0 = [6.878e6; 0; 0];
    end

    properties (TestParameter)
        convOrder = {4, 6, 8, 10, 12};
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

        function tFourCallSignatures(tc)
            % [UNIT] A bare handle, a step, an option set, a source.
            mu = tGjPropagate.Mu;
            handle = @(t, r, v) -mu .* r ./ norm(r) .^ 3;
            v0 = tGjPropagate.velocity();
            opts = gjToolbox.Options(Order = 8, Step = 60);

            warning('off', 'gjToolbox:dynamics:fdGradient');
            restore = onCleanup(@() warning('on', ...
                'gjToolbox:dynamics:fdGradient'));                %#ok<NASGU>

            a = gjToolbox.propagate(handle, [0 600], ...
                tGjPropagate.R0, v0, opts);
            b = gjToolbox.propagate(gjToolbox.referenceTwoBody(mu), ...
                [0 600], tGjPropagate.R0, v0, opts);
            c = gjToolbox.propagate( ...
                gjToolbox.Dynamics(gjToolbox.referenceTwoBody(mu)), ...
                [0 600], tGjPropagate.R0, v0, 60);

            tc.verifyClass(a, 'gjToolbox.Solution');
            tc.verifyEqual(b.R(end, :), c.R(end, :), 'RelTol', 1e-12);
            tc.verifyEqual(a.R(end, :), b.R(end, :), 'RelTol', 1e-6);
        end

        function tHarmonicOscillatorIsExact(tc)
            % [UNIT] The cheapest possible end-to-end accuracy claim.
            omega = 1.7;
            src = gjToolbox.referenceOscillator(omega);
            opts = gjToolbox.Options(Order = 8, Step = 0.01);
            r0 = [1; -0.5; 0.25];
            v0 = [0; 0.3; -0.2];
            sol = gjToolbox.propagate(src, [0 10], r0, v0, opts);
            truth = gjToolbox.referenceTruthOscillator(omega, r0, v0, 10);
            tc.verifyEqual(sol.R(end, :).', truth, 'RelTol', 1e-12);
        end

        function tBackwardArcWorks(tc)
            % [UNIT] A negative step, end to end.
            opts = gjToolbox.Options(Order = 8, Step = -60);
            sol = gjToolbox.propagate(gjToolbox.referenceTwoBody(), ...
                [0 -3600], tGjPropagate.R0, tGjPropagate.velocity(), opts);
            truth = gjToolbox.referenceKepler(tGjPropagate.R0, ...
                tGjPropagate.velocity(), -3600, tGjPropagate.Mu);
            % 1e-10. The truncation error of an order-8 arc at h = 60
            % over an hour is 4.6e-12 in the mirror, forward and backward
            % alike, and 1.8e-11 here. The claim this test makes is about
            % the SIGN of the step working end to end, not about the last
            % digit of a number two other tests already measure.
            tc.verifyEqual(sol.R(end, :).', truth, 'RelTol', 1e-10);
        end

        function tOutputTimesAreInterpolated(tc)
            % [UNIT] Output times are evaluated as the run passes them and
            %   kept whatever the output selection keeps (D-190). They used
            %   to be range-checked and read by nothing, and this test used
            %   to test eval instead. The answer is eval's to the bit where
            %   there is a history to ask eval, and eval agrees with Kepler.
            %   The times are in the caller's order, one inside the
            %   startup's nodes, one between nodes and one the last node.
            tq = [3000, 120, 1234.5, 600, 3600];
            model = gjToolbox.referenceTwoBody();
            run = @(selection) gjToolbox.propagate(model, [0 3600], ...
                tGjPropagate.R0, tGjPropagate.velocity(), ...
                gjToolbox.Options(Order = 8, Step = 60, OutputTimes = tq, ...
                OutputSelection = selection));
            full = run("all");
            [r, v, a] = full.eval(tq);
            truth = gjToolbox.referenceKepler(tGjPropagate.R0, ...
                tGjPropagate.velocity(), [600, 1234.5, 3000], tGjPropagate.Mu);
            tc.verifyEqual(r([4 3 1], :).', truth, 'RelTol', 1e-10);
            for selection = {"all", "final", "nodes", [0 60]}
                sol = run(selection{1});
                what = mat2str(selection{1});
                tc.verifyEqual(sol.Output.T, tq(:), 'AbsTol', 0, what);
                tc.verifyEqual([sol.Output.R, sol.Output.V, sol.Output.A], ...
                    [r, v, a], 'AbsTol', 0, what);
            end
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'property'})

        function tEndToEndOrderOfConvergence(tc, convOrder)
            % [PROPERTY] order+2, through the whole driver.
            cases = containers.Map({4, 6, 8, 10, 12}, ...
                {{3600, [120 90 60]}, {3600, [90 60 45]}, ...
                 {3600, [120 90 60]}, {3600, [180 120]}, ...
                 {86400, [240 180 120]}});
            spec = cases(convOrder);
            T = spec{1};
            hs = spec{2};
            truth = gjToolbox.referenceKepler(tGjPropagate.R0, ...
                tGjPropagate.velocity(), T, tGjPropagate.Mu);
            errs = zeros(1, numel(hs));
            steps = zeros(1, numel(hs));
            for k = 1:numel(hs)
                N = round(T / hs(k));
                steps(k) = T / N;
                opts = gjToolbox.Options(Order = convOrder, ...
                    Step = steps(k), OutputSelection = "final");
                sol = gjToolbox.propagate(gjToolbox.referenceTwoBody(), ...
                    [0 T], tGjPropagate.R0, tGjPropagate.velocity(), opts);
                errs(k) = norm(sol.R(end, :).' - truth) / ...
                    norm(tGjPropagate.R0);
            end
            slopes = log(errs(1:end - 1) ./ errs(2:end)) ./ ...
                log(steps(1:end - 1) ./ steps(2:end));
            tc.verifyEqual(mean(slopes), convOrder + 2, 'AbsTol', 0.3, ...
                sprintf('order %d: slope %.2f', convOrder, mean(slopes)));
        end

        function tStateTransitionIdentities(tc)
            % [PROPERTY] Phi(t,t) = I, composition, and the inverse.
            sol = tGjPropagate.withStm();
            n = 3;
            tc.verifyEqual(sol.stm(1200, 1200), eye(2 * n), ...
                'AbsTol', 1e-12);
            P20 = sol.stm(0, 2400);
            P10 = sol.stm(0, 1200);
            P21 = sol.stm(1200, 2400);
            tc.verifyEqual(P21 * P10, P20, 'RelTol', 1e-10, ...
                'the composition rule fails');
            tc.verifyEqual(sol.stm(2400, 0), inv(P20), 'RelTol', 1e-9);
        end

        function tSymplecticity(tc)
            % [PROPERTY] Phi'*J*Phi = J for two-body motion.
            %   The strongest single check available: it holds for the true
            %   flow of any Hamiltonian system and is preserved by no
            %   accident of implementation.
            % TWO STEP SIZES, BECAUSE THE NUMBER ALONE SAYS NOTHING.
            % The residual is the method's TRUNCATION error in the
            % variational columns, not a roundoff floor, so a single
            % threshold is a statement about one step size and about
            % nothing else. Measured in tools/python/gj_kernel_mirror,
            % which reproduces the MATLAB figure to every digit:
            %   order  8, h = 60, 40 steps   2.550e-08
            %   order 10, h = 60, 40 steps   1.004e-09
            %   order 12, h = 60, 40 steps   3.906e-11
            %   order  8, h = 30, 80 steps   1.931e-11
            % Halving the step improves it by 1320, which is 2^10.4 for a
            % method of order+2 = 10 - and THAT is the statement worth
            % asserting. An earlier 1e-10 asserted the order-12 figure of
            % an order-8 run and was never reachable.
            n = 3;
            J = [zeros(n), eye(n); -eye(n), zeros(n)];
            residual = @(sol) norm(sol.stm(0, 2400).' * J * ...
                sol.stm(0, 2400) - J, 'fro') / norm(J, 'fro');
            coarse = residual(tGjPropagate.withStm(60));
            fine = residual(tGjPropagate.withStm(30));
            tc.verifyLessThan(coarse, 1e-7, sprintf( ...
                'symplecticity residual %.3e at h = 60', coarse));
            tc.verifyLessThan(fine / coarse, 1e-2, sprintf( ...
                ['halving the step improved symplecticity only by %.3g ' ...
                 '(%.3e against %.3e); the columns are not converging ' ...
                 'at the method''s order'], coarse / fine, fine, coarse));
        end

        function tStmMatchesFiniteDifferences(tc)
            % [PROPERTY] Against central differences of the PROPAGATED
            %   trajectory, to eight digits, all six columns and both halves
            %   of each - L3.3's figure (D-196). The gradients are analytic,
            %   so a loose tolerance would hide a real sign error.
            % THE PERTURBATION IS 1 m AND 1e-3 m/s, AND LARGER IS BETTER HERE.
            % Measured on Tier A, the worst relative agreement at h = 60 s is
            % 5.3e-10 at 1 m, 9.0e-9 at 0.1 m, 9.0e-8 at 1e-2 m and 3.8e-5 at
            % 1e-4 m: down to 1 m the limit is the difference's roundoff -
            % final positions of 7e6 m carrying the startup's convergence
            % tolerance - and not its curvature. So 1e-8 holds at 1 m with a
            % margin of 19, and could not at the 1e-2 m this test used, which
            % is why it asserted 1e-6.
            sol = tGjPropagate.withStm();
            Phi = sol.stm(0, 2400);
            v0 = tGjPropagate.velocity();
            opts = gjToolbox.Options(Order = 8, Step = 60, ...
                OutputSelection = "final");
            steps = [1, 1, 1, 1e-3, 1e-3, 1e-3];
            for j = 1:6
                d = zeros(6, 1);
                d(j) = steps(j);
                plus = gjToolbox.propagate(gjToolbox.referenceTwoBody(), ...
                    [0 2400], tGjPropagate.R0 + d(1:3), v0 + d(4:6), opts);
                minus = gjToolbox.propagate(gjToolbox.referenceTwoBody(), ...
                    [0 2400], tGjPropagate.R0 - d(1:3), v0 - d(4:6), opts);
                column = [plus.R(end, :).' - minus.R(end, :).'; ...
                    plus.V(end, :).' - minus.V(end, :).'] / (2 * steps(j));
                tc.verifyEqual(column, Phi(:, j), 'RelTol', 1e-8, ...
                    sprintf('d [r;v](T) / d x0(%d)', j));
            end
        end

        function tEpochInvariance(tc)
            % [PRECISION] The end-to-end regression for F-01 and F-03.
            %   The same arc at epoch 0 and at MJD 61070 must agree to the
            %   roundoff floor. Absolute time never enters an expression
            %   with a step, so the two are BIT-IDENTICAL.
            v0 = tGjPropagate.velocity();
            a = gjToolbox.propagate(gjToolbox.referenceTwoBody(), ...
                [0 3600], tGjPropagate.R0, v0, ...
                gjToolbox.Options(Order = 8, Step = 60));
            b = gjToolbox.propagate(gjToolbox.referenceTwoBody(), ...
                [0 3600], tGjPropagate.R0, v0, ...
                gjToolbox.Options(Order = 8, Step = 60, ...
                Epoch = datetime(2026, 3, 1)));
            tc.verifyEqual(b.R, a.R, 'AbsTol', 0, ...
                'a real epoch changed the trajectory');
            tc.verifyEqual(b.V, a.V, 'AbsTol', 0);
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'contract'})

        function tAnUndeclaredDiscontinuityIsFlaggedAndADeclaredOneIsNot(tc)
            % [CONTRACT] L9.4 item 10, the monitor's half (D-193). A step of
            %   1e-6 m/s^2 at 1800 s is flagged once, at the node it starts
            %   at, with the warning - and not at all when the source
            %   declares it. The monitor used to flag nothing, ever.
            mu = tGjPropagate.Mu;
            v0 = [0; sqrt(mu / 6.878e6); 0];
            accel = @(t, R, V) -mu .* R ./ vecnorm(R) .^ 3 + ...
                (t >= 1800) * [1e-6; 0; 0];
            opts = gjToolbox.Options(Order = 8, Step = 60);
            build = @(src) gjToolbox.Dynamics(src, ValidateGradient = false, ...
                FiniteDifferenceFallback = false);
            undeclared = build(gjToolbox.FunctionHandleSource(accel, ...
                StateSize = 3));
            sol = tc.verifyWarning(@() gjToolbox.propagate(undeclared, ...
                [0 3600], tGjPropagate.R0, v0, opts), ...
                'gjToolbox:propagate:discontinuity');
            tc.verifyEqual(sol.Diagnostics.DiscontinuitiesFlagged, 1);
            tc.verifyEqual(sol.Diagnostics.DiscontinuityTimes, 1800);
            declared = build(gjToolbox.FunctionHandleSource(accel, ...
                StateSize = 3, Breakpoints = 1800));
            sol = tc.verifyWarningFree(@() gjToolbox.propagate(declared, ...
                [0 3600], tGjPropagate.R0, v0, opts));
            tc.verifyEqual(sol.Diagnostics.DiscontinuitiesFlagged, 0);
            tc.verifyEmpty(sol.Diagnostics.DiscontinuityTimes);
        end

        function tAnEccentricArcIsNotFlagged(tc)
            % [CONTRACT] Why the monitor needs two ratios (D-194). On a smooth
            %   two-body arc of e = 0.5 at order 14 and h = 240 s the highest
            %   difference swings far over an orbit: its ratio to the median
            %   of the 8 before reaches 255, and its step-to-step ratio 13.6
            %   elsewhere - but never both at once, which only a step does.
            mu = tGjPropagate.Mu;
            rp = 6.878e6;
            e = 0.5;
            period = 2 * pi * sqrt((rp / (1 - e)) ^ 3 / mu);
            span = [0 round(1.5 * period / 240) * 240];
            sol = tc.verifyWarningFree(@() gjToolbox.propagate( ...
                gjToolbox.referenceTwoBody(mu), span, [rp; 0; 0], ...
                [0; sqrt(mu / rp * (1 + e)); 0], ...
                gjToolbox.Options(Order = 14, Step = 240, ...
                OutputSelection = "final")));
            tc.verifyEqual(sol.Diagnostics.DiscontinuitiesFlagged, 0);
        end

        function tASmoothJ2DayIsNotFlagged(tc)
            % [CONTRACT] L4's other half: no flag on a smooth J2 arc over one
            %   day (D-193), where the highest difference's ratio to its
            %   trailing median peaks at 2.25 against a threshold of 10.
            mu = tGjPropagate.Mu;
            sol = tc.verifyWarningFree(@() gjToolbox.propagate( ...
                gjToolbox.referenceJ2(), [0 86400], tGjPropagate.R0, ...
                [0; sqrt(mu / 6.878e6); 0], ...
                gjToolbox.Options(Order = 8, Step = 60, ...
                OutputSelection = "final")));
            tc.verifyEqual(sol.Diagnostics.DiscontinuitiesFlagged, 0);
        end

        function tForceEvaluationTotalsAreExact(tc)
            % [CONTRACT] startup + 2N under PECE, exactly.
            opts = gjToolbox.Options(Order = 8, Step = 60, ...
                CorrectorIters = 1);
            sol = gjToolbox.propagate(gjToolbox.referenceTwoBody(), ...
                [0 3600], tGjPropagate.R0, tGjPropagate.velocity(), opts);
            phases = sol.Diagnostics.ForceEvals.byPhase;
            % STEPPED NODES, NOT NODES. The solution reports the startup's
            % own converged nodes as part of the arc (decision D-56), and
            % those cost startup evaluations, not a predictor and a
            % corrector each. Counting them here would assert the wrong
            % identity and pass only while the arc was missing its head.
            steps = numel(sol.T) - sol.Diagnostics.StartupNodes;
            tc.verifyEqual(phases.predictor, steps);
            tc.verifyEqual(phases.corrector, steps);
            tc.verifyGreaterThan(phases.startup, 0);
            tc.verifyEqual(sol.Diagnostics.ForceEvals.total, ...
                phases.startup + phases.predictor + phases.corrector);
        end

        function tIncommensurateSpanErrorsBeforeAnyEvaluation(tc)
            % [CONTRACT] Delegated to the planner, asserted end to end.
            src = mockDynamicsSource(Accel = @(t, R, V) -R);
            log = src.Log;
            % WRAPPED WITH THE FALLBACK OFF rather than handed to propagate
            % raw. The mock declares no gradient, so the adapter propagate
            % would build for it warns gjToolbox:dynamics:fdGradient, and
            % that identifier lands in the gate's warning inventory and
            % turns the whole run not-green. This test asks for no
            % gradient at all, so it says so. The refusal under test is
            % the planner's and is reached either way.
            dyn = gjToolbox.Dynamics(src, ...
                FiniteDifferenceFallback = false);
            opts = gjToolbox.Options(Order = 8, Step = 7);
            tc.verifyError(@() gjToolbox.propagate(dyn, [0 86400], ...
                [1; 0; 0], [0; 0; 0], opts), ...
                'gjToolbox:grid:incommensurate');
            tc.verifyEqual(log.Accels, 0);
        end

        function tMismatchedStateIsRefused(tc)
            % [CONTRACT] r0 and v0 must agree.
            tc.verifyError(@() gjToolbox.propagate( ...
                gjToolbox.referenceTwoBody(), [0 600], [1; 2; 3], ...
                [1; 2]), 'gjToolbox:propagate:state');
        end

        function tAnEmptyStateIsRefusedByName(tc)
            % [CONTRACT] No state, no arc, and the error says so (D-285).
            %   Measured before: gjToolbox:startup:noConvergence from inside
            %   the run, with the advice to halve the step.
            tc.verifyError(@() gjToolbox.propagate( ...
                gjToolbox.referenceTwoBody(), [0 600], [], [], 60), ...
                'gjToolbox:propagate:state');
        end

        function tABreakpointOutsideTheSpanDoesNotMoveTheArc(tc)
            % [CONTRACT] The run's span is the caller's (D-279).
            %   ORACLE: the same run with only the breakpoint inside the
            %   span declared, to the bit, both ways. A source declaring a
            %   day's bucket edges for a shorter arc is legitimate; the edges
            %   the arc never reaches used to become boundaries the stepper
            %   ran to. Measured before: [0 5400] declaring 9000 s ended at
            %   9000 s with 151 rows, not 91, and [5400 0] declaring -600 s
            %   ended at -600 s.
            [r0, v0] = tGjPropagate.stepTruth(0);
            [r1, v1] = tGjPropagate.stepTruth(5400);
            runs = {[0 5400], r0, v0, 60; [5400 0], r1, v1, -60};
            for k = 1:2
                [span, r, v, h] = runs{k, :};
                opts = gjToolbox.Options(Order = 8, Step = h);
                wide = gjToolbox.propagate(tGjPropagate.stepSource( ...
                    [-600 1800 9000]), span, r, v, opts);
                only = gjToolbox.propagate(tGjPropagate.stepSource(1800), ...
                    span, r, v, opts);
                tc.verifyEqual(wide.T([1 end]).', span, 'AbsTol', 0);
                tc.verifyEqual(numel(wide.T), 91);
                tc.verifyEqual(wide.R, only.R, 'AbsTol', 0, ...
                    'an out-of-span breakpoint changed the arc');
            end
        end

        function tATspanOfOutputTimesIsRefusedAndRedirected(tc)
            % [CONTRACT] ode113 reads a longer tspan as output times; here
            %   tspan is the arc's two ends and the output times are an
            %   option. The refusal names this function and the option,
            %   not the planner's size check (decision D-254).
            two = gjToolbox.referenceTwoBody();
            f = @() gjToolbox.propagate(two, 0:60:600, ...
                tGjPropagate.R0, tGjPropagate.velocity());
            tc.verifyError(f, 'gjToolbox:propagate:tspan');
            try
                f();
            catch ME
                tc.verifyTrue(contains(ME.message, 'OutputTimes'), ...
                    ME.message);
            end
            tc.verifyError(@() gjToolbox.propagate(two, 600, ...
                tGjPropagate.R0, tGjPropagate.velocity()), ...
                'gjToolbox:propagate:tspan');
        end

        function tReportNamesEveryDiagnostic(tc)
            % [CONTRACT] ONE call that tells a user whether to trust a run.
            sol = gjToolbox.propagate(gjToolbox.referenceTwoBody(), ...
                [0 3600], tGjPropagate.R0, tGjPropagate.velocity(), ...
                gjToolbox.Options(Order = 8, Step = 60));
            text = sol.report();
            for token = ["order", "force evaluations", "local error", ...
                    "contraction", "startup", "wall time"]
                tc.verifyTrue(contains(text, token), sprintf( ...
                    'the report does not mention "%s"', token));
            end
        end

        function tStmIsRefusedWhenNotPropagated(tc)
            % [CONTRACT] A run that carried no columns says so.
            sol = gjToolbox.propagate(gjToolbox.referenceTwoBody(), ...
                [0 600], tGjPropagate.R0, tGjPropagate.velocity(), ...
                gjToolbox.Options(Order = 8, Step = 60));
            tc.verifyError(@() sol.stm(0, 600), ...
                'gjToolbox:solution:noStm');
        end

        function tAnInterpolateBreakpointCostsNothingAndChangesNothing(tc)
            % [CONTRACT] A continuous boundary carries the table (D-163).
            %   It used to crash the run at the boundary, 337 evaluations in:
            %   propagate asked coreReseed for "interpolate" without the new
            %   grid that mode needs. At an unchanged step the interpolant
            %   through the stored nodes IS the stored window, so the run
            %   that declares the boundary is the run that does not, to the
            %   bit and to the evaluation.
            acc = @(t, R, V) -tGjPropagate.Mu .* R ./ vecnorm(R) .^ 3;
            opts = gjToolbox.Options(Order = 8, Step = 60);
            arc = @(src) gjToolbox.propagate(gjToolbox.Dynamics(src, ...
                FiniteDifferenceFallback = false), [0 7200], ...
                tGjPropagate.R0, tGjPropagate.velocity(), opts);
            plain = arc(mockDynamicsSource(Accel = acc));
            marked = arc(mockDynamicsSource(Accel = acc, ...
                Breakpoints = 3600, BreakpointKinds = "interpolate"));
            tc.verifyEqual(marked.Plan.Breakpoints.ReseedMode, "interpolate");
            tc.verifyEqual(marked.R, plain.R, 'AbsTol', 0);
            tc.verifyEqual(marked.V, plain.V, 'AbsTol', 0);
            tc.verifyEqual(marked.Diagnostics.ForceEvals.total, ...
                plain.Diagnostics.ForceEvals.total);
            tc.verifyEqual(marked.Plan.BudgetEstimate.Total, ...
                plain.Plan.BudgetEstimate.Total);
        end

        function tEachBoundaryIsReseededTheWayItsBreakpointSays(tc)
            % [CONTRACT] The mode of the breakpoint AT THE NODE (D-163).
            %   Modes used to be paired with boundaries by POSITION after the
            %   boundaries were filtered and re-sorted by node. On a backward
            %   arc that reverses them, and a breakpoint the startup already
            %   covers shifts every later one; both happen here. A restart is
            %   read from where its startup's Runge-Kutta half-steps fell -
            %   the only evaluations off the 60 s nodes - which must be at the
            %   centred startup around 0 and forward of -1800, and nowhere
            %   near the interpolate boundary at -5400.
            src = mockDynamicsSource( ...
                Accel = @(t, R, V) -tGjPropagate.Mu .* R ./ vecnorm(R) .^ 3, ...
                Breakpoints = [-120 -1800 -5400], ...
                BreakpointKinds = ["interpolate", "restart", "interpolate"]);
            dyn = gjToolbox.Dynamics(src, FiniteDifferenceFallback = false);
            sol = gjToolbox.propagate(dyn, [0 -7200], tGjPropagate.R0, ...
                tGjPropagate.velocity(), gjToolbox.Options(Order = 8, ...
                Step = -60));
            tc.verifyEqual(sol.T([1 end]).', [0 -7200], 'AbsTol', 0);
            t = src.Log.Times;
            % OFF-NODE BY A MEANINGFUL AMOUNT, not by exact equality. A
            % Runge-Kutta half-step sits 30 s from a node; a breakpoint's
            % side nudge sits four ulp from one, about 1e-12 s (D-218).
            % mod(t, 60) ~= 0 cannot tell those apart and counted the
            % nudged samples as half-steps. The threshold below is six
            % orders of magnitude above the nudge and seven below a half
            % step, so it separates the two categories by a wider margin
            % than exact arithmetic ever did.
            offNode = abs(t - 60 * round(t / 60));
            halfSteps = t(offNode > 1e-6);
            inStartup = halfSteps >= -240 & halfSteps <= 240;
            atRestart = halfSteps <= -1800 & halfSteps >= -1800 - 8 * 60;
            tc.verifyTrue(any(atRestart), ...
                'no startup ran at the restart breakpoint, t = -1800');
            stray = [halfSteps(~(inStartup | atRestart)), NaN];
            tc.verifyEqual(numel(stray), 1, sprintf(['a startup ran where ' ...
                'no restart was declared, first at t = %g'], stray(1)));
        end

        function tASourceIsEvaluatedInsideItsPreparedSpan(tc)
            % [CONTRACT] t lies in context.StencilSpan, as the interface says.
            %   DynamicsSource promises every t it hands to accel() lies
            %   inside the stencil span it was prepared for, as an offset
            %   from context.Epoch. For an arc that did not start at zero the
            %   kernel used to count from the start of the arc instead:
            %   prepared for [3600 7200], this source was evaluated from
            %   t = -240 (D-159). A tabulating model fails at the first
            %   call; this one is told to, so the defect cannot pass quietly.
            src = mockDynamicsSource(Accel = tGjPropagate.timeDependent(), ...
                EnforceSpan = true);
            dyn = gjToolbox.Dynamics(src, FiniteDifferenceFallback = false);
            sol = gjToolbox.propagate(dyn, [3600 7200], tGjPropagate.R0, ...
                tGjPropagate.velocity(), gjToolbox.Options(Order = 8, ...
                Step = 60));
            half = 4 * 60;
            tc.verifyGreaterThanOrEqual(min(src.Log.Times), 3600 - half);
            tc.verifyLessThanOrEqual(max(src.Log.Times), 7200 + half);
            tc.verifyEqual(sol.T([1 end]).', [3600 7200], 'AbsTol', 0);
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'precision'})

        function tRestartOfATimeDependentModelIsBitForBit(tc)
            % [PRECISION] The continuation sees the SAME t as the long run.
            %   The two-body restart test cannot see the time axis: its model
            %   ignores t, so a continuation that counted from zero again
            %   reproduced the long run anyway. This model does not ignore t,
            %   and on the re-based axis the second hour was integrated
            %   against the perturbation of the first (D-159).
            opts = gjToolbox.Options(Order = 8, Step = 60);
            model = @() gjToolbox.Dynamics(mockDynamicsSource( ...
                Accel = tGjPropagate.timeDependent()), ...
                FiniteDifferenceFallback = false);
            v0 = tGjPropagate.velocity();
            long = gjToolbox.propagate(model(), [0 7200], tGjPropagate.R0, ...
                v0, opts);
            first = gjToolbox.propagate(model(), [0 3600], ...
                tGjPropagate.R0, v0, opts);
            second = first.restart(model(), [3600 7200]);
            tc.verifyEqual(second.T([1 end]).', [3600 7200], 'AbsTol', 0);
            tc.verifyEqual(second.R(end, :), long.R(end, :), 'AbsTol', 0, ...
                'the continuation of a time-dependent model is not the long run');
            tc.verifyEqual(second.V(end, :), long.V(end, :), 'AbsTol', 0);
        end

        function tRestartReproducesALongRunBitForBit(tc)
            % [PRECISION] The strongest statement about the stored sums.
            %   restart() continues from the compensated s and S rather
            %   than starting again, so a joined pair of arcs must equal
            %   one long arc EXACTLY - not nearly.
            opts = gjToolbox.Options(Order = 8, Step = 60);
            v0 = tGjPropagate.velocity();
            long = gjToolbox.propagate(gjToolbox.referenceTwoBody(), ...
                [0 7200], tGjPropagate.R0, v0, opts);
            first = gjToolbox.propagate(gjToolbox.referenceTwoBody(), ...
                [0 3600], tGjPropagate.R0, v0, opts);
            second = first.restart( ...
                gjToolbox.Dynamics(gjToolbox.referenceTwoBody()), ...
                [3600 7200]);
            tc.verifyEqual(second.R(end, :), long.R(end, :), 'AbsTol', 0, ...
                'the continuation is not bit-identical to one long run');
            tc.verifyEqual(second.V(end, :), long.V(end, :), 'AbsTol', 0);
        end

        function tBackwardArcBindsTheSideOfItsOwnSegment(tc)
            % [PRECISION] A declared restart keeps the order going backward.
            %   ORACLE: the exact piecewise solution of x'' = -w^2 x + F
            %   H(t - 1800). The side nudge was taken along time, not along
            %   the step, so on a backward arc both sides of the restart
            %   were asked on the wrong branch: 0.217 m at the last node,
            %   0.45 m worst, O(h^2) - against 6.4e-08 m forward (D-261).
            %   Measured after the fix: 6.0e-08 m at h = -60 s, and no
            %   undeclared discontinuity flagged. Bound 1e-06 m, 17x
            %   measured and 2e5x under the defect.
            [r5400, v5400] = tGjPropagate.stepTruth(5400);
            sol = gjToolbox.propagate(tGjPropagate.stepSource(), [5400 0], ...
                r5400, v5400, gjToolbox.Options(Order = 8, Step = -60));
            truth = tGjPropagate.stepTruth(sol.T.').';
            err = max(vecnorm(sol.R - truth, 2, 2));
            tc.verifyLessThan(err, 1e-6, sprintf('backward node error %.3g m', err));
            tc.verifyEqual(sol.Diagnostics.DiscontinuitiesFlagged, 0);
        end

        function tDenseOutputStaysOnOneSideOfARestart(tc)
            % [PRECISION] eval and OutputTimes after a declared restart.
            %   ORACLE: the same exact piecewise solution, at the midpoints
            %   of the eleven intervals after the restart at 1800 s. The
            %   stencil ended at the query's base node and reached back
            %   across the jump, so the first M - 1 intervals mixed both
            %   sides: 0.16 to 0.40 m where the nodes are right to 6e-08 m
            %   (D-262). Measured after the fix: 4.1e-08 m, eval and Output
            %   equal to the bit (D-190). Bound 1e-06 m.
            h = 60;
            tq = 1800 + h / 2 + (0:10) * h;
            [r0, v0] = tGjPropagate.stepTruth(0);
            sol = gjToolbox.propagate(tGjPropagate.stepSource(), [0 5400], ...
                r0, v0, gjToolbox.Options(Order = 8, Step = h, OutputTimes = tq));
            truth = tGjPropagate.stepTruth(tq).';
            r = sol.eval(tq);
            err = max(vecnorm(r - truth, 2, 2));
            tc.verifyLessThan(err, 1e-6, sprintf('eval error %.3g m', err));
            tc.verifyEqual(sol.Output.R, r, 'AbsTol', 0, ...
                'Output and eval no longer agree to the bit');
            tc.verifyEqual(sol.Restarts.Node, 30);
        end

        function tFiveDayEnergyDrift(tc)
            % [PRECISION] The section 7 gate, through the driver.
            opts = gjToolbox.Options(Order = 12, Step = 60);
            sol = gjToolbox.propagate(gjToolbox.referenceTwoBody(), ...
                [0 5 * 86400], tGjPropagate.R0, ...
                tGjPropagate.velocity(), opts);
            inv = sol.invariants(tGjPropagate.Mu);
            tc.verifyLessThan(max(abs(inv.EnergyDrift)), 1e-12);
            p = polyfit(sol.T, inv.EnergyDrift(:), 1);
            tc.verifyLessThan(abs(p(1)) * 30 * 86400, 1e-13);
        end
    end

    % =====================================================================
    methods (Static)

        function src = stepSource(breaks)
            %STEPSOURCE x'' = -w^2 x + F H(t - 1800), y'' = -w^2 y, z'' =
            %   -w^2 z, with the step DECLARED as a restart. w = 2 pi / 5400
            %   s, F = 1e-3 m/s^2. The gradient is the exact one, so no
            %   fallback warning fires. BREAKS, optional, are the declared
            %   restarts; 1800 s by default.
            arguments
                breaks (1, :) double = 1800
            end
            w = 2 * pi / 5400;
            src = gjToolbox.FunctionHandleSource( ...
                @(t, R, V) -w ^ 2 * R + [1e-3 * (t >= 1800); 0; 0], ...
                StateSize = 3, ...
                Gradient = @(t, r, v) deal(-w ^ 2 * eye(3), zeros(3)), ...
                Breakpoints = breaks, ...
                BreakpointKinds = repmat("restart", 1, numel(breaks)));
        end

        function [r, v] = stepTruth(t)
            %STEPTRUTH The exact solution of stepSource from r0 = [7e6; 0;
            %   0] m, v0 = [0; 7e6 w; 0] m/s at t = 0: a circle until 1800
            %   s, then x oscillates about F / w^2. Columns are times.
            w = 2 * pi / 5400;
            x0 = 7e6;
            F = 1e-3;
            t = reshape(t, 1, []);
            x = x0 * cos(w * t);
            vx = -x0 * w * sin(w * t);
            xa = x0 * cos(w * 1800);
            vxa = -x0 * w * sin(w * 1800);
            xe = F / w ^ 2;
            after = t >= 1800;
            ta = t(after) - 1800;
            x(after) = xe + (xa - xe) * cos(w * ta) + vxa / w * sin(w * ta);
            vx(after) = -(xa - xe) * w * sin(w * ta) + vxa * cos(w * ta);
            r = [x; x0 * sin(w * t); 0 * t];
            v = [vx; x0 * w * cos(w * t); 0 * t];
        end

        function v0 = velocity()
            v0 = [0; sqrt(tGjPropagate.Mu / 6.878e6 * 1.1); 0];
        end

        function f = timeDependent()
            %TIMEDEPENDENT Two-body plus a perturbation that DEPENDS ON t.
            %   1e-6 m/s^2 rotating once per 5400 s: small enough to leave the
            %   orbit an orbit, large enough that an hour's shift in t moves
            %   the end state by metres rather than by the last bit.
            mu = tGjPropagate.Mu;
            w = 2 * pi / 5400;
            f = @(t, R, V) -mu .* R ./ vecnorm(R) .^ 3 + ...
                1e-6 .* [sin(w * t); cos(w * t); 0];
        end

        function sol = withStm(step)
            %WITHSTM A 2400 s two-body arc carrying the transition matrix.
            if nargin < 1
                step = 60;
            end
            opts = gjToolbox.Options(Order = 8, Step = step, ...
                Variational = "stm");
            sol = gjToolbox.propagate(gjToolbox.referenceTwoBody(), ...
                [0 2400], tGjPropagate.R0, tGjPropagate.velocity(), opts);
        end
    end
end
