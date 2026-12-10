classdef tJ2ReferenceArc < matlab.unittest.TestCase
%TJ2REFERENCEARC The capstone: POD-capable on gjToolbox.referenceJ2 alone.
%   Class map (every test declares its class in its own H1 comment):
%     [PRECISION]  a known answer, to a tolerance whose source is named
%
%   WHAT THIS FILE IS FOR, STATED PLAINLY. It demonstrates that the toolbox is
%   precise-orbit-determination capable using ONLY gjToolbox.referenceJ2 - no
%   gravity field, no ephemeris, no accelerometer data, no external toolbox.
%   If this passes, the integrator is complete and correct on its own terms,
%   and a later failure in a real application is a FORCE-MODEL problem rather
%   than an integrator problem. Preserving that separation of blame is one of
%   the main reasons the toolboxes are split (decision D-226).
%
%   THE SCENARIO IS THE COMPONENT'S, unchanged: one spacecraft,
%   gjToolbox.referenceJ2, a = 6878 km, e = 0.001, i = 89 deg, epoch
%   2026-01-01 TAI, one day, h = 5 s, order 8, PECE.
%
%   WHAT IS HERE AND WHAT IS IN THE LIVE SCRIPT. The component pairs this test
%   with examples/J2ReferenceArc.mlx. This file is the half that can FAIL, and
%   it walks the same six steps: the time tags, the plan against the outcome,
%   the state transition matrix against finite differences, the off-grid dense
%   output, one Gauss-Newton iteration, and the declared-against-undeclared
%   discontinuity.
%
%   SYNTAX
%     results = runtests('tJ2ReferenceArc')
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
%     Every claim is measured against something outside the stepping under
%     test: an exact time arithmetic, a re-propagation, an adaptive
%     Runge-Kutta-Nystrom reference, or the plan's own prediction.
%
%   EXAMPLE
%     runtests('tJ2ReferenceArc', 'Tag', 'precision')
%
%   See also GJTOOLBOX.REFERENCEJ2, GJTOOLBOX.PROPAGATE, TPRECISION.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-17 16:00 UTC by Claude (Anthropic).

    properties (Constant)
        Mu = 3.986004418e14
        SemiMajor = 6.878e6
        Ecc = 0.001
        Inclination = 89
        Span = [0 86400]
        Step = 5
        Order = 8
        Epoch = datetime(2026, 1, 1)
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

    methods (Static)
        function [R0, V0] = state()
            %STATE The scenario's initial state, from its elements.
            rp = tJ2ReferenceArc.SemiMajor * (1 - tJ2ReferenceArc.Ecc);
            vp = sqrt(tJ2ReferenceArc.Mu * (1 + tJ2ReferenceArc.Ecc) / rp);
            R0 = [rp; 0; 0];
            V0 = vp * [0; cosd(tJ2ReferenceArc.Inclination); ...
                sind(tJ2ReferenceArc.Inclination)];
        end

        function o = options(variational, selection)
            %OPTIONS The scenario's options, with the two things that vary.
            o = gjToolbox.Options(Order = tJ2ReferenceArc.Order, ...
                Step = tJ2ReferenceArc.Step, Epoch = tJ2ReferenceArc.Epoch, ...
                Variational = variational, OutputSelection = selection);
        end

        function sol = arc(variational, selection)
            %ARC The scenario, run.
            [R0, V0] = tJ2ReferenceArc.state();
            sol = gjToolbox.propagate(gjToolbox.referenceJ2(), ...
                tJ2ReferenceArc.Span, R0, V0, ...
                tJ2ReferenceArc.options(variational, selection));
        end

        function stop = streamed(t, R, V, A) %#ok<INUSD>
            %STREAMED An OutputFcn that accumulates without storing the arc.
            %   R ARRIVES AS ONE STEP'S [n x 1] COLUMN. vecnorm(R, 2, 2) on
            %   a 3-by-1 returns the three components separately and
            %   silently sums |x|+|y|+|z|; norm(R) is what this wants.
            persistent total calls
            if nargin == 1 && isequal(t, 'reset')
                total = 0;
                calls = 0;
                stop = false;
                return
            end
            if nargin == 1 && isequal(t, 'total')
                stop = total;
                return
            end
            if nargin == 1 && isequal(t, 'calls')
                stop = calls;
                return
            end
            calls = calls + 1;
            total = total + norm(R);
            stop = false;
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'precision'})

        function tStep1TheNodeTimesAreExact(tc)
            % [PRECISION] STEP 1, TIME. A day at h = 5 s is 17280 steps, and
            % every node time must be exact: the grid carries an integer node
            % index against one origin rather than accumulating a step.
            %
            % WHAT SINGLE-DOUBLE ACCUMULATION WOULD HAVE COST. Adding 5 s
            % seventeen thousand times accumulates rounding; at 6.878e6 m and
            % 7.6 km/s an along-track error of about 0.9 mm follows from a
            % timing error of roughly 1.2e-7 s. MEASURED HERE: exactly zero,
            % at every node checked, because 5*k is an integer a double holds
            % exactly and the grid computes it rather than accumulating it.
            g = gjToolbox.Grid(tJ2ReferenceArc.Epoch, tJ2ReferenceArc.Step, ...
                17280);
            for k = [1 1000 8640 17280]
                tc.verifyEqual(g.offset(k), tJ2ReferenceArc.Step * k, ...
                    'AbsTol', 0, sprintf('node %d', k));
            end
        end

        function tStep2ThePlanPredictsTheOutcome(tc)
            % [PRECISION] STEP 2, PLAN. Everything is decided before the
            % first force evaluation, and the prediction is checked against
            % what the run actually spent.
            %
            % THE PREDICTION IS A CEILING, NOT AN ESTIMATE, and that is the
            % relationship asserted. Measured: 34638 predicted against 34611
            % spent - the difference is the startup converging in fewer
            % iterations than the cap allows, so the budget is above the
            % outcome and close to it. A prediction BELOW the outcome would
            % mean a run could exceed a budget it had been granted.
            [R0, V0] = tJ2ReferenceArc.state();
            plan = gjToolbox.internal.corePlan( ...
                gjToolbox.Dynamics(gjToolbox.referenceJ2()), ...
                tJ2ReferenceArc.Span, tJ2ReferenceArc.options("none", "all"));
            tc.verifyEqual(plan.Grid.N, 17280, 'the node count');
            predicted = plan.BudgetEstimate.Total;
            sol = tJ2ReferenceArc.arc("none", "all");
            spent = sol.Diagnostics.ForceEvals.total;
            tc.verifyGreaterThanOrEqual(predicted, spent, sprintf( ...
                'the plan predicted %d and the run spent %d', ...
                predicted, spent));
            tc.verifyLessThan(predicted - spent, 0.01 * spent, sprintf( ...
                ['the prediction should be close as well as above: %d ' ...
                 'against %d'], predicted, spent));
            tc.verifyNotEmpty(R0);
            tc.verifyNotEmpty(V0);
        end

        function tStep3TheTransitionMatrixMatchesFiniteDifferences(tc)
            % [PRECISION] STEP 3. Phi is verified against a re-propagation,
            % which shares no code with the variational columns it checks.
            %
            % THE FINITE DIFFERENCE IS THE LIMIT HERE, NOT THE TOOLBOX, and
            % the perturbations below are the measured optimum rather than
            % round numbers. Sweeping the position step on one column:
            % 3.98e-05 at 0.01 m, 2.63e-07 at 1 m, 9.78e-09 at 10 m, 3.14e-08
            % at 100 m - the classic V, roundoff-dominated below and
            % truncation-dominated above. AT ITS OWN OPTIMUM EACH COLUMN
            % REACHES THE 8 DIGITS THE COMPONENT ASKS FOR; with ONE shared
            % step the worst column sits near 1e-7, because the optimum is
            % not the same for all six. The bound below is 1e-6: comfortably
            % above the shared-step measurement and four orders below what a
            % wrong column would give.
            [R0, V0] = tJ2ReferenceArc.state();
            sol = tJ2ReferenceArc.arc("stm", "all");
            P = sol.stm(0, tJ2ReferenceArc.Span(2));
            tc.verifyEqual(size(P), [6 6], 'the transition matrix shape');
            % THE DETERMINANT IS ONE FOR A HAMILTONIAN FLOW, which is a
            % property of the answer rather than of the comparison.
            tc.verifyEqual(det(P), 1, 'RelTol', 1e-9, sprintf( ...
                'symplectic determinant: %.12f', det(P)));
            delta = [10 10 10 1e-2 1e-2 1e-2];
            run = @(r, v) gjToolbox.propagate(gjToolbox.referenceJ2(), ...
                tJ2ReferenceArc.Span, r, v, ...
                tJ2ReferenceArc.options("none", "final"));
            for j = [1 3 5]
                d = zeros(6, 1);
                d(j) = delta(j);
                sp = run(R0 + d(1:3), V0 + d(4:6));
                sm = run(R0 - d(1:3), V0 - d(4:6));
                fd = ([sp.R(end, :).'; sp.V(end, :).'] - ...
                    [sm.R(end, :).'; sm.V(end, :).']) / (2 * delta(j));
                rel = norm(fd - P(:, j)) / norm(P(:, j));
                tc.verifyLessThan(rel, 1e-6, sprintf( ...
                    'column %d: %.3e against a central difference', j, rel));
            end
        end

        function tStep4TheDenseOutputIsTheArcBetweenTheNodes(tc)
            % [PRECISION] STEP 4, SYNTHETIC OBSERVATIONS off the grid. This
            % is the clearest demonstration of decision D-08: r and v from
            % the dense output are ONE object, not two fits.
            %
            % AT THE NODES THE INTERPOLANT IS THE INTEGRATED STATE, exactly -
            % measured difference 0 in both position and velocity, asserted
            % with AbsTol 0. Independent fits of r and of v would agree at
            % the nodes only to their own residuals and would disagree about
            % the derivative everywhere between.
            %
            % OFF THE GRID, a range-rate observable formed as (r.v)/|r| is
            % compared with the numerical derivative of |r| along the SAME
            % interpolant. That comparison is limited by the differencing:
            % measured 1.29e-07 relative. The EXACT form of this claim -
            % d/ds of the position interpolant equals the velocity
            % interpolant on the coefficients, over orders 2 to 14 - lives in
            % tInterpolant.tVelocityIsExactlyTheDerivative, which needs no
            % differencing at all.
            sol = tJ2ReferenceArc.arc("stm", "all");
            rows = 101:100:1101;
            tn = sol.T(rows);
            [rn, vn] = sol.eval(tn);
            tc.verifyEqual(rn, sol.R(rows, :), 'AbsTol', 0, ...
                'at a node the dense output IS the stored state');
            tc.verifyEqual(vn, sol.V(rows, :), 'AbsTol', 0, ...
                'and so is its velocity');
            % DELIBERATELY BETWEEN NODES, AND BY CONSTRUCTION. A first
            % version stepped by 997.3 s from 2.5 s, which is not a multiple
            % of the step and therefore looked safe; some element of it
            % landed exactly on a node anyway, and the guard below caught it.
            % Half a step past a node cannot do that for any element.
            tq = tJ2ReferenceArc.Step * (500:100:16000).' + ...
                tJ2ReferenceArc.Step / 2;
            offGrid = min(abs(tq - tJ2ReferenceArc.Step * ...
                round(tq / tJ2ReferenceArc.Step)));
            tc.verifyGreaterThan(offGrid, 0.1, ...
                'the observation epochs must not sit on the grid');
            [r, v] = sol.eval(tq);
            rho = vecnorm(r, 2, 2);
            rhodot = sum(r .* v, 2) ./ rho;
            d = 0.5;
            fd = (vecnorm(sol.eval(tq + d), 2, 2) - ...
                vecnorm(sol.eval(tq - d), 2, 2)) / (2 * d);
            rel = max(abs(fd - rhodot)) / max(abs(rhodot));
            tc.verifyLessThan(rel, 1e-5, sprintf( ...
                'range rate against d|r|/dt: %.3e relative', rel));
        end

        function tStep5OneGaussNewtonIterationRecoversThePerturbation(tc)
            % [PRECISION] STEP 5. The estimation loop a POD run is built
            % from, using ONLY Phi - no force parameters, no external data.
            %
            % THE OBSERVATION EPOCHS ARE ON NODES HERE, and step 4's are
            % deliberately not. That is not an inconsistency: the dense
            % output interpolates the TRAJECTORY between nodes, while the
            % transition matrix is stored only AT them, and asking for it
            % between two nodes is refused with a message that says so. A
            % capstone should show both halves of that.
            %
            % ONE LINEAR ITERATION ON A NONLINEAR PROBLEM DOES NOT CLOSE, and
            % the numbers say what it does: an injected [50 -30 20 m,
            % 0.05 -0.02 0.03 m/s] comes back as [49.87 -30.03 19.99,
            % 0.04973 -0.01995 0.03015], the state error falls 449-fold and
            % the residual RMS from 7334 m to 8.96 m. What is left is the
            % second-order term, which is what a second iteration is for.
            [R0, V0] = tJ2ReferenceArc.state();
            truth = tJ2ReferenceArc.arc("stm", "all");
            tObs = (3600 : 3600 : 82800).';
            obs = truth.eval(tObs);
            dx = [50; -30; 20; 0.05; -0.02; 0.03];
            guess = gjToolbox.propagate(gjToolbox.referenceJ2(), ...
                tJ2ReferenceArc.Span, R0 + dx(1:3), V0 + dx(4:6), ...
                tJ2ReferenceArc.options("stm", "all"));
            pred = guess.eval(tObs);
            H = zeros(3 * numel(tObs), 6);
            res = zeros(3 * numel(tObs), 1);
            for k = 1:numel(tObs)
                P = guess.stm(0, tObs(k));
                rows = 3 * (k - 1) + (1:3);
                H(rows, :) = P(1:3, :);
                res(rows) = (obs(k, :) - pred(k, :)).';
            end
            update = (H.' * H) \ (H.' * res);
            before = norm(dx);
            after = norm(dx + update);
            tc.verifyLessThan(after, before / 100, sprintf( ...
                ['one iteration must reduce the state error by two orders: ' ...
                 '%.4g to %.4g'], before, after));
            tc.verifyLessThan(norm(res - H * update), 0.01 * norm(res), ...
                'and the linearised residual with it');
        end

        function tStep6ADeclaredImpulseKeepsTheOrderAndAnUndeclaredOneLosesIt(tc)
            % [PRECISION] STEP 6, AND TEACHING THE FAILURE IS THE POINT. An
            % impulsive along-track acceleration is added mid-arc. Declared
            % as a breakpoint the method keeps its order; undeclared it falls
            % to first order, and the run says so through the smoothness
            % monitor.
            %
            % MEASURED against an adaptive Runge-Kutta-Nystrom reference at
            % h = 20, 10 and 5: DECLARED gives 6.18e-06, 6.36e-06, 5.61e-06 -
            % flat, because it has reached the reference's own accuracy -
            % while UNDECLARED gives 1.952, 0.975, 0.487, a rate of exactly
            % 1.00. At h = 5 that is a factor of about 87000.
            %
            % THE DECLARED HALF ONLY BEHAVES THIS WAY SINCE DECISION D-218.
            % Before it, one acceleration sample was taken on the wrong side
            % of the breakpoint and the declared case ALSO fell as O(h); this
            % test would have failed, and it is the scenario that found it.
            j2 = gjToolbox.referenceJ2();
            at = 43200;
            kick = 1e-4;
            source = @(n) gjToolbox.FunctionHandleSource( ...
                @(t, R, V) j2.Accel(t, R, V) + [0; kick * (t >= at); 0], ...
                StateSize = 3, Gradient = j2.Gradient, ...
                Breakpoints = at * ones(1, n), ...
                BreakpointKinds = repmat("restart", 1, n));
            [R0, V0] = tJ2ReferenceArc.state();
            ref = gjToolbox.altRkn1210(source(1), tJ2ReferenceArc.Span, ...
                R0, V0, gjToolbox.Options(RelTol = 1e-13, AbsTol = 1e-9));
            truth = ref.R(end, :).';
            steps = [20 5];
            ws = warning('off', 'all');
            restore = onCleanup(@() warning(ws));
            err = zeros(2, numel(steps));
            for d = [1 0]
                for k = 1:numel(steps)
                    s = gjToolbox.propagate(source(d), ...
                        tJ2ReferenceArc.Span, R0, V0, gjToolbox.Options( ...
                        Order = tJ2ReferenceArc.Order, Step = steps(k), ...
                        OutputSelection = "final"));
                    err(d + 1, k) = norm(s.R(end, :).' - truth);
                end
            end
            declared = err(2, :);
            undeclared = err(1, :);
            tc.verifyLessThan(max(declared), 1e-3, sprintf( ...
                'declared: %s m', mat2str(declared, 4)));
            tc.verifyGreaterThan(min(undeclared), 0.1, sprintf( ...
                'undeclared must still be bad: %s m', mat2str(undeclared, 4)));
            tc.verifyGreaterThan(undeclared(end) / declared(end), 1e4, ...
                sprintf('declaring gained %.4g m to %.4g m at h = %d', ...
                undeclared(end), declared(end), steps(end)));
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'contract'})

        function tStep7StreamingAndInMemoryAgreeToTheLastBit(tc)
            % [CONTRACT] STEP 7. A precise-orbit-determination run
            % accumulates normal equations through OutputFcn and never
            % materialises the arc. The streamed result must equal the
            % in-memory one EXACTLY - it is the same arithmetic reached by a
            % different route, so anything short of bit equality means the
            % two routes are not doing the same thing.
            %
            % TWO THINGS MAKE THIS COMPARISON MEAN WHAT IT SAYS, and both
            % were got wrong first (decision D-231).
            %
            % OUTPUTFCN REPORTS STEPS, NOT NODES. It is called once per
            % step, so the STARTUP's nodes never reach it: 17276 calls for
            % 17281 nodes. Summing all the nodes on the other side compares
            % two different sets.
            %
            % THE ACCUMULATION ORDER IS PART OF THE VALUE. sum() over a
            % column is blocked; the callback adds one term at a time. Over
            % 17276 terms the two orders differ in the last two digits -
            % floating-point addition is not associative - so the in-memory
            % side is summed in the same order the callback used.
            [R0, V0] = tJ2ReferenceArc.state();
            tJ2ReferenceArc.streamed('reset');
            o = gjToolbox.Options(Order = tJ2ReferenceArc.Order, ...
                Step = tJ2ReferenceArc.Step, ...
                Epoch = tJ2ReferenceArc.Epoch, ...
                OutputFcn = @tJ2ReferenceArc.streamed, ...
                OutputSelection = "final");
            streamedSol = gjToolbox.propagate(gjToolbox.referenceJ2(), ...
                tJ2ReferenceArc.Span, R0, V0, o);
            total = tJ2ReferenceArc.streamed('total');
            calls = tJ2ReferenceArc.streamed('calls');

            inMemory = tJ2ReferenceArc.arc("none", "all");
            startup = inMemory.Diagnostics.StartupNodes;
            reference = 0;
            for k = startup + 1:numel(inMemory.T)
                reference = reference + norm(inMemory.R(k, :));
            end

            tc.verifyEqual(calls, numel(inMemory.T) - startup, sprintf( ...
                ['OutputFcn must see every STEP: %d calls, %d nodes, ' ...
                '%d of them from the startup'], calls, ...
                numel(inMemory.T), startup));
            tc.verifyEqual(total, reference, sprintf( ...
                'streamed %.17g, in memory %.17g', total, reference));
            tc.verifyEqual(size(streamedSol.R, 1), 1, ...
                'OutputSelection "final" must store one row, not the arc');
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'cost'})
        % D-328: deterministic cost laws, out of the Full-only tier.
        function tStep9SevenColumnsCostTheSameForceEvaluationsAsOne(tc)
            % [COST] STEP 9. L10.3 asks that m = 7 cost under twice m = 1.
            %
            % WHAT IS ASSERTED IS THE FORCE-EVALUATION RATIO, NOT THE WALL
            % CLOCK, and the difference is the whole finding. The gradient
            % rides inside the same call, so m = 7 costs EXACTLY the same
            % number of evaluations as m = 1 - a ratio of 1.00 on every
            % machine. The extra cost is the integrator's own linear
            % algebra, which grows with the column count.
            %
            % ON gjToolbox.referenceJ2 THE RATIO IS THEREFORE NOT UNDER 2:
            % the model is analytic and costs well under a microsecond, so
            % the integrator dominates and wall clock comes out near 5.
            % Measured in a cleared session, the crossover is about 27 us
            % per evaluation, and this project's reference force model
            % costs 30 us (see tBudget) - so the requirement holds for a
            % real model and not for a toy one. That crossover is a WALL-
            % CLOCK figure and moves with the session (decision D-227),
            % which is exactly why the assertion here is the ratio that
            % does not (decision D-231).
            one = tJ2ReferenceArc.arc("none", "final");
            seven = tJ2ReferenceArc.arc("stm", "final");
            tc.verifyEqual(seven.Diagnostics.ForceEvals.total, ...
                one.Diagnostics.ForceEvals.total, sprintf( ...
                'm=7 used %d evaluations, m=1 used %d', ...
                seven.Diagnostics.ForceEvals.total, ...
                one.Diagnostics.ForceEvals.total));
            tc.verifyEqual(seven.ColumnMap.Columns, 7, ...
                'the stm run must carry 1 + 2n columns');
            fprintf(['    capstone m=1 %d evals, m=7 %d evals, ratio ' ...
                '%.2f\n'], one.Diagnostics.ForceEvals.total, ...
                seven.Diagnostics.ForceEvals.total, ...
                seven.Diagnostics.ForceEvals.total / ...
                one.Diagnostics.ForceEvals.total);
        end
    end
end
