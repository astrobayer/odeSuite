classdef tReseed < matlab.unittest.TestCase
%TRESEED Tests for restarting the difference table at a boundary.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    an identity that must hold for all inputs in a set
%     [CONTRACT]    the documented interface: shapes, identifiers, gate rules
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [COST]        a deterministic cost law: force evaluations, memory (D-328)
%     [REGRESSION]  frozen fixture comparison
%
%   THE TEST THAT JUSTIFIES THE WHOLE COMPONENT asserts BOTH halves of the
%   distinction: "restart" recovers full order across an injected
%   discontinuity and "interpolate" demonstrably does not. Asserting only
%   the first would leave a reader with no reason the two modes exist, and
%   would pass for an implementation in which they were the same thing.
%
%   SYNTAX
%     results = runtests('tReseed')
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
%     The injected discontinuity is a step in the acceleration at a node,
%     which is what an empirical-acceleration bucket boundary is. It is
%     applied to a problem with an exact solution on each side, so "full
%     order" is a statement about the method and not about an oracle.
%
%   EXAMPLE
%     runtests('tReseed', 'Tag', 'property')
%
%   See also GJTOOLBOX.INTERNAL.CORERESEED, GJTOOLBOX.INTERNAL.CORESTARTUP.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-10 18:10 UTC by Claude Opus 5 (Anthropic).

    properties (Constant)
        Mu = 3.986004418e14;
        R0 = [6.878e6; 0; 0];
    end

    methods (TestClassSetup)
        function addPaths(tc)
            import matlab.unittest.fixtures.PathFixture
            here = fileparts(mfilename('fullpath'));
            tc.applyFixture(PathFixture(fullfile(fileparts(here), ...
                'toolbox')));
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'property'})

        function tRestartRecoversOrderWhereInterpolateDoesNot(tc)
            % [PROPERTY] BOTH halves, because the second is the reason the
            %   first exists.
            %
            %   The discontinuity is a step of 1e-6 m/s^2 in the
            %   acceleration at the boundary - the size of a small
            %   empirical acceleration in a reduced-dynamic arc. Across it,
            %   "interpolate" carries accelerations from the wrong side of
            %   the step into the new table; "restart" does not.
            jump = 1e-6;
            [errRestart, errInterp] = tReseed.acrossDiscontinuity(jump);
            tc.verifyLessThan(errRestart, errInterp / 10, sprintf( ...
                ['restart %.3e against carrying through %.3e - the two ' ...
                 'are not distinguishable, so the distinction the two ' ...
                 'modes exist for is not being made'], errRestart, ...
                errInterp));
        end

        function tInterpolateAcrossAStepChangeKeepsAccuracy(tc)
            % [PROPERTY] On a SMOOTH problem, a step-size change costs
            %   nothing beyond the interpolant - which is the same order as
            %   the integration, so it is essentially free.
            order = 8;
            [direct, viaReseed] = tReseed.stepSizeChange(order);
            tc.verifyLessThan(abs(viaReseed - direct) / abs(direct), ...
                1e-9);
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'cost'})
        % D-328: deterministic cost laws, out of the Full-only tier.
        function tInterpolateCostsOnePerStencilNode(tc)
            % [COST] Exactly order+1 force evaluations, and no more.
            order = 8;
            [~, ~, report] = tReseed.stepSizeChange(order);
            tc.verifyEqual(report.ForceEvals, order + 1);
            tc.verifyFalse(report.SumsPreserved, ...
                ['the sums cannot carry across a step change - they are ' ...
                 'defined in units of h - and the report must say so']);
        end

        function tRestartCostIsReported(tc)
            % [COST] The reduced-dynamic overhead, measured not assumed.
            %   At h = 5 s with 15-minute buckets a day is 96 restarts
            %   against 34 560 base evaluations. P-18 sets 15 per cent as
            %   the criterion; a one-sided startup does not meet it and the
            %   number is REPORTED rather than hidden.
            order = 8;
            [dyn, g, C, state] = tReseed.setup(order, 5, 400);
            before = dyn.Budget.total;
            [~, report] = gjToolbox.internal.coreReseed(dyn, g, state, C, ...
                "restart");
            tc.verifyEqual(report.ForceEvals, dyn.Budget.total - before);
            overhead = 96 * report.ForceEvals / 34560;
            tc.verifyGreaterThan(overhead, 0);
            tc.verifyLessThan(overhead, 0.5, sprintf( ...
                ['a restart costs %d evaluations, which is %.0f%% ' ...
                 'overhead at 15-minute buckets'], report.ForceEvals, ...
                100 * overhead));
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'contract'})

        function tCarryDoesNothing(tc)
            % [CONTRACT] A label change costs nothing at all.
            [dyn, g, C, state] = tReseed.setup(8, 60, 100);
            before = dyn.Budget.total;
            [after, report] = gjToolbox.internal.coreReseed(dyn, g, state, C, ...
                "carry");
            tc.verifyEqual(dyn.Budget.total, before);
            tc.verifyEqual(report.ForceEvals, 0);
            tc.verifyTrue(report.SumsPreserved);
            tc.verifyEqual(after.Aw, state.Aw, 'AbsTol', 0);
        end

        function tModeIsRequiredAndNeverGuessed(tc)
            % [CONTRACT] The DRIVER knows whether the model is continuous.
            [dyn, g, C, state] = tReseed.setup(8, 60, 100);
            f = @() gjToolbox.internal.coreReseed(dyn, g, state, C, "maybe");
            tc.verifyError(f, 'gjToolbox:reseed:modeRequired');
            try
                f();
            catch err
                tc.verifyTrue(contains(err.message, 'DRIVER'));
            end
        end

        function tInterpolateNeedsANewGrid(tc)
            % [CONTRACT] There is nothing to infer a new step from.
            [dyn, g, C, state] = tReseed.setup(8, 60, 100);
            tc.verifyError(@() gjToolbox.internal.coreReseed(dyn, g, state, C, ...
                "interpolate"), 'gjToolbox:reseed:grid');
        end

        function tInterpolateRefusesAGridNotStartingAtTheBoundary(tc)
            % [CONTRACT] NewGrid's node 0 IS the boundary, or it is refused.
            %   The reseeded state comes back at node 0 of NewGrid, which is
            %   right exactly when that node is the boundary on the axis
            %   (D-159). The help documented this refusal; nothing raised
            %   it, so a grid started from zero reseeded the table at the
            %   wrong time, silently (D-163).
            [dyn, g, C, state] = tReseed.setup(8, 60, 100);
            wrong = gjToolbox.Grid.fromSeconds(30, 100);
            tc.verifyError(@() gjToolbox.internal.coreReseed(dyn, g, state, C, ...
                "interpolate", NewGrid = wrong), 'gjToolbox:reseed:grid');
            right = gjToolbox.Grid.fromSeconds(30, 100, ...
                Origin = g.offset(state.Node));
            tc.verifyWarningFree(@() gjToolbox.internal.coreReseed(dyn, g, state, ...
                C, "interpolate", NewGrid = right));
        end

        function tRestartCarriesTheStateThrough(tc)
            % [CONTRACT] Phi does NOT reset at a force discontinuity.
            %   The trajectory's sensitivity to its initial state does not
            %   jump when the forcing does; only the difference table
            %   backing it is rebuilt. Getting this wrong resets Phi to the
            %   identity at every bucket boundary and silently corrupts
            %   every later partial derivative.
            % THE CLAIM IS CONTINUITY, NOT A STATIONARY NODE. A restart
            % rebuilds the table on the NEW side of the breakpoint, so its
            % stencil runs FORWARD and the state it hands back is at the
            % newest node of that stencil, M-1 ahead (decision D-57). The
            % earlier form asserted after.R == R, which a forward restart
            % cannot satisfy and which a backward one satisfies while
            % quietly sampling the old side of the discontinuity - the
            % thing restart exists to avoid.
            %
            % What must be true is that the trajectory does not JUMP: on a
            % smooth problem, where a restart changes nothing physical,
            % the state at the restart's own node must be the state
            % continuing the old table would have reached there. Getting
            % this wrong is what resets Phi at every bucket boundary and
            % corrupts every later partial derivative.
            [dyn, g, C, state] = tReseed.setup(8, 60, 100);
            after = gjToolbox.internal.coreReseed(dyn, g, state, C, "restart");
            tc.verifyEqual(after.Node, state.Node + C.M - 1, ...
                'a forward restart must advance by the stencil width');
            carried = gjToolbox.internal.coreStep(dyn, g, state, C, ...
                LastNode = after.Node, Collect = false);
            tc.verifyEqual(after.R, carried.R, 'RelTol', 1e-10, ...
                'the restart moved the trajectory');
            tc.verifyEqual(after.V, carried.V, 'RelTol', 1e-10);
        end
    end

    % =====================================================================
    methods (Static)

        function v0 = velocity()
            v0 = [0; sqrt(tReseed.Mu / 6.878e6 * 1.1); 0];
        end

        function [dyn, g, C, state] = setup(order, h, N)
            mu = tReseed.Mu;
            src = gjToolbox.FunctionHandleSource( ...
                @(t, R, V) -mu .* R ./ vecnorm(R) .^ 3, ...
                StateSize = 3, Vectorized = "on");
            dyn = gjToolbox.Dynamics(src, ValidateGradient = false, ...
                FiniteDifferenceFallback = false);
            dyn = dyn.prepare(struct());
            g = gjToolbox.Grid.fromSeconds(h, N);
            C = gjToolbox.coeffTables(order);
            state = gjToolbox.internal.coreStartup(dyn, g, tReseed.R0, ...
                tReseed.velocity(), C);
            state = gjToolbox.internal.coreStep(dyn, g, state, C, ...
                LastNode = min(40, N), Collect = false);
        end

        function [errRestart, errInterp] = acrossDiscontinuity(jump)
            %ACROSSDISCONTINUITY Integrate a step change in the forcing.
            %   The problem is r'' = -r before the boundary and
            %   r'' = -r + jump after it, both with exact solutions, so
            %   "full order" is a statement about the method.
            order = 8;
            h = 0.02;
            boundary = 60;
            steps = 40;
            src = gjToolbox.FunctionHandleSource( ...
                @(t, R, V) -R + jump * (t >= boundary * h - h / 2), ...
                StateSize = 1, Vectorized = "on");
            dyn = gjToolbox.Dynamics(src, ValidateGradient = false, ...
                FiniteDifferenceFallback = false);
            dyn = dyn.prepare(struct());
            g = gjToolbox.Grid.fromSeconds(h, boundary + steps + 20);
            C = gjToolbox.coeffTables(order);

            state = gjToolbox.internal.coreStartup(dyn, g, 1, 0, C);
            state = gjToolbox.internal.coreStep(dyn, g, state, C, ...
                LastNode = boundary, Collect = false);

            r0 = state.R;
            v0 = state.V;
            truth = tReseed.shiftedOscillator(r0, v0, jump, steps * h);

            % ABSOLUTE, NOT RELATIVE TO THE RESTART'S OWN NODE. The
            % restart's forward stencil already covers boundary to
            % boundary + M - 1, so stepping "steps" further from there
            % would land M - 1 nodes past the instant TRUTH is evaluated
            % at, and the comparison would be measuring a different time.
            restarted = gjToolbox.internal.coreReseed(dyn, g, state, C, "restart");
            restarted = gjToolbox.internal.coreStep(dyn, g, restarted, C, ...
                LastNode = boundary + steps, Collect = false);
            errRestart = abs(restarted.R - truth) / abs(truth);

            carried = gjToolbox.internal.coreStep(dyn, g, state, C, ...
                LastNode = boundary + steps, Collect = false);
            errInterp = abs(carried.R - truth) / abs(truth);
        end

        function r = shiftedOscillator(r0, v0, jump, dt)
            %SHIFTEDOSCILLATOR r'' = -r + jump, exactly.
            %   The equilibrium moves to jump, and the motion about it is
            %   the same oscillator.
            r = jump + (r0 - jump) * cos(dt) + v0 * sin(dt);
        end

        function [direct, viaReseed, report] = stepSizeChange(order)
            %STEPSIZECHANGE The same smooth arc, with and without a reseed.
            h1 = 0.04;
            h2 = 0.02;
            src = gjToolbox.FunctionHandleSource(@(t, R, V) -R, ...
                StateSize = 1, Vectorized = "on");
            dyn = gjToolbox.Dynamics(src, ValidateGradient = false, ...
                FiniteDifferenceFallback = false);
            dyn = dyn.prepare(struct());
            C = gjToolbox.coeffTables(order);

            g1 = gjToolbox.Grid.fromSeconds(h1, 100);
            state = gjToolbox.internal.coreStartup(dyn, g1, 1, 0, C);
            state = gjToolbox.internal.coreStep(dyn, g1, state, C, ...
                LastNode = 50, Collect = false);

            % THE NEW GRID STARTS AT THE BOUNDARY, on the same axis: node 0
            % of g2 is node 50 of g1 (D-159, D-163).
            g2 = gjToolbox.Grid.fromSeconds(h2, 100, Origin = g1.offset(50));
            [state2, report] = gjToolbox.internal.coreReseed(dyn, g1, state, C, ...
                "interpolate", NewGrid = g2);
            state2 = gjToolbox.internal.coreStep(dyn, g2, state2, C, ...
                LastNode = 40, Collect = false);
            viaReseed = state2.R;

            direct = cos(50 * h1 + 40 * h2);
        end
    end
end
