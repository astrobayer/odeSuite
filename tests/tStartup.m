classdef tStartup < matlab.unittest.TestCase
%TSTARTUP Tests for the self-consistent seeding of the difference table.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    an identity that must hold for all inputs in a set
%     [CONTRACT]    the documented interface: shapes, identifiers, gate rules
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [SPEED]       cost, in force evaluations first and seconds second
%     [REGRESSION]  frozen fixture comparison
%
%   WHY THE STARTUP GETS ITS OWN CLASS. Gauss-Jackson is not self-starting,
%   and the startup error is a HARD FLOOR on the whole arc: no amount of
%   later care removes it, and it does not show up as a failure anywhere -
%   it shows up as a run that is one digit worse than it should be, forever.
%
%   SYNTAX
%     results = runtests('tStartup')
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
%     The harmonic oscillator is the fixture because its stencil is known
%     in closed form to the last bit, so "the reconstructed stencil matches
%     the analytic solution" is a statement about the startup and not about
%     an oracle.
%
%   EXAMPLE
%     runtests('tStartup', 'Tag', 'contract')
%
%   See also GJTOOLBOX.INTERNAL.CORESTARTUP, GJTOOLBOX.INTERNAL.CORESTEP.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-10 18:10 UTC by Claude Opus 5 (Anthropic).

    properties (TestParameter)
        startupOrder = {4, 8, 9, 12};
    end

    properties (Constant)
        Mu = 3.986004418e14;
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
    methods (Test, TestTags = {'precision'})

        function tOscillatorStencilIsAnalytic(tc, startupOrder)
            % [PRECISION] The reconstructed stencil matches the closed form.
            omega = 1.3;
            h = 0.05;
            r0 = 1;
            v0 = 0;
            [state, report] = tStartup.runStartup(startupOrder, omega, r0, v0, h);
            C = gjToolbox.coeffTables(startupOrder);
            tc.verifyTrue(report.Converged);

            % Every stencil node's acceleration must be -omega^2 times the
            % analytic position there.
            for j = 1:C.M
                k = C.nodes(j);
                rExact = gjToolbox.referenceTruthOscillator(omega, r0, ...
                    v0, k * h);
                aStored = state.Aw(:, j);
                tc.verifyEqual(aStored, -omega ^ 2 * rExact, ...
                    'RelTol', tStartup.stencilTolerance(startupOrder), ...
                    sprintf('node %d', k));
            end
        end

        function tSumsReproduceTheState(tc, startupOrder)
            % [PRECISION] The seed relations hold at the newest node.
            %   s and S are DEFINED so that the tables reconstruct r and v.
            %   If they do not, every later step starts from a state the
            %   kernel does not agree with.
            omega = 1.3;
            h = 0.05;
            [state, ~] = tStartup.runStartup(startupOrder, omega, 1, 0, h);
            C = gjToolbox.coeffTables(startupOrder);
            sHalf = gjToolbox.compensated.value(state.sHalf);
            S = gjToolbox.compensated.value(state.S);
            aTop = state.Aw(:, state.Slot);
            rBack = state.h ^ 2 * (S + state.Aw * C.aSummed(end, :).');
            vBack = state.h * (sHalf + aTop / 2 + ...
                state.Aw * C.bSummed(end, :).');
            tc.verifyEqual(rBack, state.R, 'RelTol', 1e-12);
            tc.verifyEqual(vBack, state.V, 'RelTol', 1e-12);
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'property'})

        function tCentredAndOnesidedAgreeToTheirCost(tc)
            % [PROPERTY] The documented accuracy cost of "onesided".
            %   About one digit, and the point of the test is that it is
            %   about one digit rather than five: a one-sided startup is
            %   the NORMAL case in real processing, where accelerometer
            %   data begins at the start of the span.
            omega = 1;
            h = 0.02;
            [cState, ~] = tStartup.runStartup(8, omega, 1, 0, h, "centred");
            [oState, ~] = tStartup.runStartup(8, omega, 1, 0, h, "onesided");
            % Compare the states both report at their newest node, mapped
            % back to the same instant through the analytic solution.
            cTop = gjToolbox.referenceTruthOscillator(omega, 1, 0, ...
                4 * h);
            oTop = gjToolbox.referenceTruthOscillator(omega, 1, 0, ...
                8 * h);
            cErr = abs(cState.R - cTop) / abs(cTop);
            oErr = abs(oState.R - oTop) / abs(oTop);
            tc.verifyLessThan(cErr, 1e-13);
            tc.verifyLessThan(oErr, 1e-11);
        end

        function tNegativeStepMirrorsTheStencil(tc)
            % [PROPERTY] A backward arc starts as cleanly as a forward one.
            omega = 1;
            [fwd, ~] = tStartup.runStartup(8, omega, 1, 0, 0.02);
            [bwd, ~] = tStartup.runStartup(8, omega, 1, 0, -0.02);
            % The two newest nodes are at +4h and -4h; the oscillator is
            % even in time from this initial condition, so the positions
            % must agree.
            tc.verifyEqual(bwd.R, fwd.R, 'RelTol', 1e-12);
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'contract'})

        function tNonConvergenceErrors(tc)
            % [CONTRACT] v1.8 exited a 50-iteration loop silently.
            %   A step outside the contraction region must ERROR, and the
            %   message must say that the STEP is the problem rather than
            %   the cap.
            f = @() tStartup.runStartup(12, 1, 1, 0, 1.1);
            tc.verifyError(f, 'gjToolbox:startup:noConvergence');
            try
                f();
            catch err
                tc.verifyTrue(contains(err.message, 'Halve the step'));
                tc.verifyTrue(contains(err.message, 'residual'));
            end
        end

        function tAStepThatCannotResolveTheMotionIsRefused(tc)
            % [CONTRACT] THE HOLE WAS BELOW THE REFUSAL BAND, NOT ABOVE IT.
            % Sweeping the step on the LEO fixture at order 8: from 11.8
            % down to 2.4 steps per period the startup refuses with
            % noConvergence, which is right. At TWO steps per period and
            % coarser it converged again - to a spurious fixed point - and
            % gjToolbox.propagate returned a position 30 to 117 orbit radii
            % from the truth with nothing warning at all.
            %
            % THE CORRECTOR CANNOT CATCH THIS AND IT IS NOT ITS FAULT. At
            % h = 2880 s the reported contraction is 6.19e-05, a corrector
            % contracting beautifully, because it really does converge -
            % just not to the right answer. A convergence rate is not a
            % correctness check (decision D-213).
            s = fixtures.leoState();
            dyn = gjToolbox.Dynamics(gjToolbox.referenceTwoBody(s.Mu));
            dyn = dyn.prepare(struct());
            C = gjToolbox.coeffTables(8);
            % h * omega = 3.19, i.e. 1.97 steps per period - past Nyquist.
            h = 2880;
            g = gjToolbox.Grid.fromSeconds(h, C.M - 1 + 6);
            f = @() gjToolbox.internal.coreStartup(dyn, g, s.R0, s.V0, C);
            tc.verifyError(f, 'gjToolbox:startup:unresolved');
            try
                f();
            catch err
                % THE MESSAGE MUST CARRY THE NUMBERS. "No answer" without a
                % number is not actionable, and the number a user needs here
                % is how far past the bound they are.
                tc.verifyTrue(contains(err.message, 'per cycle'), ...
                    'the message says what the step failed to resolve');
                tc.verifyTrue(contains(err.message, '2880'), ...
                    'and names the step it was given');
            end
        end

        function tTheResolvedStepsAreUntouched(tc)
            % [CONTRACT] The other half, and the one that says the guard did
            % not simply break the toolbox: every step the suite actually
            % uses is far below the bound and must still run. Measured
            % h * omega at these steps is 0.27 and 0.40 against a bound of
            % pi, so this is not a near thing.
            s = fixtures.leoState();
            dyn = gjToolbox.Dynamics(gjToolbox.referenceTwoBody(s.Mu));
            dyn = dyn.prepare(struct());
            C = gjToolbox.coeffTables(8);
            for h = [240 360]
                g = gjToolbox.Grid.fromSeconds(h, C.M - 1 + 6);
                st = gjToolbox.internal.coreStartup(dyn, g, s.R0, s.V0, C);
                tc.verifyNotEmpty(st, sprintf('h = %d must still run', h));
            end
        end

        function tAModelWithNoScaleToCompareIsNotRefused(tc)
            % [CONTRACT] The guard estimates omega as sqrt(|a| / |r|), which
            % is a CENTRAL-FORCE estimate. Where there is no scale to compare
            % - zero acceleration, or a state at the origin - there is no
            % frequency to bound, and the guard must stand down rather than
            % invent one. A free particle is not an unresolved orbit.
            % THE GRADIENT IS SUPPLIED so that this test does not raise
            % gjToolbox:dynamics:noGradient. A new warning identifier is a
            % gate failure, and silencing one inside a test would hide it
            % rather than avoid it.
            src = mockDynamicsSource( ...
                Accel = @(t, R, V) zeros(size(R)), ...
                Gradient = @(t, r, v) deal(zeros(3), zeros(3)));
            dyn = gjToolbox.Dynamics(src);
            dyn = dyn.prepare(struct());
            C = gjToolbox.coeffTables(8);
            g = gjToolbox.Grid.fromSeconds(1e6, C.M - 1 + 6);
            st = gjToolbox.internal.coreStartup(dyn, g, [1; 0; 0], [0; 1; 0], C);
            tc.verifyNotEmpty(st, 'no acceleration means no bound to break');
        end

        function tForceModelIsNeverCalledOutsideTheStencil(tc)
            % [CONTRACT] Centred stays inside [-half*h, +half*h]; onesided
            %   never goes before t0. A model that has no data before the
            %   arc must be able to trust this.
            for mode = ["centred", "onesided"]
                src = mockDynamicsSource(Accel = @(t, R, V) -R);
                dyn = gjToolbox.Dynamics(src, ValidateGradient = false, ...
                    FiniteDifferenceFallback = false);
                dyn = dyn.prepare(struct('Span', [0 100], ...
                    'StencilSpan', [-100 100]));
                g = gjToolbox.Grid.fromSeconds(0.05, 200);
                C = gjToolbox.coeffTables(8);
                log = dyn.Source.Log;
                log.reset();
                gjToolbox.internal.coreStartup(dyn, g, 1, 0, C, Mode = mode);
                half = C.half * 0.05;
                if mode == "centred"
                    tc.verifyGreaterThanOrEqual(min(log.Times), -half);
                    tc.verifyLessThanOrEqual(max(log.Times), half);
                else
                    tc.verifyGreaterThanOrEqual(min(log.Times), 0);
                end
            end
        end

        function tBaseNodeMovesEveryEvaluation(tc)
            % [CONTRACT] A stencil hung from node b is evaluated at nodes
            %   b..b+M-1 and NOWHERE ELSE.
            %
            %   THIS IS THE CHECK THAT WAS MISSING, and its absence cost a
            %   factor of 1e9. coreStartup evaluates the model in three
            %   places - the RK4 seed, the first pass over the stencil,
            %   and the fixed-point iteration - and only the third had
            %   lost its base node. For as long as every startup began at
            %   node 0 that was invisible, because base was zero. A
            %   restart at a breakpoint then SEEDED from the breakpoint
            %   and ITERATED at the start of the arc, so on a
            %   discontinuous model the converged stencil was built out of
            %   the OLD side of the jump - the one thing a restart exists
            %   not to do. The sibling test above passes with the defect
            %   in place, because it only ever asks for base zero.
            h = 0.05;
            base = 37;
            src = mockDynamicsSource(Accel = @(t, R, V) -R);
            dyn = gjToolbox.Dynamics(src, ValidateGradient = false, ...
                FiniteDifferenceFallback = false);
            dyn = dyn.prepare(struct('Span', [0 10], ...
                'StencilSpan', [0 10]));
            g = gjToolbox.Grid.fromSeconds(h, 200);
            C = gjToolbox.coeffTables(8);
            log = dyn.Source.Log;
            log.reset();
            gjToolbox.internal.coreStartup(dyn, g, 1, 0, C, Mode = "onesided", ...
                BaseNode = base);
            tc.verifyGreaterThanOrEqual(min(log.Times), base * h - 1e-12);
            tc.verifyLessThanOrEqual(max(log.Times), ...
                (base + C.M - 1) * h + 1e-12);
        end

        function tBudgetCountsEveryEvaluation(tc)
            % [SPEED] Including all four of every RK4 step (rule R6).
            %   The Python mirror's first version counted only the
            %   iteration and reported 54 where the truth is 86. The
            %   assertion is a ratio to the stencil size, which is what
            %   P-13 asks to be small.
            [~, report] = tStartup.runStartup(8, 1, 1, 0, 0.05);
            tc.verifyGreaterThan(report.ForceEvals, 60, ...
                'the RK4 starter''s evaluations are not being counted');
            tc.verifyLessThan(report.ForceEvals / 9, 12);
            tc.verifyLessThanOrEqual(report.Iterations, 8);
        end

        function tSeededModeChecksItsStencil(tc)
            % [CONTRACT] A wrong-sized seed is a caller error, named.
            dyn = tStartup.dynamics(1);
            g = gjToolbox.Grid.fromSeconds(0.05, 100);
            C = gjToolbox.coeffTables(8);
            tc.verifyError(@() gjToolbox.internal.coreStartup(dyn, g, 1, 0, C, ...
                Mode = "seeded"), 'gjToolbox:startup:seed');
            tc.verifyError(@() gjToolbox.internal.coreStartup(dyn, g, 1, 0, C, ...
                Mode = "seeded", Seed = struct('A', zeros(1, 1, 3))), ...
                'gjToolbox:startup:seed');
        end

        function tUnknownModeAndBadSizesError(tc)
            % [CONTRACT] Every documented refusal.
            dyn = tStartup.dynamics(1);
            g = gjToolbox.Grid.fromSeconds(0.05, 100);
            C = gjToolbox.coeffTables(8);
            tc.verifyError(@() gjToolbox.internal.coreStartup(dyn, g, 1, 0, C, ...
                Mode = "guess"), 'gjToolbox:startup:mode');
            tc.verifyError(@() gjToolbox.internal.coreStartup(dyn, g, [1 2], 0, C), ...
                'gjToolbox:startup:size');
            short = gjToolbox.Grid.fromSeconds(0.05, 2);
            tc.verifyError(@() gjToolbox.internal.coreStartup(dyn, short, 1, 0, C), ...
                'gjToolbox:startup:size');
        end

        function tAnEmptyStateIsASizeError(tc)
            % [CONTRACT] Nothing to converge is not non-convergence (D-285).
            %   Measured before: R0 = V0 = zeros(1, 0) ran the iteration on
            %   no numbers and raised noConvergence with a blank residual
            %   and the advice to halve the step.
            dyn = tStartup.dynamics(1);
            g = gjToolbox.Grid.fromSeconds(0.05, 100);
            C = gjToolbox.coeffTables(8);
            tc.verifyError(@() gjToolbox.internal.coreStartup(dyn, g, ...
                zeros(1, 0), zeros(1, 0), C), 'gjToolbox:startup:size');
        end

        function tNonConvergenceCountsThisStartupsEvaluations(tc)
            % [CONTRACT] The cost in the message is this call's (D-285).
            %   ORACLE: the Budget's count across the failed call. The
            %   message reported dyn.Budget.total, the Budget's lifetime
            %   count, so a second startup on the same dynamics was charged
            %   for the first one too: measured 330 reported for a call that
            %   spent 217.
            dyn = tStartup.dynamics(1);
            g = gjToolbox.Grid.fromSeconds(1.1, 100);
            C = gjToolbox.coeffTables(12);
            gjToolbox.internal.coreStartup(dyn, gjToolbox.Grid.fromSeconds( ...
                0.05, 100), 1, 0, C);
            before = dyn.Budget.total;
            try
                gjToolbox.internal.coreStartup(dyn, g, 1, 0, C);
                tc.assertFail('the startup converged at h*omega = 1.1');
            catch err
                tc.assertEqual(err.identifier, 'gjToolbox:startup:noConvergence');
                n = str2double(regexp(err.message, ...
                    'and (\d+) force evaluations', 'tokens', 'once'));
                tc.verifyEqual(n, dyn.Budget.total - before, err.message);
            end
        end
    end

    % =====================================================================
    methods (Static)

        function dyn = dynamics(omega)
            %DYNAMICS A prepared ONE-dimensional oscillator.
            %   gjToolbox.referenceOscillator expands a scalar frequency to
            %   three components, which is right for a user and wrong here:
            %   a scalar state makes the stencil assertions readable and
            %   makes a shape error impossible to mistake for a value
            %   error.
            src = gjToolbox.FunctionHandleSource( ...
                @(t, R, V) -omega ^ 2 .* R, StateSize = 1, ...
                Vectorized = "on", ...
                Gradient = @(t, r, v) deal(-omega ^ 2, 0));
            dyn = gjToolbox.Dynamics(src);
            dyn = dyn.prepare(struct());
        end

        function tol = stencilTolerance(order)
            %STENCILTOLERANCE What the stencil can reproduce, by order.
            %   IT IS NOT ONE NUMBER, AND THE REASON IS NOT SLOPPINESS.
            %   The converged stencil is a FIXED POINT of the startup's
            %   own relations, so what it reproduces is the METHOD's
            %   solution at that order, not the analytic one. Below about
            %   order 6 the gap to the closed form is truncation and above
            %   it is roundoff, so a single bound is either unreachable at
            %   the bottom or vacuous at the top.
            %
            %   MEASURED IN tools/python/gj_kernel_mirror, at omega = 1.3
            %   and h = 0.05 (h*omega = 0.065), centred startup, as the
            %   worst relative error over every stencil node:
            %     order  2  1.6e-10     order  3  8.9e-10
            %     order  4  3.4e-13     order  5  2.4e-12
            %     order  6  1.2e-15     order  8  1.4e-16
            %     order  9  2.8e-16     order 10-14  2.8e-16
            %   The bound is ten times the measured figure, which leaves
            %   room for a different platform's rounding and none for a
            %   lost order. A flat 1e-13 asserted the order-8 figure at
            %   every order and was unreachable at 4 and 5.
            if order <= 3
                tol = 1e-8;
            elseif order <= 5
                tol = 3e-11;
            elseif order <= 7
                tol = 1e-13;
            else
                tol = 1e-14;
            end
        end

        function [state, report] = runStartup(order, omega, r0, v0, h, ...
                mode)
            %RUNSTARTUP A startup on the one-dimensional oscillator.
            %   NOT CALLED "run". matlab.unittest seals a method of that
            %   name on every TestCase, so a static helper called run stops
            %   the whole class from LOADING - which the runner reports as
            %   "nothing in this file ran", not as a failure. Found on the
            %   MATLAB tier; no static check sees it.
            if nargin < 6
                mode = "centred";
            end
            dyn = tStartup.dynamics(omega);
            g = gjToolbox.Grid.fromSeconds(h, 400);
            C = gjToolbox.coeffTables(order);
            [state, report] = gjToolbox.internal.coreStartup(dyn, g, r0, v0, C, ...
                Mode = mode);
        end
    end
end
