classdef tEvents < matlab.unittest.TestCase
%TEVENTS Tests for event location on the native interpolant.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    an identity that must hold for all inputs in a set
%     [CONTRACT]    the documented interface: shapes, identifiers, gate rules
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [SPEED]       cost, in force evaluations first and seconds second
%     [REGRESSION]  frozen fixture comparison
%
%   THE APOGEE TEST HAS AN ANALYTIC ANSWER, which is why it is the one that
%   matters: r.v = 0 at apogee, and gjToolbox.referenceKepler gives the time
%   of apogee in closed form from the elements. Everything else here is
%   about the machinery - direction filtering, terminal events, iteration
%   counts - and could be right while the located time was wrong.
%
%   SYNTAX
%     results = runtests('tEvents')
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
%     Every located state is checked against the event function itself: the
%     value at the located time must be zero to 1e-12 relative to its own
%     scale. That is a property of the location and needs no external truth.
%
%   EXAMPLE
%     runtests('tEvents', 'Tag', 'unit')
%
%   See also GJTOOLBOX.INTERNAL.COREEVENTS, GJTOOLBOX.INTERNAL.COREINTERPOLANT.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-10 18:10 UTC by Claude Opus 5 (Anthropic).

    properties (Constant)
        Mu = 3.986004418e14;
        Rp = 6.878e6;
        Ecc = 0.3;
    end

    methods (TestClassSetup)
        function addPaths(tc)
            import matlab.unittest.fixtures.PathFixture
            here = fileparts(mfilename('fullpath'));
            tc.applyFixture(PathFixture(fullfile(fileparts(here), ...
                'toolbox')));
            % mockDynamicsSource and callCounter live beside this file.
            tc.applyFixture(PathFixture(here));
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'unit'})

        function tApogeeMatchesTheAnalyticTime(tc)
            % [UNIT] Locate r.v = 0 and compare with half a period.
            %   The state starts at perigee, so apogee is exactly half a
            %   Keplerian period later. That is an analytic answer and not
            %   an oracle's opinion. THE BOUND IS THE L4 SPECIFICATION'S,
            %   1e-9 s, at h = 20 s; measured 9.1e-13 s (decision D-265).
            %   It was 1e-6 s, a thousandfold margin that would have let a
            %   located time drift by a microsecond unseen.
            a = tEvents.Rp / (1 - tEvents.Ecc);
            period = 2 * pi * sqrt(a ^ 3 / tEvents.Mu);
            tApogee = period / 2;

            h = 20;
            fcn = @(t, r, v) deal(dot(r, v), 0, 0);
            [te, ye, ie, ~, evals] = tEvents.locate(fcn, h, tApogee);
            tc.verifyNumElements(te, 1);
            tc.verifyEqual(te, tApogee, 'AbsTol', 1e-9, ...
                'the located apogee is more than a nanosecond out');
            tc.verifyEqual(ie, 1);
            tc.verifyLessThan(abs(dot(ye.R(:, :, 1), ye.V(:, :, 1))) / ...
                (norm(ye.R(:, :, 1)) * norm(ye.V(:, :, 1))), 1e-12);
            tc.verifyLessThan(evals, 14, ...
                'Brent needed more calls than bisection would have saved');
        end

        function tDirectionFiltersBeforeRefining(tc)
            % [UNIT] A falling crossing is invisible to a rising detector.
            h = 20;
            a = tEvents.Rp / (1 - tEvents.Ecc);
            period = 2 * pi * sqrt(a ^ 3 / tEvents.Mu);
            tApogee = period / 2;
            % r.v goes from positive to negative at apogee, so direction
            % -1 finds it and +1 does not.
            falling = @(t, r, v) deal(dot(r, v), 0, -1);
            rising = @(t, r, v) deal(dot(r, v), 0, +1);
            [teF, ~, ~] = tEvents.locate(falling, h, tApogee);
            [teR, ~, ~] = tEvents.locate(rising, h, tApogee);
            tc.verifyNumElements(teF, 1);
            tc.verifyEmpty(teR);
        end

        function tTerminalEventStopsAtTheEvent(tc)
            % [CONTRACT] Not at the next node.
            h = 20;
            a = tEvents.Rp / (1 - tEvents.Ecc);
            period = 2 * pi * sqrt(a ^ 3 / tEvents.Mu);
            fcn = @(t, r, v) deal(dot(r, v), 1, 0);
            [te, ~, ~, stop] = tEvents.locate(fcn, h, period / 2);
            tc.verifyTrue(stop);
            tc.verifyNumElements(te, 1);
        end

        function tNoCrossingReturnsEmpty(tc)
            % [UNIT] A step with no event costs two calls and says nothing.
            h = 20;
            never = @(t, r, v) deal(1, 0, 0);
            [te, ~, ie, stop, evals] = tEvents.locate(never, h, 600);
            tc.verifyEmpty(te);
            tc.verifyEmpty(ie);
            tc.verifyFalse(stop);
            tc.verifyEqual(evals, 2);
        end

        function tEveryApogeeOfTheArcIsLocated(tc)
            % [UNIT] D-142's own arc: two apogees, both in the MIDDLE of it.
            %   gjToolbox.propagate used to look inside the last step of
            %   each segment and nowhere else, and on this arc it returned
            %   no event at all (D-152). Both apogees lie many steps from
            %   either end, and the arc has no breakpoint to hide behind.
            %
            %   THE TOLERANCE BOUNDS THE INTEGRATION, NOT THE LOCATOR.
            %   Starting at perigee, apogee is at exactly (k + 1/2) periods.
            %   The located times were measured 2.8e-9 s and 1.3e-8 s out,
            %   through the old path with each apogee put in the last step
            %   (D-152), and the same again through this one. That error is
            %   the along-track position error over the apogee speed: 8.9e-5
            %   m against gjToolbox.referenceKepler at 10 020 s, over 6507
            %   m/s, is 1.4e-8 s. The locator's own share, 4 eps on sigma, is
            %   5e-14 s. So 4e-8 s is three times the dominant term, at the
            %   later apogee where it is largest.
            mu = tEvents.Mu;
            rp = tEvents.Rp;
            r0 = [rp; 0; 0];
            v0 = [0; 1.05 * sqrt(mu / rp); 0];
            a = 1 / (2 / rp - 1.05 ^ 2 / rp);
            period = 2 * pi * sqrt(a ^ 3 / mu);
            apogee = @(t, r, v) deal(dot(r, v), 0, -1);
            sol = gjToolbox.propagate(gjToolbox.referenceTwoBody(mu), ...
                [0 16200], r0, v0, ...
                gjToolbox.Options(Order = 8, Step = 60, Events = apogee));
            tc.assertNumElements(sol.Events.T, 2, ['not both apogees of ' ...
                'the arc were located; D-142 returned none']);
            tc.verifyEqual(sol.Events.T, [0.5 1.5] * period, 'AbsTol', ...
                4e-8, 'a located apogee is not at the analytic time');
            tc.verifyEqual(sol.Events.Index, [1 1]);
            for e = 1:2
                r = sol.Events.R(:, 1, e);
                v = sol.Events.V(:, 1, e);
                tc.verifyLessThan(abs(dot(r, v)) / (norm(r) * norm(v)), ...
                    1e-12, 'the located state does not satisfy r.v = 0');
            end
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'contract'})

        function tAnOutputTimeAfterATerminalEventIsNotOutput(tc)
            % [CONTRACT] The run does not reach it, so nothing is made up
            %   for it (D-190). The times it does reach are output exactly
            %   as the uninterrupted run outputs them.
            mu = tEvents.Mu;
            r0 = [tEvents.Rp; 0; 0];
            v0 = [0; 1.05 * sqrt(mu / tEvents.Rp); 0];
            dyn = gjToolbox.referenceTwoBody(mu);
            stopped = gjToolbox.propagate(dyn, [0 16200], r0, v0, ...
                gjToolbox.Options(Order = 8, Step = 60, ...
                OutputTimes = [500 3000 900], ...
                Events = @(t, r, v) deal(t - 1000, 1, 0)));
            full = gjToolbox.propagate(dyn, [0 16200], r0, v0, ...
                gjToolbox.Options(Order = 8, Step = 60, ...
                OutputTimes = [500 900]));
            tc.verifyEqual(stopped.Output.T, [500; 900], ...
                'a time after the terminal event was output');
            tc.verifyEqual(stopped.Output.R, full.Output.R, 'AbsTol', 0);
            tc.verifyEqual(stopped.Output.V, full.Output.V, 'AbsTol', 0);
        end

        function tLocatingEventsCostsNoForceEvaluations(tc)
            % [CONTRACT] The reverse contract of gjToolbox.DynamicsSource
            %   now promises a force model that event location never calls
            %   accel() - it reads the integrator's own interpolant. A
            %   model that tabulates data by time can therefore size its
            %   cache from the grid alone, which is the reason the promise
            %   is worth writing down (I7 of issue #22).
            %
            %   gjToolbox.internal.coreEvents has no Dynamics argument, so at that
            %   level the promise is structural. What a force model
            %   actually cares about is the WHOLE RUN, so it is measured
            %   there: the same arc, with and without an event function,
            %   must cost the same number of force evaluations.
            mu = tEvents.Mu;
            a = tEvents.Rp / (1 - tEvents.Ecc);
            period = 2 * pi * sqrt(a ^ 3 / mu);
            h = 20;
            % THREE QUARTERS OF A PERIOD, so the arc's one crossing of r.v -
            % the apogee - lies in the middle of it: every step is examined
            % (D-153), and a locator that called the force model would pay
            % on every one of them. Not a whole period: the perigee that
            % closes it would put a crossing in the last step, where the old
            % driver looked, and the test would pass on the defect.
            span = [0, ceil(0.75 * period / h) * h];
            src = gjToolbox.FunctionHandleSource( ...
                @(t, R, V) -mu .* R ./ vecnorm(R) .^ 3, ...
                StateSize = 3, Vectorized = "on");
            dyn = gjToolbox.Dynamics(src, ValidateGradient = false, ...
                FiniteDifferenceFallback = false);
            r0 = [tEvents.Rp; 0; 0];
            v0 = [0; sqrt(mu / tEvents.Rp * (1 + tEvents.Ecc)); 0];
            quiet = gjToolbox.Options(Order = 8, Step = h);
            % NON-TERMINAL, and that is not a detail: a terminal event
            % stops the run at the apogee, so the two arcs would cover
            % different spans and the counts would differ for a reason
            % that has nothing to do with what is being measured.
            watched = gjToolbox.Options(Order = 8, Step = h, ...
                Events = @(t, r, v) deal(dot(r, v), 0, 0));
            plain = gjToolbox.propagate(dyn, span, r0, v0, quiet);
            looked = gjToolbox.propagate(dyn, span, r0, v0, watched);
            tc.verifyNotEmpty(looked.Events.T, ...
                ['no event was located, so this test measured two ' ...
                 'identical runs and asserted nothing']);
            tc.verifyEqual(looked.Diagnostics.ForceEvals.total, ...
                plain.Diagnostics.ForceEvals.total, ...
                'locating the apogee cost force evaluations');
        end

        function tDirectionIsReadInIntegrationOrderAsOde45ReadsIt(tc)
            % [CONTRACT] On a backward arc +1 fires where the value FALLS
            %   in time (decision D-307). ORACLE: MATLAB's ode45 on the
            %   same orbit and the same event function, with tspan
            %   [5820 0], which reports 1457.13 s for +1 and 4371.39 s for
            %   -1 - the reverse of its forward run. x(t) = R cos(n t) on
            %   a circular orbit falls through zero at T/4 and rises at
            %   3T/4, both in closed form. The MATLAB engine runs on a
            %   fixture with a breakpoint between the two crossings, so
            %   the backward arc also restarts; the native engine runs
            %   when it is built, on nativeJ2Source, whose J2 moves the
            %   crossings by up to 14.3 s (measured).
            %
            %   THE BOUNDS: two body, the L4 specification's 1e-9 s;
            %   measured 2.5e-12 s, forward and backward. J2 identifies
            %   the crossing only: 60 s, four times the measured shift and
            %   fifty times less than the 2914 s between the crossings.
            mu = tEvents.Mu;
            R = 7.0e6;
            n = sqrt(mu / R ^ 3);
            period = 2 * pi / n;
            tEnd = 5820;
            r0 = [R; 0; 0];
            v0 = [0; R * n; 0];
            r1 = R * [cos(n * tEnd); sin(n * tEnd); 0];
            v1 = R * n * [-sin(n * tEnd); cos(n * tEnd); 0];
            falls = period / 4;
            rises = 3 * period / 4;
            runs = {tEvents.restartDynamics(2910), 1e-9};
            if gjToolbox.nativeStepper("available")
                runs(end + 1, :) = {gjToolbox.Dynamics(nativeJ2Source(), ...
                    Binding = "native", FiniteDifferenceFallback = false), 60};
            end
            for k = 1:size(runs, 1)
                [dyn, tol] = runs{k, :};
                at = @(d, tspan, r, v, h) gjToolbox.propagate(dyn, tspan, ...
                    r, v, gjToolbox.Options(Order = 8, Step = h, ...
                    Events = @(t, rr, vv) deal(rr(1), 0, d))).Events.T;
                tc.verifyEqual(at(+1, [0 tEnd], r0, v0, 30), rises, ...
                    'AbsTol', tol, 'forward, +1 is not the rising crossing');
                tc.verifyEqual(at(-1, [0 tEnd], r0, v0, 30), falls, ...
                    'AbsTol', tol, 'forward, -1 is not the falling crossing');
                tc.verifyEqual(at(+1, [tEnd 0], r1, v1, -30), falls, ...
                    'AbsTol', tol, ['backward, +1 does not fire where the ' ...
                    'value falls in time, as ode45 does']);
                tc.verifyEqual(at(-1, [tEnd 0], r1, v1, -30), rises, ...
                    'AbsTol', tol, ['backward, -1 does not fire where the ' ...
                    'value rises in time, as ode45 does']);
                tc.verifyEqual(at(0, [tEnd 0], r1, v1, -30), [rises falls], ...
                    'AbsTol', tol, ['backward, 0 does not list both ' ...
                    'crossings in integration order']);
            end
        end

        function tBadSignatureIsNamed(tc)
            % [CONTRACT] The MATLAB ODE convention, or a clear refusal.
            h = 20;
            oneOutput = @(t, r, v) dot(r, v);
            tc.verifyError(@() tEvents.locate(oneOutput, h, 600), ...
                'gjToolbox:events:signature');
            mismatched = @(t, r, v) deal([1 2], 0, 0);
            tc.verifyError(@() tEvents.locate(mismatched, h, 600), ...
                'gjToolbox:events:signature');
        end

        function tSeveralEventsAtOnce(tc)
            % [CONTRACT] A vector event function: BOTH components are
            %   located, both are reported, and coincident roots do not
            %   collapse into one.
            %
            %   THE TWO ROOTS ARE THE SAME INSTANT, AND THAT IS THE CASE
            %   WORTH TESTING. The orbit starts at perigee on the +x axis
            %   and stays in the xy-plane, so at apogee r.v = 0 and r(2)
            %   = 0 together. An earlier version of this test asserted ONE
            %   event here, which asserted the algebra wrongly: the second
            %   component really does cross, and a locator that reported
            %   only one would be dropping an event a user asked for.
            %
            %   The ORDER of two coincident roots is not asserted. They
            %   are sorted by the located sigma and the two sigmas differ
            %   in the last bits, so which comes first is a property of
            %   Brent's last iteration, not of the toolbox.
            a = tEvents.Rp / (1 - tEvents.Ecc);
            period = 2 * pi * sqrt(a ^ 3 / tEvents.Mu);
            tApogee = period / 2;
            h = 20;
            both = @(t, r, v) deal([dot(r, v); r(2)], [0; 0], [0; 0]);
            [te, ~, ie] = tEvents.locate(both, h, tApogee);
            tc.verifyNumElements(te, 2);
            tc.verifyEqual(sort(ie(:).'), [1 2]);
            % The L4 bound, 1e-9 s, as for the single apogee; measured
            % 1.8e-12 s for the later of the two (decision D-265).
            tc.verifyEqual(te, tApogee * [1 1], 'AbsTol', 1e-9, ...
                'a coincident pair is not at the analytic apogee');
            tc.verifyGreaterThanOrEqual(diff(te), 0, ...
                'events are not reported earliest first');
        end

        function tTheEventFunctionIsCalledOnceAtEveryNode(tc)
            % [CONTRACT] One call per reported node, whatever produced it.
            %   D-153's cost, and its coverage in one number. The arc has a
            %   startup, stepped spans and a restart at a breakpoint, so its
            %   nodes come from all three sources; an event function that
            %   never crosses must then have been called exactly once for
            %   every node the Solution reports. Fewer is an interval nobody
            %   looked at - the old driver made two calls per segment - and
            %   more is a node evaluated twice, which is how a crossing
            %   within rounding of a node gets reported twice.
            counter = callCounter(Inf);
            % tick() counts and returns false; 0 * false keeps the value 1.
            never = @(t, r, v) deal(1 + 0 * counter.tick(), 0, 0);
            sol = gjToolbox.propagate(tEvents.restartDynamics(1800), ...
                [0 3600], [tEvents.Rp; 0; 0], ...
                [0; sqrt(tEvents.Mu / tEvents.Rp); 0], ...
                gjToolbox.Options(Order = 8, Step = 60, Events = never));
            tc.assertEqual(sol.Plan.Breakpoints.ReseedMode, "restart", ...
                'the fixture no longer restarts at its breakpoint');
            tc.verifyEmpty(sol.Events.T);
            tc.verifyEqual(counter.Count, numel(sol.T), sprintf(['%d ' ...
                'event-function calls for %d reported nodes'], ...
                counter.Count, numel(sol.T)));
        end

        function tEventsInsideTheStartupAndARestartStencilAreLocated(tc)
            % [CONTRACT] The nodes a stepper did not produce are searched.
            %   A startup converges its nodes together and a restart does
            %   the same after a breakpoint (D-56, D-57); no stepper call
            %   ever closes a step on them, so a locator that only followed
            %   the stepper would pass over them. Four TIME events, one per
            %   place: 90 s inside the centred startup's stencil, whose top
            %   is node Order/2 = 4 at 240 s; 1000 s in a stepped span; and
            %   1830 s and 2250 s inside the restart's forward stencil, which
            %   runs M - 1 = 8 nodes on from the breakpoint at 1800 s, to
            %   2280 s.
            %
            %   A time event has an exact answer, so the tolerance bounds the
            %   locator alone: Brent stops within 4 eps of sigma, 5e-14 s at
            %   h = 60 s, and the reported offset grid.offset(j) + sigma * h
            %   rounds within eps(2280) = 4.5e-13 s. 1e-12 s is twice their
            %   sum.
            %
            %   AND THE LOCATED STATE IS CHECKED, because the TIME of a time
            %   event is right whatever the interpolant says: with the
            %   stencil's base left at its newest node, every time here still
            %   came out exact and this test passed on the defect. The state
            %   is compared with gjToolbox.referenceKepler, the mock's force
            %   being two-body and its breakpoint a declaration only. The
            %   largest difference measured was 1.04e-8 m and 4.5e-11 m/s,
            %   the size of the arc's own error at the neighbouring nodes
            %   (1.03e-8 m at 2220 s), so that error dominates; the bounds
            %   are three times it. A base on the wrong node misses by
            %   kilometres.
            tk = [90; 1000; 1830; 2250];
            at = @(t, r, v) deal(t - tk, zeros(4, 1), zeros(4, 1));
            sol = gjToolbox.propagate(tEvents.restartDynamics(1800), ...
                [0 3600], [tEvents.Rp; 0; 0], ...
                [0; sqrt(tEvents.Mu / tEvents.Rp); 0], ...
                gjToolbox.Options(Order = 8, Step = 60, Events = at));
            tc.assertEqual(sol.Plan.Breakpoints.ReseedMode, "restart", ...
                'the fixture no longer restarts at its breakpoint');
            tc.assertNumElements(sol.Events.T, 4, ...
                'an event inside a stencil was not located');
            tc.verifyEqual(sol.Events.T, tk.', 'AbsTol', 1e-12);
            tc.verifyEqual(sol.Events.Index, 1:4);
            for e = 1:4
                [rK, vK] = gjToolbox.referenceKepler([tEvents.Rp; 0; 0], ...
                    [0; sqrt(tEvents.Mu / tEvents.Rp); 0], tk(e), tEvents.Mu);
                tc.verifyLessThan(norm(sol.Events.R(:, 1, e) - rK(:)), ...
                    3e-8, sprintf(['the state located at %g s is not on ' ...
                    'the orbit'], tk(e)));
                tc.verifyLessThan(norm(sol.Events.V(:, 1, e) - vK(:)), ...
                    1.5e-10, sprintf(['the velocity located at %g s is ' ...
                    'not on the orbit'], tk(e)));
            end
        end

        function tATerminalEventEndsTheRunAtTheNodeClosingItsStep(tc)
            % [CONTRACT] D-154, and every consequence it claims.
            %   The stepper has passed a terminal event by the time it is
            %   found, so the run steps again to the node that closes the
            %   event's step. What must then hold: the run ends at that node
            %   and not later; the trajectory is the non-terminal run's,
            %   bit for bit, up to it; the SUMS - what restart() continues
            %   from - are those of a run whose span ends there, bit for bit;
            %   and the price is exactly that run's stepping, charged.
            mu = tEvents.Mu;
            rp = tEvents.Rp;
            r0 = [rp; 0; 0];
            v0 = [0; 1.05 * sqrt(mu / rp); 0];
            dyn = gjToolbox.referenceTwoBody(mu);
            watch = @(term) gjToolbox.Options(Order = 8, Step = 60, ...
                Events = @(t, r, v) deal(dot(r, v), term, -1));
            full = gjToolbox.propagate(dyn, [0 16200], r0, v0, watch(0));
            stopped = gjToolbox.propagate(dyn, [0 16200], r0, v0, watch(1));
            tc.assertNumElements(stopped.Events.T, 1, ...
                'a terminal event did not stop the run at the first apogee');
            te = stopped.Events.T;
            tc.verifyEqual(te, full.Events.T(1), ['the terminal run ' ...
                'located the apogee differently from the run it stops']);
            K = numel(stopped.T);
            tc.verifyLessThan(stopped.T(K - 1), te, ...
                'the run ended a step or more after the event');
            tc.verifyGreaterThanOrEqual(stopped.T(K), te, ...
                'the run ended before the event');
            tc.verifyEqual(stopped.R, full.R(1:K, :), ['the second pass ' ...
                'did not reproduce the first to the bit']);
            tc.verifyEqual(stopped.V, full.V(1:K, :));

            upTo = gjToolbox.propagate(dyn, [0 stopped.T(K)], r0, v0, ...
                gjToolbox.Options(Order = 8, Step = 60));
            tc.verifyEqual(stopped.Sums, upTo.Sums, ['the stored sums are ' ...
                'not those of a run ending at the same node']);
            spentStopped = stopped.Diagnostics.ForceEvals;
            spentUpTo = upTo.Diagnostics.ForceEvals;
            tc.verifyEqual(spentStopped.total, ...
                full.Diagnostics.ForceEvals.total + spentUpTo.total - ...
                spentUpTo.byPhase.startup, ['the second pass is not charged ' ...
                'as exactly the steps a run to that node takes']);

            % AND INSIDE THE STARTUP'S STENCIL the first node with a complete
            % state is the stencil's top, node Order/2 = 4 at 240 s.
            early = gjToolbox.propagate(dyn, [0 16200], r0, v0, ...
                gjToolbox.Options(Order = 8, Step = 60, ...
                Events = @(t, r, v) deal(t - 90, 1, 0)));
            tc.verifyEqual(early.Events.T, 90, 'AbsTol', 1e-12);
            tc.verifyEqual(early.T(:).', 0:60:240, ['a terminal event ' ...
                'inside the startup did not end the run at its top node']);
        end

        function tAMalformedSpanIsRefusedByName(tc)
            % [CONTRACT] Every span that would leave an interval unseen.
            %   Each of these would otherwise run and return fewer events
            %   than the arc holds, which is D-142 again with a different
            %   cause. A well-formed call is made first, so the refusals are
            %   refusals of the defect and not of the fixture.
            [dyn, g, C, s0] = tEvents.startedArc(60, 40);
            [s1, out] = gjToolbox.internal.coreStep(dyn, g, s0, C, ...
                LastNode = s0.Node + 10);
            fcn = @(t, r, v) deal(1, 0, 0);
            [~, ~, ~, ~, ~, seed] = gjToolbox.internal.coreEvents(fcn, s0, C, g, ...
                Span = struct('Nodes', s0.Node, 'R', s0.R, 'V', s0.V));
            [~, ~, ~, ~, evals, scan] = gjToolbox.internal.coreEvents(fcn, s0, C, ...
                g, Span = out, Scan = seed);
            tc.verifyEqual(scan.Node, s1.Node);
            tc.verifyEqual(evals, 10, 'one call per node, and no more');

            f = @(state, span, sc) gjToolbox.internal.coreEvents(fcn, state, C, g, ...
                Span = span, Scan = sc);
            late = seed;
            late.Node = seed.Node - 1;
            tc.verifyError(@() f(s0, out, late), 'gjToolbox:events:span', ...
                'a span that skips a step after the sequence was accepted');
            gap = out;
            gap.Nodes(5:end) = gap.Nodes(5:end) + 1;
            tc.verifyError(@() f(s0, gap, seed), 'gjToolbox:events:span', ...
                'non-consecutive nodes were accepted');
            tc.verifyError(@() f(s0, rmfield(out, 'A'), seed), ...
                'gjToolbox:events:span', ['stepped nodes without their ' ...
                'accelerations were accepted']);
            tc.verifyError(@() f(s1, out, seed), 'gjToolbox:events:span', ...
                'a span read against a window that does not hold it');
        end
    end

    % =====================================================================
    methods (Static)

        function [te, ye, ie, stop, evals] = locate(fcn, h, tTarget)
            %LOCATE Step until TTARGET falls inside the last step, then look.
            mu = tEvents.Mu;
            r0 = [tEvents.Rp; 0; 0];
            v0 = [0; sqrt(mu / tEvents.Rp * (1 + tEvents.Ecc)); 0];
            src = gjToolbox.FunctionHandleSource( ...
                @(t, R, V) -mu .* R ./ vecnorm(R) .^ 3, ...
                StateSize = 3, Vectorized = "on");
            dyn = gjToolbox.Dynamics(src, ValidateGradient = false, ...
                FiniteDifferenceFallback = false);
            dyn = dyn.prepare(struct());
            N = ceil(tTarget / h) + 20;
            g = gjToolbox.Grid.fromSeconds(h, N);
            C = gjToolbox.coeffTables(8);
            state = gjToolbox.internal.coreStartup(dyn, g, r0, v0, C);
            target = ceil(tTarget / h);
            state = gjToolbox.internal.coreStep(dyn, g, state, C, ...
                LastNode = target, Collect = false);
            [te, ye, ie, stop, evals] = gjToolbox.internal.coreEvents(fcn, state, ...
                C, g);
        end

        function [dyn, g, C, state] = startedArc(h, N)
            %STARTEDARC The eccentric two-body fixture, started and prepared.
            %   INPUTS   h  double [1x1] s;  N  double [1x1] nodes in the grid
            %   OUTPUTS  dyn, g, C, and the centred startup's state
            mu = tEvents.Mu;
            src = gjToolbox.FunctionHandleSource( ...
                @(t, R, V) -mu .* R ./ vecnorm(R) .^ 3, ...
                StateSize = 3, Vectorized = "on");
            dyn = gjToolbox.Dynamics(src, ValidateGradient = false, ...
                FiniteDifferenceFallback = false);
            dyn = dyn.prepare(struct());
            g = gjToolbox.Grid.fromSeconds(h, N);
            C = gjToolbox.coeffTables(8);
            state = gjToolbox.internal.coreStartup(dyn, g, [tEvents.Rp; 0; 0], ...
                [0; sqrt(mu / tEvents.Rp * (1 + tEvents.Ecc)); 0], C);
        end

        function dyn = restartDynamics(breakAt)
            %RESTARTDYNAMICS Two-body, with a declared breakpoint at BREAKAT.
            %   The breakpoint's kind is unstated, which the plan reads as a
            %   genuine discontinuity and restarts at (tPlan pins that).
            %   INPUTS   breakAt  double [1x1] s
            %   OUTPUTS  dyn  gjToolbox.Dynamics [1x1], unprepared
            mu = tEvents.Mu;
            src = mockDynamicsSource( ...
                Accel = @(t, R, V) -mu .* R ./ vecnorm(R) .^ 3, ...
                Breakpoints = breakAt);
            dyn = gjToolbox.Dynamics(src, FiniteDifferenceFallback = false);
        end
    end
end
