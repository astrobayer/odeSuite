classdef tEvents < matlab.unittest.TestCase
%TEVENTS Tests for event location on the native interpolant.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    an identity that must hold for all inputs in a set
%     [CONTRACT]    the documented interface: shapes, identifiers, gate rules
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [PERF]        cost, in force evaluations first and seconds second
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
%   See also GJTOOLBOX.COREEVENTS, GJTOOLBOX.COREINTERPOLANT.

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
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'unit'})

        function tApogeeMatchesTheAnalyticTime(tc)
            % [UNIT] Locate r.v = 0 and compare with half a period.
            %   The state starts at perigee, so apogee is exactly half a
            %   Keplerian period later. That is an analytic answer and not
            %   an oracle's opinion.
            a = tEvents.Rp / (1 - tEvents.Ecc);
            period = 2 * pi * sqrt(a ^ 3 / tEvents.Mu);
            tApogee = period / 2;

            h = 20;
            fcn = @(t, r, v) deal(dot(r, v), 0, 0);
            [te, ye, ie, ~, evals] = tEvents.locate(fcn, h, tApogee);
            tc.verifyNumElements(te, 1);
            tc.verifyEqual(te, tApogee, 'AbsTol', 1e-6, ...
                'the located apogee is more than a microsecond out');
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
    end

    % =====================================================================
    methods (Test, TestTags = {'contract'})

        function tLocatingEventsCostsNoForceEvaluations(tc)
            % [CONTRACT] The reverse contract of gjToolbox.DynamicsSource
            %   now promises a force model that event location never calls
            %   accel() - it reads the integrator's own interpolant. A
            %   model that tabulates data by time can therefore size its
            %   cache from the grid alone, which is the reason the promise
            %   is worth writing down (I7 of issue #22).
            %
            %   gjToolbox.coreEvents has no Dynamics argument, so at that
            %   level the promise is structural. What a force model
            %   actually cares about is the WHOLE RUN, so it is measured
            %   there: the same arc, with and without an event function,
            %   must cost the same number of force evaluations.
            mu = tEvents.Mu;
            a = tEvents.Rp / (1 - tEvents.Ecc);
            period = 2 * pi * sqrt(a ^ 3 / mu);
            h = 20;
            % The apogee must fall inside the LAST step: coreEvents refines
            % within the final step of a segment and nowhere else.
            span = [0, ceil(period / 2 / h) * h];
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
            tc.verifyEqual(te, tApogee * [1 1], 'AbsTol', 1e-6, ...
                'a coincident pair is not at the analytic apogee');
            tc.verifyGreaterThanOrEqual(diff(te), 0, ...
                'events are not reported earliest first');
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
            state = gjToolbox.coreStartup(dyn, g, r0, v0, C);
            target = ceil(tTarget / h);
            state = gjToolbox.coreStep(dyn, g, state, C, ...
                LastNode = target, Collect = false);
            [te, ye, ie, stop, evals] = gjToolbox.coreEvents(fcn, state, ...
                C, g);
        end
    end
end
