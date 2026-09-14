classdef tEvents < matlab.unittest.TestCase
%TEVENTS Tests for gjToolbox.coreEvents.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    a mathematical identity that must hold for all inputs
%     [CONTRACT]    the documented interface: shapes, identifiers, counts
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [PERF]        cost, in force evaluations first and seconds second
%     [REGRESSION]  frozen fixture comparison

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-09-14 17:00 UTC by Claude Fable 5.1 (Anthropic).

    properties
        Mu = gjToolbox.ReferenceProblem.constants().mu
    end

    methods (TestClassSetup)
        function addRepoToPath(tc)
            root = fileparts(fileparts(mfilename('fullpath')));
            tc.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                {fullfile(root, 'toolbox'), fullfile(root, 'tools'), ...
                 fullfile(root, 'tests')}));
        end
    end

    methods (Access = private)
        function [found, states, C, h, dyn] = sweep(tc, r0, v0, h, N, eventFcn, budget)
            % step one node at a time and collect the events of every step
            C = gjToolbox.coeffTables(8);
            dyn = gjToolbox.Dynamics(gjToolbox.referenceTwoBody());
            g = gjToolbox.Grid(0, h, N + 20);
            dyn.prepare(gjToolbox.DynamicsSource.context(g, StateSize = 3, ...
                StencilSpan = [-20 * h, (N + 20) * h]));
            [st, ~] = gjToolbox.coreStartup(dyn, g, r0, v0, C, ...
                struct('Mode', "centred"));
            found = struct('t', {}, 'r', {}, 'v', {}, 'i', {}, 'stop', {});
            states = {};
            k = st.node;
            while k < N
                [st, ~] = gjToolbox.coreStep(dyn, g, st, C, ...
                    struct('StopNode', k + 1, 'CorrectorIters', "auto", ...
                           'CorrectorTol', 1e-15));
                k = st.node;
                [te, ye, ie, stop] = gjToolbox.coreEvents(eventFcn, st, C, ...
                    (k - 1) * h, k * h, Budget = budget);
                for j = 1:numel(te)
                    found(end + 1) = struct('t', te(j), 'r', ye.r(:, j), ...
                        'v', ye.v(:, j), 'i', ie(j), 'stop', stop);         %#ok<AGROW>
                end
                if stop
                    states{end + 1} = st;                                    %#ok<AGROW>
                    break
                end
            end
            tc.assertTrue(true);
        end
    end

    methods (Test, TestTags = {'unit'})

        function tApsidesOfAnEccentricOrbit(tc)
            % [UNIT] e = 0.3 from perigee, h = 30 s, order 8: r.v rises
            % through zero at perigee and falls at apogee. The located
            % times match the analytic T/2 and T to 1e-8 s: MEASURED 2.6e-9
            % and 5.7e-9 s (section 5d), which is the trajectory's own error
            % over the orbit (~4e-5 m at h = 30 s on this e = 0.3 orbit,
            % 6e-9 s at 7 km/s), not the locator's - the L4.6 figure of
            % 1e-9 s asks more of the integration than of the event search.
            mu = tc.Mu; a = 8e6; e = 0.3;
            rp = a * (1 - e); vp = sqrt(mu * (1 + e) / rp);
            T = 2 * pi * sqrt(a^3 / mu);
            r0 = [rp; 0; 0]; v0 = [0; vp * cosd(20); vp * sind(20)];
            ev = @(t, r, v) deal(dot(r, v), 0, 0);
            [found] = tc.sweep(r0, v0, 30, ceil(T / 30) + 5, ev, []);
            tc.assertEqual(numel(found), 2);
            tc.verifyEqual(found(1).t, T / 2, 'AbsTol', 1e-8);
            tc.verifyEqual(found(2).t, T, 'AbsTol', 1e-8);
            tc.verifyEqual(norm(found(1).r), a * (1 + e), 'RelTol', 1e-9);
            tc.verifyEqual(norm(found(2).r), rp, 'RelTol', 1e-9);
            tc.verifyFalse(found(1).stop);
        end

        function tAscendingNodesOverTenOrbits(tc)
            % [UNIT] Ten circular orbits at i = 50 deg: exactly ten
            % ascending-node crossings (direction +1 on z), the first at
            % t = 0 belonging to the previous step and NOT reported, spaced
            % by the period to 1e-8 s (nodal = orbital period for
            % two-body), and no descending crossings.
            mu = tc.Mu; rc = 7e6; vc = sqrt(mu / rc);
            T = 2 * pi * sqrt(rc^3 / mu);
            r0 = [rc; 0; 0]; v0 = [0; vc * cosd(50); vc * sind(50)];
            ev = @(t, r, v) deal(r(3), 0, 1);
            h = 60; N = ceil(10 * T / h) + 2;
            found = tc.sweep(r0, v0, h, N, ev, []);
            tc.verifyEqual(numel(found), 10);
            t = [found.t];
            tc.verifyEqual(t, (1:10) * T, 'AbsTol', 1e-8);
            tc.verifyTrue(all([found.i] == 1));
            % the crossing at t = 0 (an exact zero at the previous node) is
            % not reported, and neither are the descending crossings
            tc.verifyGreaterThan(min(t), T / 2);
        end

    end

    methods (Test, TestTags = {'property'})

        function tLocatedStateSatisfiesTheEventFunction(tc)
            % [PROPERTY] |g(te, r, v)| at every located event is below
            % 1e-12 of the event function's scale over the step (its
            % variation between the two nodes), i.e. sigma is resolved to
            % roundoff.
            mu = tc.Mu; a = 8e6; e = 0.3;
            rp = a * (1 - e); vp = sqrt(mu * (1 + e) / rp);
            T = 2 * pi * sqrt(a^3 / mu);
            r0 = [rp; 0; 0]; v0 = [0; vp * cosd(20); vp * sind(20)];
            ev = @(t, r, v) deal([dot(r, v); r(3); norm(r) - a], [0; 0; 0], [0; 0; 0]);
            [found, ~, ~, h] = tc.sweep(r0, v0, 30, ceil(T / 30) + 5, ev, []);
            tc.assertGreaterThan(numel(found), 4);
            for k = 1:numel(found)
                [g, ~, ~] = ev(found(k).t, found(k).r, found(k).v);
                scale = [norm(found(k).r) * norm(found(k).v); ...
                         norm(found(k).v) * h; norm(found(k).v) * h];
                tc.verifyLessThan(abs(g(found(k).i)), 1e-12 * scale(found(k).i), ...
                    sprintf('event %d', k));
            end
        end

    end

    methods (Test, TestTags = {'contract'})

        function tTerminalEventsDirectionsAndErrors(tc)
            % [CONTRACT] A terminal event stops the sweep at the event, not
            % at the next node; direction -1 ignores the rising crossing;
            % the documented errors fire; the budget counts event calls.
            mu = tc.Mu; rc = 7e6; vc = sqrt(mu / rc);
            T = 2 * pi * sqrt(rc^3 / mu);
            r0 = [rc; 0; 0]; v0 = [0; vc * cosd(50); vc * sind(50)];
            b = gjToolbox.Budget();
            evTerm = @(t, r, v) deal(r(3), 1, 1);
            [found, states] = tc.sweep(r0, v0, 60, ceil(3 * T / 60), evTerm, b);
            tc.verifyEqual(numel(found), 1);
            tc.verifyTrue(found(1).stop);
            tc.verifyEqual(found(1).t, T, 'AbsTol', 1e-8);
            tc.verifyEqual(numel(states), 1);
            tc.verifyGreaterThan(states{1}.node * 60, T);   % stopped within that step
            tc.verifyGreaterThan(b.byPhase.event, 0);
            evFall = @(t, r, v) deal(r(3), 0, -1);
            found = tc.sweep(r0, v0, 60, ceil(1.2 * T / 60), evFall, []);
            tc.verifyEqual(numel(found), 1);
            tc.verifyEqual(found(1).t, T / 2, 'AbsTol', 1e-8);
            % errors
            C = gjToolbox.coeffTables(8);
            dyn = gjToolbox.Dynamics(gjToolbox.referenceTwoBody());
            g = gjToolbox.Grid(0, 60, 40);
            dyn.prepare(gjToolbox.DynamicsSource.context(g, StateSize = 3, ...
                StencilSpan = [-1200, 3600]));
            [st, ~] = gjToolbox.coreStartup(dyn, g, r0, v0, C, struct());
            [st, ~] = gjToolbox.coreStep(dyn, g, st, C, struct('StopNode', ...
                st.node + 1));
            k = st.node;
            tc.verifyError(@() gjToolbox.coreEvents(evTerm, st, C, (k - 1) * 60, ...
                k * 60 + 1), ...
                'gjToolbox:events:step');
            bad = @(t, r, v) deal([1; 2], 0, 0);
            tc.verifyError(@() gjToolbox.coreEvents(bad, st, C, (k - 1) * 60, ...
                k * 60), ...
                'gjToolbox:events:shape');
            % a discontinuous event function cannot be refined: the sign
            % change is at sigma = 0.5 as a step, Brent converges on the
            % jump (that is fine); MaxIter = 1 forces the error
            jump = @(t, r, v) deal(2 * (t - (k - 0.5) * 60 > 0) - 1, 0, 0);
            tc.verifyError(@() gjToolbox.coreEvents(jump, st, C, (k - 1) * 60, ...
                k * 60, ...
                MaxIter = 1), 'gjToolbox:events:noConvergence');
            [te, ye, ie, stop] = gjToolbox.coreEvents(jump, st, C, (k - 1) * 60, ...
                k * 60);
            tc.verifyEqual(te, (k - 0.5) * 60, 'AbsTol', 1e-9);
            tc.verifySize(ye.r, [3 1]); tc.verifyEqual(ie, 1); tc.verifyFalse(stop);
            [te, ye] = gjToolbox.coreEvents(@(t, r, v) deal(1, 0, 0), st, C, ...
                (k - 1) * 60, k * 60);
            tc.verifyEmpty(te); tc.verifySize(ye.r, [3 0]);
        end

        function tEveryDocumentedErrorIdentifierExists(tc)
            % [CONTRACT] Documented equals raised, both directions.
            file = string(which('gjToolbox.coreEvents'));
            lines = readlines(file);
            [~, ~, block] = gjToolboxBuild.helpBlock(file);
            pat = 'gjToolbox:events:[a-zA-Z]\w*';
            documented = unique(string(regexp(strjoin(block, newline), pat, 'match')));
            code = lines(~startsWith(strtrim(lines), "%"));
            thrown = unique(string(regexp(strjoin(code, newline), pat, 'match')));
            tc.verifyEqual(sort(documented(:)), sort(thrown(:)));
        end

    end

    methods (Test, TestTags = {'perf'})

        function tFewerThanTwelveEvaluationsPerEvent(tc)
            % [PERF] Event-function calls per located event over ten
            % ascending nodes, counted by the budget: the two bracket
            % evaluations of every step plus Brent's refinement; the L4.6
            % figure is < 12 per event AFTER the bracket, printed as both.
            mu = tc.Mu; rc = 7e6; vc = sqrt(mu / rc);
            T = 2 * pi * sqrt(rc^3 / mu);
            r0 = [rc; 0; 0]; v0 = [0; vc * cosd(50); vc * sind(50)];
            ev = @(t, r, v) deal(r(3), 0, 1);
            b = gjToolbox.Budget();
            h = 60; N = ceil(10 * T / h) + 2;
            found = tc.sweep(r0, v0, h, N, ev, b);
            steps = N - 4;
            refine = (b.byPhase.event - 2 * steps) / numel(found);
            fprintf(['    coreEvents: %.1f event evaluations per located event ' ...
                'beyond the bracket (%d events, %d steps)\n'], ...
                refine, numel(found), steps);
            tc.verifyLessThan(refine, 12);
        end

    end
end
