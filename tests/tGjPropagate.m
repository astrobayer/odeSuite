classdef tGjPropagate < matlab.unittest.TestCase
%TGJPROPAGATE Tests for gjToolbox.propagate.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    a mathematical identity that must hold for all inputs
%     [CONTRACT]    the documented interface: shapes, identifiers, counts
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [PERF]        cost, in force evaluations first and seconds second
%     [REGRESSION]  frozen fixture comparison

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-09-14 22:00 UTC by Claude Fable 5.1 (Anthropic).

    properties
        R0 = [7e6; 0; 0]
        V0 = [0; 6.5e3; 3.8e3]
    end

    methods (TestClassSetup)
        function addRepoToPath(tc)
            root = fileparts(fileparts(mfilename('fullpath')));
            tc.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                {fullfile(root, 'toolbox'), fullfile(root, 'tools'), ...
                 fullfile(root, 'tests')}));
            warning('off', 'gjToolbox:dynamics:fdGradient');
            tc.addTeardown(@() warning('on', 'gjToolbox:dynamics:fdGradient'));
        end
    end

    methods (Test, TestTags = {'unit'})

        function tTheFourCallSignaturesAndTwoReferenceProblems(tc)
            % [UNIT] A bare handle, a Dynamics with a step, a Dynamics with
            % options; the harmonic oscillator over 20 periods at 100 steps
            % per period reproduces the truth to 1e-9 relative and Kepler
            % over a day at h = 60 s to 1e-4 m (measured 1.2e-5 m).
            src = gjToolbox.referenceOscillator(1);
            r0 = [1; 0.5; -0.25]; v0 = [0; 1; 0.5];
            T = 20 * 2 * pi; h = 2 * pi / 100;
            solH = gjToolbox.propagate(@(t, r, v) -r, [0 T], r0, v0, h);
            solD = gjToolbox.propagate(gjToolbox.Dynamics(src), [0 T], r0, v0, h);
            solO = gjToolbox.propagate(gjToolbox.Dynamics(src), [0 T], r0, v0, ...
                gjToolbox.Options(Step = h));
            [Rt, Vt] = src.truth(T, r0, v0);
            for sol = [solH, solD, solO]
                tc.verifyEqual(sol.R(end, :).', Rt, 'AbsTol', 1e-9);
                tc.verifyEqual(sol.V(end, :).', Vt, 'AbsTol', 1e-9);
                tc.verifyEqual(sol.T(end), T, 'AbsTol', 1e-9);
            end
            tc.verifyTrue(isequal(solD.R, solO.R));
            kep = gjToolbox.referenceTwoBody();
            sol = gjToolbox.propagate(gjToolbox.Dynamics(kep), [0 86400], tc.R0, ...
                tc.V0, 60);
            [Rk, ~] = kep.truth(86400, tc.R0, tc.V0);
            err = norm(sol.R(end, :).' - Rk);
            fprintf('    propagate two-body day at h = 60 s: %.3g m\n', err);
            tc.verifyLessThan(err, 1e-4);
            tc.verifyEqual(numel(sol.T), 1441);
            tc.verifyEqual(sol.Nodes(end), 1440);
        end

        function tSegmentsBackwardArcsEventsOutputTimesAndStackedStates(tc)
            % [UNIT] A 60/30 s step table with a user restart; a backward
            % arc that returns to the initial state; ascending-node events
            % at the period; output times across the step change; four
            % ensemble members that equal four single runs bitwise.
            kep = gjToolbox.referenceTwoBody();
            T = iPeriod(kep.Mu, tc.R0, tc.V0);
            opts = gjToolbox.Options(Step = [60 3600; 30 Inf], Restarts = 5400, ...
                OutputTimes = [100 3615 7200], Events = @(t, r, v) deal(r(3), 0, 1));
            sol = gjToolbox.propagate(gjToolbox.Dynamics(kep), [0 7200], tc.R0, ...
                tc.V0, opts);
            tc.verifyEqual(height(sol.Diagnostics.reseeds), 2);
            tc.verifyEqual(sol.Diagnostics.reseeds.Mode, ["interpolate"; "restart"]);
            tc.verifyEqual(numel(sol.T), 60 + 120 + 1);
            [Rt, ~] = kep.truth([100 3615 7200], tc.R0, tc.V0);
            tc.verifyEqual(sol.Samples.R.', Rt, 'AbsTol', 1e-5);
            tc.verifyEqual(sol.Events.T, T, 'AbsTol', 1e-6);
            tc.verifyEqual(sol.Events.Index, 1);
            % backward: a day forward, then back to the start
            fwd = gjToolbox.propagate(gjToolbox.Dynamics(kep), [0 86400], tc.R0, ...
                tc.V0, 60);
            back = gjToolbox.propagate(gjToolbox.Dynamics(kep), [86400 0], ...
                fwd.R(end, :).', fwd.V(end, :).', 60);
            tc.verifyEqual(back.Direction, -1);
            tc.verifyEqual(back.T(end), -86400);
            tc.verifyEqual(back.R(end, :).', tc.R0, 'AbsTol', 1e-4);
            % ensembles
            R0s = tc.R0 + [0 1 2 3] * 100; V0s = tc.V0 + [0 1 2 3];
            ens = gjToolbox.propagate(gjToolbox.Dynamics(kep), [0 3600], R0s, V0s, 60);
            tc.verifyEqual(size(ens.Y.R), [3 4 61]);
            for k = 1:4
                one = gjToolbox.propagate(gjToolbox.Dynamics(kep), [0 3600], ...
                    R0s(:, k), V0s(:, k), 60);
                tc.verifyTrue(isequal(squeeze(ens.Y.R(:, k, :)).', one.R), ...
                    sprintf('%d', k));
            end
            tc.verifyEqual(ens.Diagnostics.forceEvals.total, ...
                4 * one.Diagnostics.forceEvals.total);
        end

        function tTerminalEventsOutputFcnAndRunTimeRestarts(tc)
            % [UNIT] A terminal event truncates the history at the event
            % and refuses a restart; an OutputFcn that returns true stops
            % the run at that node; an Encke model's needsRestart
            % rectifies and is recorded as a run-time restart.
            kep = gjToolbox.referenceTwoBody();
            T = iPeriod(kep.Mu, tc.R0, tc.V0);
            opts = gjToolbox.Options(Step = 60, Events = @(t, r, v) deal(r(3), 1, 1));
            sol = gjToolbox.propagate(gjToolbox.Dynamics(kep), [0 86400], tc.R0, ...
                tc.V0, opts);
            tc.verifyTrue(sol.Terminated);
            tc.verifyEqual(sol.T(end), T, 'AbsTol', 1e-6);
            tc.verifyEqual(sol.Diagnostics.terminatedAt, sol.T(end));
            tc.verifyTrue(isnan(sol.Nodes(end)));
            tc.verifyLessThan(sol.T(end - 1), T);
            tc.verifyError(@() sol.restart([sol.T(end) 86400]), ...
                'gjToolbox:solution:terminated');
            stopAt = @(t, r, v, a) t >= 1800;
            solS = gjToolbox.propagate(gjToolbox.Dynamics(kep), [0 86400], tc.R0, ...
                tc.V0, gjToolbox.Options(Step = 60, OutputFcn = stopAt));
            tc.verifyTrue(solS.Diagnostics.stoppedByOutputFcn);
            tc.verifyEqual(solS.T(end), 1800);
            edyn = gjToolbox.modelEncke(gjToolbox.Dynamics(gjToolbox.referenceJ2()), ...
                kep.Mu, Threshold = 1e-4);
            % Encke integrates the deviation from a Kepler reference set by
            % osculate: r0 and v0 are the deviation's initial values, zero
            edyn.swapSource(edyn.Source.osculate(0, tc.R0, tc.V0));
            % rectifications come every few minutes at this threshold, so
            % one falls inside the last order steps of any arc end: that
            % warning is the second half of this test, silenced here
            warning('off', 'gjToolbox:propagate:restartNearEnd');
            tc.addTeardown(@() warning('on', 'gjToolbox:propagate:restartNearEnd'));
            solE = gjToolbox.propagate(edyn, [0 5400], zeros(3, 1), zeros(3, 1), 30);
            tc.verifyGreaterThan(height(solE.Diagnostics.restarts), 0);
            tc.verifyEqual(solE.Diagnostics.restarts.Origin(1), "needsRestart");
            % a needsRestart within order steps of the end is not honoured
            % and says so
            j2 = gjToolbox.Dynamics(gjToolbox.referenceJ2());
            tight = gjToolbox.modelEncke(j2, kep.Mu, Threshold = 1e-4);
            tight.swapSource(tight.Source.osculate(0, tc.R0, tc.V0));
            tEnd = solE.Diagnostics.restarts.Offset(1) + 3 * 30;
            warning('on', 'gjToolbox:propagate:restartNearEnd');
            tc.verifyWarning(@() gjToolbox.propagate(tight, [0 tEnd], zeros(3, 1), ...
                zeros(3, 1), 30), 'gjToolbox:propagate:restartNearEnd');
        end

    end

    methods (Test, TestTags = {'property'})

        function tEndToEndOrderOfConvergence(tc)
            % [PROPERTY] Two-body over 2400 s at orders 4 and 8, three
            % steps each (80/40/20 s and 240/120/60 s, above the ~3e-9 m
            % floor of the Kepler truth): the global position error
            % against the truth falls with a slope between order + 1 (the
            % classical global order of the corrector) and order + 3
            % (D-43's figure on a 64 s arc); MEASURED 6.0 and 9.4-9.8 on
            % this 40-step arc, i.e. order + 2 and order + 1.5.
            kep = gjToolbox.referenceTwoBody();
            [Rt, ~] = kep.truth(2400, tc.R0, tc.V0);
            steps = {[80 40 20], [240 120 60]};
            for k = 1:2
                order = 4 * k;
                hs = steps{k};
                err = zeros(size(hs));
                for i = 1:numel(hs)
                    sol = gjToolbox.propagate(gjToolbox.Dynamics(kep), [0 2400], ...
                        tc.R0, ...
                        tc.V0, gjToolbox.Options(Step = hs(i), Order = order, ...
                        OutputSelection = "final", CorrectorIters = 2));
                    err(i) = norm(sol.R(end, :).' - Rt);
                end
                slope = diff(log(err)) ./ diff(log(hs));
                fprintf('    end to end order %d: errors %s -> slopes %s\n', order, ...
                    mat2str(err, 2), mat2str(slope, 3));
                tc.verifyGreaterThan(slope, order + 1, sprintf('order %d', order));
                tc.verifyLessThan(slope, order + 3, sprintf('order %d', order));
                tc.verifyTrue(all(diff(err) < 0));
            end
        end

        function tStmReproducesFiniteDifferencesOverAnOrbit(tc)
            % [PROPERTY] J2 over one orbit with Variational = "stm": every
            % column of Phi(T, 0) equals a central difference of the
            % trajectory with respect to the initial state to 5 digits
            % (the L6.3 figure).
            src = gjToolbox.referenceJ2();
            T = 5400;
            opts = gjToolbox.Options(Step = 30, Variational = "stm");
            sol = gjToolbox.propagate(gjToolbox.Dynamics(src), [0 T], tc.R0, tc.V0, ...
                opts);
            Phi = sol.stm(0, T);
            x0 = [tc.R0; tc.V0];
            Phi_fd = zeros(6);
            for j = 1:6
                d = zeros(6, 1); d(j) = 1e-5 * max(abs(x0(j)), 1);
                xp = iEnd(src, x0 + d, T); xm = iEnd(src, x0 - d, T);
                Phi_fd(:, j) = (xp - xm) / (2 * d(j));
            end
            rel = norm(Phi - Phi_fd) / norm(Phi_fd);
            fprintf('    STM against finite differences: %.2e relative\n', rel);
            tc.verifyLessThan(rel, 1e-5);
            tc.verifyEqual(sol.stm(0, 0), eye(6), 'AbsTol', 1e-12);
        end

    end

    methods (Test, TestTags = {'precision'})

        function tEpochInvarianceEndToEnd(tc)
            % [PRECISION] The same J2 day at epoch 0 and at epoch 7.5e8 s
            % past MJD 0 (an offset the size of J2000 to now) agrees to the
            % roundoff floor: 1e-6 m over a day (defects F-01, F-03).
            src = gjToolbox.referenceJ2();
            a = gjToolbox.propagate(gjToolbox.Dynamics(src), [0 86400], tc.R0, ...
                tc.V0, 60);
            far = gjToolbox.Options(Step = 60, Epoch = 7.5e8 / 86400);
            b = gjToolbox.propagate(gjToolbox.Dynamics(src), [0 86400], tc.R0, ...
                tc.V0, far);
            tc.verifyEqual(b.R, a.R, 'AbsTol', 1e-6);
            tc.verifyEqual(b.T, a.T);
            tc.verifyEqual(seconds(b.Epoch - a.Epoch), 7.5e8, 'AbsTol', 1e-6);
        end

    end

    methods (Test, TestTags = {'contract'})

        function tErrorsBeforeAnyEvaluationAndExactCounts(tc)
            % [CONTRACT] An incommensurate span errors with zero force
            % evaluations (the mock counts) end to end; the documented
            % errors fire; force-evaluation totals equal startup + 2N under
            % PECE and startup + 3N under PECEC exactly.
            log = gjTestSupport.CallLog();
            dyn = gjToolbox.Dynamics(gjTestSupport.RecordingSource(log));
            tc.verifyError(@() gjToolbox.propagate(dyn, [0 100], [1; 0; 0], ...
                [0; 0; 0], 7), ...
                'gjToolbox:grid:incommensurate');
            tc.verifyEmpty(log.T);
            tc.verifyEqual(dyn.Budget.total, 0);
            tc.verifyEqual(log.Released, 0);
            kep = gjToolbox.Dynamics(gjToolbox.referenceTwoBody());
            tc.verifyError(@() gjToolbox.propagate(3, [0 100], tc.R0, tc.V0, 10), ...
                'gjToolbox:propagate:dynamics');
            tc.verifyError(@() gjToolbox.propagate(kep, [0 100], tc.R0, tc.V0), ...
                'gjToolbox:propagate:stepRequired');
            tc.verifyError(@() gjToolbox.propagate(kep, [0 100], tc.R0, tc.V0, ...
                "fast"), ...
                'gjToolbox:propagate:options');
            tc.verifyError(@() gjToolbox.propagate(kep, [0 100], tc.R0, tc.V0(1:2), ...
                10), ...
                'gjToolbox:propagate:state');
            tc.verifyError(@() gjToolbox.propagate(kep, [0 100], [tc.R0 tc.R0], ...
                [tc.V0 tc.V0], gjToolbox.Options(Step = 10, Variational = "stm")), ...
                'gjToolbox:propagate:columns');
            tc.verifyError(@() gjToolbox.propagate(kep, [0 100], tc.R0, tc.V0, ...
                gjToolbox.Options(Step = 10, Startup = "seeded")), ...
                    'gjToolbox:propagate:seed');
            sol = gjToolbox.propagate(kep, [0 3600], tc.R0, tc.V0, 60);
            wrong = sol.Sums; wrong.h = 30;
            tc.verifyError(@() gjToolbox.propagate(kep, [0 3600], tc.R0, tc.V0, 60, ...
                InitialState = wrong), 'gjToolbox:propagate:continuation');
            two = gjToolbox.referenceTwoBody();
            pece = gjToolbox.propagate(gjToolbox.Dynamics(two), [0 3600], tc.R0, ...
                tc.V0, gjToolbox.Options(Step = 60, CorrectorIters = 1));
            f = pece.Diagnostics.forceEvals;
            % 60 steps, 4 in the startup
            tc.verifyEqual(f.total, f.startup + 2 * 56);
            tc.verifyEqual(f.startup, 57);
            pecec = gjToolbox.propagate(gjToolbox.Dynamics(two), [0 3600], tc.R0, ...
                tc.V0, gjToolbox.Options(Step = 60, CorrectorIters = 2));
            f2 = pecec.Diagnostics.forceEvals;
            tc.verifyEqual(f2.total, f2.startup + 3 * 56);
            % the mock was never prepared
            tc.verifyEqual(log.Released, 0);
            one = gjToolbox.Dynamics(gjTestSupport.RecordingSource(log, ...
                Value = [-1e-6; 0; 0]));
            gjToolbox.propagate(one, [0 600], [1; 0; 0], [0; 1e-3; 0], 60);
            tc.verifyEqual(log.Prepared, 1);
            tc.verifyEqual(log.Released, 1);
        end

        function tEveryDocumentedErrorIdentifierExists(tc)
            % [CONTRACT] Documented equals raised, both directions, for the
            % propagate identifiers.
            file = string(which('gjToolbox.propagate'));
            lines = readlines(file);
            [~, ~, block] = gjToolboxBuild.helpBlock(file);
            pat = 'gjToolbox:propagate:[a-zA-Z]\w*';
            documented = unique(string(regexp(strjoin(block, newline), pat, 'match')));
            code = lines(~startsWith(strtrim(lines), "%"));
            thrown = unique(string(regexp(strjoin(code, newline), pat, 'match')));
            tc.verifyEqual(sort(documented(:)), sort(thrown(:)));
            tc.verifyTrue(any(documented == "gjToolbox:propagate:restartNearEnd"));
        end

    end

    methods (Test, TestTags = {'regression'})

        function tFrozenLeoDayReproduces(tc)
            % [REGRESSION] A J2 day at h = 60 s, order 8, reproduces the
            % frozen fixture tests/fixtures/leoDayOrder8.txt (positions at
            % 6, 12, 18 and 24 h, written 2026-09-14 by this code) to
            % 1e-9 m. A change here is a change in the numerics, wanted or
            % not: regenerate the fixture only with a decision recorded.
            root = fileparts(fileparts(mfilename('fullpath')));
            fixture = readmatrix(fullfile(root, 'tests', 'fixtures', ...
                'leoDayOrder8.txt'), ...
                'FileType', 'text', 'CommentStyle', '%', 'Delimiter', ' ');
            src = gjToolbox.referenceJ2();
            sol = gjToolbox.propagate(gjToolbox.Dynamics(src), [0 86400], tc.R0, ...
                tc.V0, ...
                gjToolbox.Options(Step = 60, OutputTimes = [21600 43200 64800 86400]));
            tc.verifyEqual(sol.Samples.R, fixture(:, 2:4), 'AbsTol', 1e-9);
            tc.verifyEqual(sol.Samples.T, fixture(:, 1));
        end

    end
end

function T = iPeriod(mu, r0, v0)
%IPERIOD The Kepler period from the energy (the orbit is not circular).
a = 1 / (2 / norm(r0) - (v0.' * v0) / mu);
T = 2 * pi * sqrt(a^3 / mu);
end

function x = iEnd(src, x0, T)
%IEND The state at T from x0 through the same integrator.
sol = gjToolbox.propagate(gjToolbox.Dynamics(src), [0 T], x0(1:3), x0(4:6), ...
    gjToolbox.Options(Step = 30, OutputSelection = "final"));
x = [sol.R(end, :).'; sol.V(end, :).'];
end
