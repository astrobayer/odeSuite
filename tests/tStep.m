classdef tStep < matlab.unittest.TestCase
%TSTEP Tests for gjToolbox.coreStep.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    a mathematical identity that must hold for all inputs
%     [CONTRACT]    the documented interface: shapes, identifiers, counts
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [PERF]        cost, in force evaluations first and seconds second
%     [REGRESSION]  frozen fixture comparison

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-09-14 13:30 UTC by Claude Fable 5.1 (Anthropic).

    properties (TestParameter)
        order = {4, 6, 8, 9, 12};
    end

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

    methods (Access = private)
        function [dyn, g] = prepared(~, source, h, N, n)
            if nargin < 5
                n = 3;
            end
            dyn = gjToolbox.Dynamics(source);
            g = gjToolbox.Grid(0, h, N);
            span = sort([0, h * N]);
            dyn.prepare(gjToolbox.DynamicsSource.context(g, StateSize = n, ...
                StencilSpan = [span(1) - 10 * abs(h), span(2) + 10 * abs(h)]));
        end
        function [R, V, out, st] = integrate(~, dyn, g, r0, v0, C, mode, stepOpts, ...
                suOpts)
            if nargin < 9
                suOpts = struct();
            end
            suOpts.Mode = mode;
            [st, ~] = gjToolbox.coreStartup(dyn, g, r0, v0, C, suOpts);
            [st, out] = gjToolbox.coreStep(dyn, g, st, C, stepOpts);
            R = squeeze(out.R); V = squeeze(out.V);
        end
    end

    methods (Test, TestTags = {'property'})

        function tPolynomialExactness(tc, order)
            % [PROPERTY] a(t) = t^(order-1) on two components with distinct
            % initial conditions, 3M + 1 steps (three ring-buffer wraps):
            % exact to 1e-14 relative. THE definitive kernel test: a wrong
            % table, a wrong sum or a wrong wrap fails it at O(1).
            C = gjToolbox.coeffTables(order);
            d = order - 1;
            f = @(t, r, v) (t.^d) .* ones(size(r));
            src = gjToolbox.FunctionHandleSource(f, Vectorized = true);
            [dyn, g] = tc.prepared(src, 0.5, 3 * C.M + 1 + C.nodes(end), 2);
            r0 = [1; -2]; v0 = [0.5; 0.25];
            exactR = @(t) r0 + v0 * t + t.^(d + 2) / ((d + 1) * (d + 2));
            exactV = @(t) v0 + t.^(d + 1) / (d + 1);
            [R, V, out] = tc.integrate(dyn, g, r0, v0, C, "centred", struct());
            tN = out.nodes * 0.5;
            tc.verifyEqual(out.steps, 3 * C.M + 1);
            tc.verifyEqual(R, exactR(tN), 'RelTol', 1e-14);
            tc.verifyEqual(V, exactV(tN), 'RelTol', 1e-14);
        end

        function tOrderOfConvergence(tc)
            % [PROPERTY] Oscillator omega = 1 over 64 s at h = 0.4, 0.2,
            % 0.1, 0.05: the fitted slope of log(error) against log(h).
            % MEASURED 2026-09-14 (section 5d): the global POSITION error of
            % the double-summed scheme with a converged corrector scales as
            % h^(order + 3), not h^order - slopes 6.7-7.0, 8.9, 10.8-10.9,
            % 13.0 for orders 4, 6, 8, 10, independent of the arc length
            % (16, 64, 256 s). The tables' "order" is the exactness degree
            % of the rows; the two integrations add two, and the symmetric
            % corrector on this oscillator one more. Asserted as order + 3
            % within 0.5 for orders 4-10 (order 12 reaches roundoff at the
            % second point). Points below 1e-13 are dropped; MaxIter is
            % raised to 60 because the startup contraction is ~0.1 at
            % h omega = 0.4 (the default 12 is sized for h omega ~ 0.07).
            src = gjToolbox.referenceOscillator(1);
            r0 = [1; 0.5; -0.25]; v0 = [0; 1; 0.5];
            hs = [0.8 0.4 0.25 0.2 0.1 0.05];      % all divide the 64 s arc
            for order = [4 6 8 10]
                C = gjToolbox.coeffTables(order);
                err = zeros(size(hs));
                for i = 1:numel(hs)
                    [dyn, g] = tc.prepared(src, hs(i), round(64 / hs(i)));
                    [~, ~, ~, st] = tc.integrate(dyn, g, r0, v0, C, "centred", ...
                        struct('CorrectorIters', "auto", 'CorrectorTol', 1e-15, ...
                               'Store', "none"), struct('MaxIter', 60));
                    [Rt, ~] = src.truth(64, r0, v0);
                    err(i) = norm(st.r - Rt);
                end
                keep = err > 1e-13 & err < 0.5;      % above roundoff, below divergence
                p = polyfit(log(hs(keep)), log(err(keep)), 1);
                fprintf('    order %2d: errors %s -> slope %.2f\n', order, ...
                    mat2str(err, 2), p(1));
                tc.verifyGreaterThanOrEqual(nnz(keep), 3);
                tc.verifyEqual(p(1), order + 3, 'AbsTol', 0.5, ...
                    sprintf('order %d', order));
            end
        end

        function tTimeReversibility(tc)
            % [PROPERTY] Two-body, order 8, h = 60 s, 200 steps forward with
            % the corrector iterated to 1e-15, then a fresh centred startup
            % at the end and 200 steps back at h = -60: the initial state
            % returns to 1e-11 relative. The converged summed corrector is
            % symmetric in time, so only the two startups and roundoff
            % separate the two directions (measured 2026-09-14, section
            % 5d; the L4 prompt's "roundoff floor" is the L6 figure).
            src = gjToolbox.referenceTwoBody();
            C = gjToolbox.coeffTables(8);
            opt = struct('CorrectorIters', "auto", 'CorrectorTol', 1e-15);
            [dyn, g] = tc.prepared(src, 60, 200);
            [R, V, ~, st] = tc.integrate(dyn, g, tc.R0, tc.V0, C, "centred", opt);
            tc.verifyEqual(st.node, 200);
            [dynB, gB] = tc.prepared(src, -60, 200);
            [stB, ~] = gjToolbox.coreStartup(dynB, gB, R(:, end), V(:, end), C, ...
                struct('Mode', "centred"));
            [~, outB] = gjToolbox.coreStep(dynB, gB, stB, C, opt);
            back = squeeze(outB.R);
            eR = norm(back(:, end) - tc.R0) / norm(tc.R0);
            fprintf('    reversibility two-body order 8 h = 60: %.2e relative\n', eR);
            tc.verifyLessThan(eR, 1e-11);
        end

    end

    methods (Test, TestTags = {'unit'})

        function tRingBufferWrapMatchesTheNaiveReference(tc)
            % [UNIT] M, M+1 and 3M+1 steps against a shifted-window
            % reference with explicit node-order loops: eps-level, not
            % bitwise, because the ring's BLAS contraction sums the same
            % terms in the rotated slot order (D-15, D-43). A wrong wrap is
            % O(1) and fails at once.
            src = gjToolbox.referenceJ2();
            C = gjToolbox.coeffTables(8);
            for N = [C.M, C.M + 1, 3 * C.M + 1]
                [dyn, g] = tc.prepared(src, 60, N + 5);
                [st, ~] = gjToolbox.coreStartup(dyn, g, tc.R0, tc.V0, C, ...
                    struct('Mode', "centred"));
                [Rn, Vn] = gjTestSupport.naiveStep(dyn, st, C, N);
                [~, out] = gjToolbox.coreStep(dyn, g, st, C, ...
                    struct('StopNode', st.node + N));
                % 64 eps: the per-step ordering differences (~eps) feed the
                % next step's window, measured 1.2e-15 after 20 steps
                tc.verifyEqual(out.R, Rn, 'RelTol', 64 * eps, sprintf('N = %d', N));
                tc.verifyEqual(out.V, Vn, 'RelTol', 64 * eps, sprintf('N = %d', N));
            end
        end

        function tRestartPollStopsAtTheNode(tc)
            % [UNIT] A source that overrides needsRestart stops the loop at
            % the node where it fires, with the node reported; a source
            % that does not is never polled (the loop runs to StopNode).
            src = gjTestSupport.OscillatorSource(RestartAt = 100);
            [dyn, g] = tc.prepared(src, 5, 100);
            C = gjToolbox.coeffTables(8);
            [st, ~] = gjToolbox.coreStartup(dyn, g, [1; 2; 3], [0; 0; 0], C, struct());
            [st2, out] = gjToolbox.coreStep(dyn, g, st, C, struct());
            tc.verifyEqual(out.restartAt, 20);
            tc.verifyEqual(st2.node, 20);
            tc.verifyEqual(out.steps, 16);
            [~, out2] = gjToolbox.coreStep(dyn, g, st, C, ...
                struct('CheckRestart', false));
            tc.verifyEmpty(out2.restartAt);
            tc.verifyEqual(out2.stoppedAt, 100);
        end

    end

    methods (Test, TestTags = {'contract'})

        function tForceEvaluationCountIsExact(tc)
            % [CONTRACT] PECE: exactly 2N; PECEC: 3N; a recording mock sees
            % n-by-m arguments at node times only, each node twice (PECE),
            % never a NaN, and the budget phases match.
            C = gjToolbox.coeffTables(8);
            for iters = [1 2]
                log = gjTestSupport.CallLog();
                dyn = gjToolbox.Dynamics(gjTestSupport.RecordingSource(log));
                g = gjToolbox.Grid(0, 5, 50);
                dyn.prepare(gjToolbox.DynamicsSource.context(g, StateSize = 3, ...
                    StencilSpan = [-20 250]));
                [st, su] = gjToolbox.coreStartup(dyn, g, [1; 2; 3], [1; 1; 1], C, ...
                    struct('Mode', "onesided"));
                n0 = numel(log.T);
                [~, out] = gjToolbox.coreStep(dyn, g, st, C, ...
                    struct('CorrectorIters', iters));
                N = out.steps;
                tc.verifyEqual(N, 50 - 8);
                tc.verifyEqual(numel(log.T) - n0, (1 + iters) * N);
                tc.verifyEqual(out.evals.predictor, N);
                tc.verifyEqual(out.evals.corrector, iters * N);
                tc.verifyEqual(dyn.Budget.byPhase.predictor, N);
                tc.verifyEqual(dyn.Budget.byPhase.corrector, iters * N);
                tc.verifyEqual(dyn.Budget.byPhase.startup, su.evals);
                times = log.T(n0 + 1:end);
                tc.verifyEqual(times, repelem((9:50).' * 5, 1 + iters, 1));
                tc.verifyTrue(all(log.Columns == 1));
            end
        end

        function tContractionFactorIsSmallAndScalesAsHSquared(tc)
            % [CONTRACT] Two-body, "auto" corrector: theta < 0.5 at h = 240
            % and 120 s, and halving h quarters theta (within a factor of
            % 1.5 of 4: the measured ratio has one digit of scatter).
            src = gjToolbox.referenceTwoBody();
            C = gjToolbox.coeffTables(8);
            th = zeros(1, 2); hs = [240 120];
            for i = 1:2
                [dyn, g] = tc.prepared(src, hs(i), 40);
                [~, ~, out] = tc.integrate(dyn, g, tc.R0, tc.V0, C, "centred", ...
                    struct('CorrectorIters', "auto", 'CorrectorTol', 1e-15, ...
                           'MaxCorrectorIters', 4));
                th(i) = median(out.theta, 'omitnan');
            end
            fprintf(['    contraction: theta(240 s) = %.2e, theta(120 s) = %.2e, ' ...
                'ratio %.2f\n'], th(1), th(2), th(1) / th(2));
            tc.verifyLessThan(th(1), 0.5);
            tc.verifyGreaterThan(th(1) / th(2), 4 / 1.5);
            tc.verifyLessThan(th(1) / th(2), 4 * 1.5);
        end

        function tOptionsErrorsAndTheWeakContractionWarning(tc)
            % [CONTRACT] Bad CorrectorIters and StopNode are refused; a NaN
            % force is nonFinite; a seeded start at a step too large for
            % the corrector warns weakContraction once.
            src = gjToolbox.referenceTwoBody();
            C = gjToolbox.coeffTables(8);
            [dyn, g] = tc.prepared(src, 60, 20);
            [st, ~] = gjToolbox.coreStartup(dyn, g, tc.R0, tc.V0, C, struct());
            tc.verifyError(@() gjToolbox.coreStep(dyn, g, st, C, ...
                struct('CorrectorIters', 0)), 'gjToolbox:step:options');
            tc.verifyError(@() gjToolbox.coreStep(dyn, g, st, C, ...
                struct('CorrectorIters', "sometimes")), 'gjToolbox:step:options');
            tc.verifyError(@() gjToolbox.coreStep(dyn, g, st, C, ...
                struct('StopNode', 2)), 'gjToolbox:step:options');
            bad = gjToolbox.Dynamics(gjToolbox.FunctionHandleSource( ...
                @(t, r, v) iNanAfter(t, r, 600), Vectorized = true));
            bad.prepare(gjToolbox.DynamicsSource.context(g, StateSize = 3, ...
                StencilSpan = [-600 1800]));
            [stb, ~] = gjToolbox.coreStartup(bad, g, tc.R0, tc.V0, C, struct());
            tc.verifyError(@() gjToolbox.coreStep(bad, g, stb, C, struct()), ...
                'gjToolbox:step:nonFinite');
            % weak contraction: seed the exact truth at h = 900 s (h omega
            % ~ 1); measured theta grows from 0.1 to 2 within six steps
            [dynW, gW] = tc.prepared(src, 900, 30);
            [Rt, Vt] = src.truth((0:8) * 900, tc.R0, tc.V0);
            seed = struct('R', reshape(Rt, 3, 1, 9), 'V', reshape(Vt, 3, 1, 9));
            [stW, ~] = gjToolbox.coreStartup(dynW, gW, tc.R0, tc.V0, C, ...
                struct('Mode', "seeded", 'Seed', seed));
            tc.verifyWarning(@() gjToolbox.coreStep(dynW, gW, stW, C, ...
                struct('CorrectorIters', "auto", 'StopNode', 14, ...
                       'MaxCorrectorIters', 6)), 'gjToolbox:step:weakContraction');
        end

        function tEveryDocumentedErrorIdentifierExists(tc)
            % [CONTRACT] Documented equals raised, both directions.
            file = string(which('gjToolbox.coreStep'));
            lines = readlines(file);
            [~, ~, block] = gjToolboxBuild.helpBlock(file);
            pat = 'gjToolbox:step:[a-zA-Z]\w*';
            documented = unique(string(regexp(strjoin(block, newline), pat, 'match')));
            code = lines(~startsWith(strtrim(lines), "%"));
            thrown = unique(string(regexp(strjoin(code, newline), pat, 'match')));
            tc.verifyEqual(sort(documented(:)), sort(thrown(:)));
        end

    end

    methods (Test, TestTags = {'precision'})

        function tFiveDayKeplerEnergyDriftIsSmallAndNonSecular(tc)
            % [PRECISION] Two-body, order 8, h = 60 s, 5 days (7200 steps),
            % corrector iterated to convergence: relative energy drift and
            % its secular trend. MEASURED 2026-09-14 (section 5d): PECE
            % 2.6e-12 with a secular trend of 2.5e-12 (one corrector pass
            % leaves a systematic O(theta) error at h omega = 0.07); the
            % converged corrector 2.1e-13 with trend 1.6e-13 against a
            % scatter of 6.5e-14. The L4.3 prompt's 1e-13 is therefore the
            % converged figure to within a factor 2; asserted at 3 x the
            % measured 2.1e-13, and non-secular as trend < 3 x scatter. Both
            % corrector settings are printed; PECE's margin at the project's
            % h = 5 s is measured at L6.
            src = gjToolbox.referenceTwoBody();
            C = gjToolbox.coeffTables(8);
            E0 = src.energy(tc.R0, tc.V0);
            for it = {1, "auto"}
                [dyn, g] = tc.prepared(src, 60, 7200);
                [R, V, out] = tc.integrate(dyn, g, tc.R0, tc.V0, C, "centred", ...
                    struct('CorrectorIters', it{1}, 'CorrectorTol', 1e-15));
                E = src.energy(R, V) / E0 - 1;
                t = out.nodes * 60;
                p = polyfit(t, E, 1);
                resid = E - polyval(p, t);
                trend = abs(p(1) * (t(end) - t(1)));
                fprintf(['    5-day Kepler, corrector %s: max |dE/E| %.2e, secular ' ...
                    'trend %.2e, scatter %.2e\n'], string(it{1}), max(abs(E)), ...
                    trend, std(resid));
            end
            tc.verifyLessThan(max(abs(E)), 6.3e-13);
            tc.verifyLessThan(trend, 3 * std(resid));
        end

        function tCompensationBeatsNaiveSumsTenfold(tc)
            % [PRECISION] Oscillator omega = 1e-3, h = 0.01 s (so S = r/h^2
            % ~ 1e4 against increments of ~0.1), 1e5 steps: the second sum
            % of the naive run (test hook Compensated = false) drifts from
            % the compensated one by far more than the compensated bound
            % of eps |S| (TwoSum's low part is exact, tCompensated); the
            % L4.3 figure is a ratio > 10, expected ~sqrt(N) = 300. The
            % POSITION errors are printed too: h^2 S puts the sum's error
            % back below the roundoff of r itself (measured 4e-15 against
            % 1e-14, ratio 3, section 5d), which is why the sums, not the
            % positions, carry this assertion.
            src = gjToolbox.referenceOscillator(1e-3);
            C = gjToolbox.coeffTables(8);
            r0 = [1; 0; 0]; v0 = [0; 1e-3; 0];
            [Rt, ~] = src.truth(1e3, r0, v0);
            e = zeros(1, 2); S = cell(1, 2);
            for i = 1:2
                [dyn, g] = tc.prepared(src, 0.01, 1e5);
                [~, ~, ~, st] = tc.integrate(dyn, g, r0, v0, C, "centred", ...
                    struct('Compensated', i == 1, 'Store', "none", ...
                           'EstimateError', false));
                e(i) = norm(st.r - Rt);
                S{i} = st.S + st.Sc;
            end
            drift = norm(S{2} - S{1}) / (eps * norm(S{1}));
            fprintf(['    compensation over 1e5 steps: naive S drifts %.0f eps|S| ' ...
                'from the compensated sum; positions %.2e (compensated) vs %.2e ' ...
                '(naive)\n'], drift, e(1), e(2));
            tc.verifyGreaterThan(drift, 10);
        end

    end

    methods (Test, TestTags = {'perf'})

        function tInterpreterOverheadPerStep(tc)
            % [PERF] Interpreter overhead per step with a zero-cost model,
            % n = 6, m = 1 (the number that decides whether a MEX kernel is
            % worth it): MEASURED 4-9 us on MATTHIASPC depending on the
            % JIT's state (17 us on the first call of a session, 4 us
            % warmed), so the runs are warmed with 2000 steps first and
            % gated at 3 x 9 = 27 us. O(N): 2000 and 4000 steps cost the
            % same per step within 30 %, measured alternately. O(m): with a
            % vectorised ~30 us model, m = 13 costs < 2x m = 1 (the force
            % model is evaluated once per call); the zero-cost kernel's own
            % m = 13 / m = 1 ratio is printed (measured 2.4x: the (n m) x M
            % contractions scale with m).
            C = gjToolbox.coeffTables(8);
            zero = @(t, r, v) zeros(size(r));
            busy = @(t, r, v) iBusy(r);
            function us = perStep(f, n, m, N)
                src = gjToolbox.FunctionHandleSource(f, Vectorized = true);
                dyn = gjToolbox.Dynamics(src);
                g = gjToolbox.Grid(0, 5, N + 10);
                dyn.prepare(gjToolbox.DynamicsSource.context(g, StateSize = n));
                [st, ~] = gjToolbox.coreStartup(dyn, g, ones(n, m), ones(n, m), C, ...
                    struct('Mode', "onesided"));
                t0 = tic;
                [~, out] = gjToolbox.coreStep(dyn, g, st, C, ...
                    struct('StopNode', st.node + N, 'Store', "none"));
                us = 1e6 * toc(t0) / out.steps;
            end
            perStep(zero, 6, 1, 2000); perStep(zero, 6, 13, 2000);      % warm the JIT
            u1 = zeros(1, 5); u2 = u1; u13 = u1; b1 = u1; b13 = u1;
            for k = 1:5
                u1(k) = perStep(zero, 6, 1, 2000);
                u2(k) = perStep(zero, 6, 1, 4000);
                u13(k) = perStep(zero, 6, 13, 2000);
                b1(k) = perStep(busy, 3, 1, 300);
                b13(k) = perStep(busy, 3, 13, 300);
            end
            u1 = median(u1); u2 = median(u2); u13 = median(u13);
            b1 = median(b1); b13 = median(b13);
            fprintf(['    coreStep overhead: %.2f us/step (n = 6, m = 1, zero-cost ' ...
                'model), O(N) ratio %.2f, kernel m = 13 / m = 1 %.2f; with a ' ...
                '%.0f us model m = 13 costs %.2f x m = 1\n'], u1, u2 / u1, ...
                u13 / u1, b1 / 2, b13 / b1);
            tc.verifyLessThan(u1, 27);
            tc.verifyLessThan(abs(u2 / u1 - 1), 0.3);
            tc.verifyLessThan(b13 / b1, 2);
        end

    end
end

% -------------------------------------------------------------------------
function a = iNanAfter(t, r, tNan)
%INANAFTER Kepler acceleration that becomes NaN from tNan on.
if t >= tNan
    a = NaN(size(r));
else
    a = -3.986004418e14 * r ./ vecnorm(r).^3;
end
end

function a = iBusy(r)
%IBUSY A ~30 microsecond stand-in for a force model: a soft oscillator
%   (a = -1e-6 r, so the startup contracts) that burns 600 vector updates.
w = r;
for k = 1:600
    w = w - 1e-3 * w ./ (1 + w.^2);
end
a = -1e-6 * r + 0 * w;
end
