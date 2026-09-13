classdef tVariational < matlab.unittest.TestCase
%TVARIATIONAL Tests for gjToolbox.modelVariational and gjToolbox.VariationalSource.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    a mathematical identity that must hold for all inputs
%     [CONTRACT]    the documented interface: shapes, identifiers, counts
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [PERF]        cost, in force evaluations first and seconds second
%     [REGRESSION]  frozen fixture comparison
%   Integrations use the in-test RK4 stepper (decision D-38); the 1e-12
%   figures of the L3.3 prompt are re-asserted on the kernel at L6.
%   cond(Phi) over an arc is a Solution diagnostic (L6).

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-09-14 11:30 UTC by Claude Fable 5.1 (Anthropic).

    properties
        R0 = [7e6; 1e5; -2e5]
        V0 = [10; 7.5e3; 20]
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
        function [vdyn, map] = prepared(tc, source, mode, spanSeconds, h, varargin)
            % a prepared variational dynamics over [0, spanSeconds]
            dyn = gjToolbox.Dynamics(source);
            g = gjToolbox.Grid(0, h, Span = spanSeconds);
            dyn.prepare(gjToolbox.DynamicsSource.context(g, StateSize = 3));
            [vdyn, map] = gjToolbox.modelVariational(dyn, mode, varargin{:});
            vdyn.prepare(gjToolbox.DynamicsSource.context(g, StateSize = 3, ...
                MaxColumns = map.m));
            tc.assertTrue(vdyn.IsPrepared);
        end
    end

    methods (Test, TestTags = {'contract'})

        function tModeAndGradientValidation(tc)
            % [CONTRACT] The four modes; "params" alone is refused; a source
            % without a gradient is refused unless the fallback is accepted;
            % "none" returns the dynamics itself.
            dyn = gjToolbox.Dynamics(gjToolbox.referenceJ2());
            tc.verifyError(@() gjToolbox.modelVariational(dyn, "foo"), ...
                'gjToolbox:variational:mode');
            tc.verifyError(@() gjToolbox.modelVariational(dyn, "params"), ...
                'gjToolbox:variational:paramsNeedStm');
            [same, map] = gjToolbox.modelVariational(dyn, "none");
            tc.verifyTrue(same == dyn);
            tc.verifyEqual(map.m, 1);
            tc.verifyError(@() gjToolbox.modelVariational(dyn, "stm+params"), ...
                'gjToolbox:variational:maxActive');
            [~, map] = gjToolbox.modelVariational(dyn, "stm+params", MaxActive = 6);
            tc.verifyEqual(map.m, 13);
            fd = tc.verifyWarning(@() gjToolbox.Dynamics(@(t, r, v) -r), ...
                'gjToolbox:dynamics:fdGradient');
            tc.verifyError(@() gjToolbox.modelVariational(fd, "stm"), ...
                'gjToolbox:variational:noGradient');
            v = gjToolbox.modelVariational(fd, "stm", AllowFiniteDifferences = true);
            tc.verifyClass(v.Source, 'gjToolbox.VariationalSource');
            tc.verifyTrue(v.Budget == fd.Budget);            % one shared counter
        end

        function tColumnLayoutInitialColumnsAndAccel(tc)
            % [CONTRACT] m = 1 + 2n + pMax; initial columns [r0 I 0 0];
            % at t0 the STM columns of accel ARE Gr and Gv bitwise; the
            % active parameter slots get Gp; one force evaluation per call.
            [vdyn, map] = tc.prepared(gjToolbox.referenceJ2(), "stm", 600, 5);
            tc.verifyEqual([map.n map.m map.pMax], [3 7 0]);
            tc.verifyEqual(map.stmPosition, 2:4);
            tc.verifyEqual(map.stmVelocity, 5:7);
            [R0, V0] = gjToolbox.VariationalSource.initialColumns(map, tc.R0, tc.V0);
            tc.verifyEqual(R0, [tc.R0, eye(3), zeros(3)]);
            tc.verifyEqual(V0, [tc.V0, zeros(3), eye(3)]);
            tc.verifyEqual(gjToolbox.VariationalSource.stmFromColumns(map, R0, V0), ...
                eye(6));
            n0 = vdyn.Budget.total;
            A = vdyn.accel(0, R0, V0, "predictor");
            tc.verifyEqual(vdyn.Budget.total - n0, 1);
            [Gr, Gv] = vdyn.Source.Inner.gradient(0, tc.R0, tc.V0);
            tc.verifyEqual(A(:, 1), gjToolbox.referenceJ2().accel(0, tc.R0, tc.V0));
            tc.verifyEqual(A(:, map.stmPosition), Gr);
            tc.verifyEqual(A(:, map.stmVelocity), Gv);
            tc.verifyError(@() vdyn.accel(0, R0(:, 1:3), V0(:, 1:3)), ...
                'gjToolbox:variational:columns');
            % parameters: bucketed oscillator, three active at t = 1000
            src = gjTestSupport.OscillatorSource(BucketSeconds = 900);
            [vp, mp] = tc.prepared(src, "stm+params", 3600, 5);
            tc.verifyEqual([mp.pMax mp.m], [3 10]);
            [R0, V0] = gjToolbox.VariationalSource.initialColumns(mp, [1; 2; 3], ...
                [0; 0; 0]);
            A = vp.accel(1000, R0, V0);
            tc.verifyEqual(A(:, mp.params), eye(3));          % Gp alone: columns zero
            tc.verifyEqual(vp.Source.ParameterSpec.Count, 12);
            tc.verifyFalse(vp.CountsColumns);
        end

        function tEveryDocumentedErrorIdentifierExists(tc)
            % [CONTRACT] Documented equals raised, both directions, per file.
            root = fileparts(fileparts(mfilename('fullpath')));
            pat = 'gjToolbox:variational:[a-zA-Z]\w*';
            for f = ["VariationalSource", "modelVariational"]
                file = fullfile(root, 'toolbox', '+gjToolbox', f + ".m");
                lines = readlines(file);
                [~, ~, block] = gjToolboxBuild.helpBlock(file);
                documented = unique(string(regexp(strjoin(block, newline), pat, ...
                    'match')));
                code = lines(~startsWith(strtrim(lines), "%"));
                thrown = unique(string(regexp(strjoin(code, newline), pat, 'match')));
                tc.verifyEqual(sort(documented(:)), sort(thrown(:)), f);
            end
        end

    end

    methods (Test, TestTags = {'property'})

        function tSensitivityIsExactlyZeroBeforeItsWindowOpens(tc)
            % [PROPERTY] With windows starting at 900 s, the parameter slots
            % integrated from zero stay EXACTLY zero (bitwise) at every
            % node before 900 s and become non-zero after: Gr 0 + Gv 0 +
            % no Gp is 0 exactly. (The step ENDING at 900 s already
            % evaluates inside the open window, so node 181 is excluded.)
            src = gjTestSupport.OscillatorSource(BucketSeconds = 900, ...
                BucketOffset = 900);
            [vdyn, map] = tc.prepared(src, "stm+params", 3600, 5);
            [R0, V0] = gjToolbox.VariationalSource.initialColumns(map, [1; 2; 3], ...
                [0.1; 0; 0]);
            [R, V] = gjTestSupport.rk4(vdyn, 0, R0, V0, 5, 240);   % to 1200 s
            tc.verifyEqual(R(:, map.params, 180), zeros(3));       % t = 895
            tc.verifyEqual(V(:, map.params, 180), zeros(3));
            tc.verifyTrue(all(R(:, map.params, 1:180) == 0, 'all'));
            tc.verifyTrue(all(V(:, map.params, 1:180) == 0, 'all'));
            tc.verifyTrue(any(R(:, map.params, end) ~= 0, 'all'));  % t = 1200
        end

        function tStmIdentitiesOnTheReferenceStepper(tc)
            % [PROPERTY] Phi(t2,t0) = Phi(t2,t1) Phi(t1,t0) to 1e-12: on a
            % linear system the RK4 propagator composes exactly, so only the
            % order of the matrix products differs (roundoff). Phi(t0,t1) =
            % inv(Phi(t1,t0)) and Phi' J Phi = J hold for the exact flow and
            % for RK4 only to its global error: N (h omega)^4 = 600 *
            % (2 * 1.1e-3)^4 = 1.4e-8 for h = 2 s on LEO; tolerance 1e-7.
            % The 1e-12 figures for these two are the L6 kernel's (D-38).
            h = 2; N = 600; t1 = 300;
            for src = {gjToolbox.referenceTwoBody(), gjToolbox.referenceJ2()}
                [vdyn, map] = tc.prepared(src{1}, "stm", h * N, h);
                [R0, V0] = gjToolbox.VariationalSource.initialColumns(map, ...
                    tc.R0, tc.V0);
                [R, V] = gjTestSupport.rk4(vdyn, 0, R0, V0, h, N);
                Phi = @(k) gjToolbox.VariationalSource.stmFromColumns(map, ...
                    R(:, :, k), V(:, :, k));
                P20 = Phi(N + 1); P10 = Phi(t1 + 1);
                [R1, V1] = gjToolbox.VariationalSource.initialColumns(map, ...
                    R(:, 1, t1 + 1), V(:, 1, t1 + 1));
                [Rb, Vb] = gjTestSupport.rk4(vdyn, h * t1, R1, V1, h, N - t1);
                P21 = gjToolbox.VariationalSource.stmFromColumns(map, ...
                    Rb(:, :, end), Vb(:, :, end));
                tc.verifyEqual(P21 * P10, P20, 'RelTol', 1e-12, ...
                    'AbsTol', 1e-12 * norm(P20));
                [Rc, Vc] = gjTestSupport.rk4(vdyn, h * t1, R1, V1, -h, t1);
                P01 = gjToolbox.VariationalSource.stmFromColumns(map, ...
                    Rc(:, :, end), Vc(:, :, end));
                tc.verifyEqual(P01 * P10, eye(6), 'AbsTol', 1e-7 * norm(P10));
                J = [zeros(3) eye(3); -eye(3) zeros(3)];
                tc.verifyEqual(P20.' * J * P20, J, 'AbsTol', 1e-7 * norm(P20)^2);
            end
        end

        function tStmMatchesFiniteDifferencesOfTheTrajectory(tc)
            % [PROPERTY] Columns of Phi against a five-point central
            % difference of the propagated trajectory with respect to each
            % initial component (1 m, 1e-3 m/s): truncation ~ delta^4 /
            % r^3 is negligible, roundoff eps |r| / delta ~ 1.5e-9, so 8
            % digits (the L3.3 figure, relative to the column norm).
            h = 2; N = 300;
            [vdyn, map] = tc.prepared(gjToolbox.referenceJ2(), "stm", h * N, h);
            [R0, V0] = gjToolbox.VariationalSource.initialColumns(map, tc.R0, tc.V0);
            [R, V] = gjTestSupport.rk4(vdyn, 0, R0, V0, h, N);
            Phi = gjToolbox.VariationalSource.stmFromColumns(map, R(:, :, end), ...
                V(:, :, end));
            plain = gjToolbox.Dynamics(gjToolbox.referenceJ2());
            g = gjToolbox.Grid(0, h, N);
            plain.prepare(gjToolbox.DynamicsSource.context(g, StateSize = 3));
            function y = final(dr, dv)
                [Rp, Vp] = gjTestSupport.rk4(plain, 0, tc.R0 + dr, tc.V0 + dv, h, N);
                y = [Rp(:, 1, end); Vp(:, 1, end)];
            end
            for i = 1:6
                e = zeros(3, 1);
                if i <= 3
                    d = 1; e(i) = d;
                    f = @(s) final(s * e, zeros(3, 1));
                else
                    d = 1e-3; e(i - 3) = d;
                    f = @(s) final(zeros(3, 1), s * e);
                end
                col = (-f(2) + 8 * f(1) - 8 * f(-1) + f(-2)) / (12 * d);
                tc.verifyEqual(Phi(:, i), col, 'AbsTol', 1e-8 * norm(Phi(:, i)), ...
                    sprintf('column %d', i));
            end
        end

        function tClosedBucketReconstructionMatchesCarrying(tc)
            % [PROPERTY] A bucket open over [0, 900) then closed: the
            % sensitivity carried to 1800 s equals Phi(t,t0) Phi(tj,t0)^-1
            % S(tj) to 1e-10 (the same RK4 propagator, applied as one
            % product or two; cond(Phi(tj,t0)) ~ 1e3 over 900 s). THE test
            % of the windowed scheme.
            src = gjTestSupport.OscillatorSource(BucketSeconds = 900, ...
                BucketCount = 1);
            h = 2; N = 900;
            [vdyn, map] = tc.prepared(src, "stm+params", h * N, h);
            tc.verifyEqual(map.pMax, 3);
            [R0, V0] = gjToolbox.VariationalSource.initialColumns(map, [1; 2; 3], ...
                [0.1; -0.2; 0.3]);
            [R, V] = gjTestSupport.rk4(vdyn, 0, R0, V0, h, N);
            kj = 451;                                   % t = 900 s
            Pj = gjToolbox.VariationalSource.stmFromColumns(map, R(:, :, kj), ...
                V(:, :, kj));
            Pt = gjToolbox.VariationalSource.stmFromColumns(map, R(:, :, end), ...
                V(:, :, end));
            for k = 1:3
                Sj = gjToolbox.VariationalSource.sensitivityFromColumns(map, ...
                    R(:, :, kj), V(:, :, kj), k);
                St = gjToolbox.VariationalSource.sensitivityFromColumns(map, ...
                    R(:, :, end), V(:, :, end), k);
                rec = Pt * (Pj \ Sj);
                tc.verifyEqual(rec, St, 'AbsTol', 1e-10 * norm(St), ...
                    sprintf('slot %d', k));
                tc.verifyGreaterThan(norm(St), 0);
            end
        end

    end

    methods (Test, TestTags = {'perf'})

        function tExtendedSystemCostsLessThanTwiceTheTrajectory(tc)
            % [PERF] m = 10 (trajectory + STM + 3 slots) against m = 1 with
            % a ~30 us force model and a cheap analytic gradient: the
            % gradient is evaluated once and applied by matrix products,
            % so the ratio must stay under 2 (the L3.3 figure). Median of
            % 15 repeats of 100 calls.
            f = @(t, r, v) iBusy(r);
            g = @(t, r, v) deal(-1e-6 * eye(3), zeros(3));
            src = gjToolbox.FunctionHandleSource(f, Gradient = g, Vectorized = true);
            dyn = gjToolbox.Dynamics(src);
            grid = gjToolbox.Grid(0, 5, 100);
            dyn.prepare(gjToolbox.DynamicsSource.context(grid, StateSize = 3));
            [vdyn, map] = gjToolbox.modelVariational(dyn, "stm+params", MaxActive = 3);
            vdyn.prepare(gjToolbox.DynamicsSource.context(grid, StateSize = 3, ...
                MaxColumns = map.m));
            [R0, V0] = gjToolbox.VariationalSource.initialColumns(map, tc.R0, tc.V0);
            ratios = zeros(1, 15);
            for rep = 1:15
                t0 = tic;
                for j = 1:100
                    dyn.accel(0, tc.R0, tc.V0);
                end
                one = toc(t0);
                t0 = tic;
                for j = 1:100
                    vdyn.accel(0, R0, V0);
                end
                ten = toc(t0);
                ratios(rep) = ten / one;
            end
            fprintf(['    modelVariational m = 10 costs %.2f x m = 1 ' ...
                '(%.0f us model)\n'], median(ratios), 1e4 * one);
            tc.verifyLessThan(median(ratios), 2);
        end

    end
end

% -------------------------------------------------------------------------
function a = iBusy(r)
%IBUSY A ~30 microsecond stand-in for a force model.
a = r;
for k = 1:600
    a = a - 1e-3 * a ./ (1 + a.^2);
end
end
