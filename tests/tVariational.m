classdef tVariational < matlab.unittest.TestCase
%TVARIATIONAL Tests for the variational wrapper's layout and forcing.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    an identity that must hold for all inputs in a set
%     [CONTRACT]    the documented interface: shapes, identifiers, gate rules
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [PERF]        cost, in force evaluations first and seconds second
%     [REGRESSION]  frozen fixture comparison
%
%   WHAT IS TESTED HERE, AND WHAT IS NOT. This class covers everything about
%   the extended system that can be judged WITHOUT integrating: the column
%   layout, the initial conditions, the one-gradient-per-call rule, the
%   activation windows and every documented refusal. The identities that
%   define a state transition matrix - Phi(t,t) = I, the composition rule,
%   symplecticity, agreement with finite differences of the propagated
%   trajectory - need a propagator and live in tGjPropagate, where they can
%   be stated against a real arc instead of against a mock.
%
%   That split is deliberate rather than a gap: a symplecticity test written
%   here would have to integrate, which would make this class a second,
%   untested copy of the driver.
%
%   SYNTAX
%     results = runtests('tVariational')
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
%     The forcing test compares the extended right-hand side against the
%     same quantities assembled by hand from the gradient, which is the
%     only way to see that the Gp term is applied to the right column at
%     the right time.
%
%   EXAMPLE
%     runtests('tVariational', 'Tag', 'contract')
%
%   See also GJTOOLBOX.MODELVARIATIONAL, GJTOOLBOX.VARIATIONALSOURCE.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-10 15:30 UTC by Claude Opus 5 (Anthropic).

    properties (Constant)
        Mu = 3.986004418e14;
        R0 = [6.878e6; 1e5; 2e5];
        V0 = [1e2; 7.6e3; 3e2];
    end

    methods (TestClassSetup)
        function addPaths(tc)
            import matlab.unittest.fixtures.PathFixture
            here = fileparts(mfilename('fullpath'));
            root = fileparts(here);
            tc.applyFixture(PathFixture(fullfile(root, 'toolbox')));
            tc.applyFixture(PathFixture(here));
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'unit'})

        function tColumnLayoutIsOnePlusTwoN(tc)
            % [UNIT] m = 1 + 2n for "stm", and the blocks do not overlap.
            vdyn = tVariational.build("stm");
            map = vdyn.Source.ColumnMap;
            tc.verifyEqual(map.Columns, 7);
            tc.verifyEqual(map.Trajectory, 1);
            tc.verifyEqual(map.PhiR, 2:4);
            tc.verifyEqual(map.PhiV, 5:7);
            tc.verifyEmpty(map.Parameter);
            all = [map.Trajectory, map.PhiR, map.PhiV, map.Parameter];
            tc.verifyEqual(numel(unique(all)), numel(all), ...
                'two blocks share a column');
        end

        function tInitialStateIsTheIdentityBlocks(tc)
            % [UNIT] Phi_r(t0) = [I 0], Phi_r'(t0) = [0 I].
            vdyn = tVariational.build("stm");
            map = vdyn.Source.ColumnMap;
            [R, V] = gjToolbox.VariationalSource.initialState(map, ...
                tVariational.R0, tVariational.V0);
            tc.verifySize(R, [3 7]);
            tc.verifyEqual(R(:, 1), tVariational.R0, 'AbsTol', 0);
            tc.verifyEqual(V(:, 1), tVariational.V0, 'AbsTol', 0);
            tc.verifyEqual(R(:, map.PhiR), eye(3), 'AbsTol', 0);
            tc.verifyEqual(V(:, map.PhiR), zeros(3), 'AbsTol', 0);
            tc.verifyEqual(R(:, map.PhiV), zeros(3), 'AbsTol', 0);
            tc.verifyEqual(V(:, map.PhiV), eye(3), 'AbsTol', 0);
        end

        function tModeNoneIsTheIdentity(tc)
            % [UNIT] "none" returns the input dynamics untouched.
            dyn = gjToolbox.Dynamics(gjToolbox.referenceTwoBody( ...
                tVariational.Mu));
            same = gjToolbox.modelVariational(dyn, "none");
            tc.verifyEqual(class(same.Source), class(dyn.Source));
            tc.verifyEqual(same.StateSize, dyn.StateSize);
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'property'})

        function tExtendedRightHandSideIsGrTimesTheColumn(tc)
            % [PROPERTY] Every variational column obeys Gr r + Gv v.
            %   Assembled by hand from the SAME gradient, so what is being
            %   checked is the wiring - which column gets which product -
            %   rather than the algebra of the gradient itself.
            vdyn = tVariational.build("stm");
            vdyn = vdyn.prepare(struct());
            map = vdyn.Source.ColumnMap;

            rng(4242);
            R = [tVariational.R0, 1e3 * randn(3, 6)];
            V = [tVariational.V0, 1e0 * randn(3, 6)];
            A = vdyn.accel(0, R, V);

            base = gjToolbox.Dynamics(gjToolbox.referenceTwoBody( ...
                tVariational.Mu));
            base = base.prepare(struct());
            [a1, Gr, Gv] = base.accelAndGradient(0, R(:, 1), V(:, 1));

            tc.verifyEqual(A(:, 1), a1, 'AbsTol', 0);
            for j = [map.PhiR, map.PhiV]
                tc.verifyEqual(A(:, j), Gr * R(:, j) + Gv * V(:, j), ...
                    'AbsTol', 0, sprintf('column %d', j));
            end
        end

        function tGradientIsEvaluatedOncePerCall(tc)
            % [PROPERTY] Not once per column. With m = 7 that is the
            %   difference between one force evaluation and seven, and the
            %   force-evaluation count is the number this toolbox exists to
            %   report.
            src = mockDynamicsSource(Gradient = ...
                @(t, r, v) deal(-eye(3), zeros(3)));
            dyn = gjToolbox.Dynamics(src, ValidateGradient = false);
            vdyn = gjToolbox.modelVariational(dyn, "stm");
            vdyn = vdyn.prepare(struct('Span', [0 1], ...
                'StencilSpan', [0 1]));
            log = vdyn.Source.Inner.Source.Log;
            log.reset();
            vdyn.accel(0, ones(3, 7), ones(3, 7));
            tc.verifyEqual(log.Accels, 1, ...
                'the force model was called more than once per step');
            tc.verifyEqual(log.Columns, 1, ...
                'the gradient was taken at more than the trajectory column');
        end

        function tVariationalColumnsAreNotChargedToTheBudget(tc)
            % [PROPERTY] They are a matrix multiply, not a force evaluation.
            %   Charging them would overstate a state-transition run
            %   sevenfold and make the only machine-independent performance
            %   metric in the toolbox meaningless.
            vdyn = tVariational.build("stm");
            vdyn = vdyn.prepare(struct());
            before = vdyn.Budget.total;
            vdyn.accel(0, repmat(tVariational.R0, 1, 7), ...
                repmat(tVariational.V0, 1, 7));
            tc.verifyEqual(vdyn.Budget.total - before, 1, ...
                'the extended columns were charged to the force budget');
        end

        function tSensitivityForcingRespectsItsWindow(tc)
            % [PROPERTY] Gp enters only while the bucket is open.
            %   Outside the window the column obeys the HOMOGENEOUS
            %   equation, which is the entire basis of the time-windowed
            %   scheme: a closed bucket is transported by Phi rather than
            %   carried. The gradient is set to ZERO here so the
            %   homogeneous part vanishes and what is left in the column is
            %   exactly the forcing - which makes the window observable
            %   instead of buried in a sum.
            gp = [1; 2; 3] * [10 20 30];
            src = mockDynamicsSource(ParametersPerBucket = 1, ...
                BucketSeconds = 10, ...
                Gradient = @(t, r, v) deal(zeros(3), zeros(3)), ...
                Gp = @(t, r, v) gp);
            dyn = gjToolbox.Dynamics(src, ValidateGradient = false);
            dyn = dyn.prepare(struct('Span', [0 30], ...
                'StencilSpan', [0 30]));
            vdyn = gjToolbox.modelVariational(dyn, "stm+params", ...
                ActiveParameters = 2, Windows = [10 20]);
            vdyn = vdyn.prepare(struct('Span', [0 30], ...
                'StencilSpan', [0 30]));
            map = vdyn.Source.ColumnMap;
            tc.verifyEqual(numel(map.Parameter), 1);
            tc.verifyEqual(map.ParameterId, 2);

            R = ones(3, map.Columns);
            V = ones(3, map.Columns);
            open = vdyn.accel(15, R, V);
            closedBefore = vdyn.accel(5, R, V);
            closedAfter = vdyn.accel(25, R, V);

            tc.verifyEqual(open(:, map.Parameter), gp(:, 2), ...
                'AbsTol', 0, 'the open bucket is not forced by Gp');
            tc.verifyEqual(closedBefore(:, map.Parameter), zeros(3, 1), ...
                'AbsTol', 0, 'a bucket was forced before it opened');
            tc.verifyEqual(closedAfter(:, map.Parameter), zeros(3, 1), ...
                'AbsTol', 0, 'a bucket was still forced after it closed');
        end

    end

    % =====================================================================
    methods (Test, TestTags = {'contract'})

        function tParamsWithoutStmIsRefused(tc)
            % [CONTRACT] The reconstruction needs Phi, so say so.
            dyn = gjToolbox.Dynamics(gjToolbox.referenceTwoBody( ...
                tVariational.Mu));
            f = @() gjToolbox.modelVariational(dyn, "params");
            tc.verifyError(f, 'gjToolbox:variational:paramsNeedStm');
            try
                f();
            catch err
                tc.verifyTrue(contains(err.message, 'stm+params'), ...
                    'the message does not name the mode that works');
            end
        end

        function tBreakpointKindsAreCarriedUpwardWithTheirTimes(tc)
            % [CONTRACT] Both copies, because there are two: the
            %   constructor takes the inner source's boundaries once, and
            %   prepare() takes them again after the inner source has been
            %   prepared and may have declared more. Carrying the times
            %   without the kinds demotes every declared "interpolate"
            %   back to a restart, silently (rule R2).
            src = mockDynamicsSource( ...
                Gradient = @(t, r, v) deal(-eye(3), zeros(3)), ...
                Breakpoints = [600 1800], ...
                BreakpointKinds = ["restart" "interpolate"]);
            dyn = gjToolbox.Dynamics(src, ValidateGradient = false);
            vdyn = gjToolbox.modelVariational(dyn, "stm");
            tc.verifyEqual(vdyn.Source.Breakpoints, [600 1800]);
            tc.verifyEqual(vdyn.Source.BreakpointKinds, ...
                ["restart" "interpolate"], ...
                'the constructor kept the times and dropped the kinds');
            vdyn = vdyn.prepare(struct('Span', [0 1800], ...
                'StencilSpan', [0 1800]));
            tc.verifyEqual(vdyn.Source.BreakpointKinds, ...
                ["restart" "interpolate"], ...
                'prepare() kept the times and dropped the kinds');
        end

        function tNoGradientIsRefused(tc)
            % [CONTRACT] There is nothing to linearise about.
            bare = gjToolbox.FunctionHandleSource(@(t, R, V) -R, ...
                StateSize = 3, Vectorized = "on");
            dyn = gjToolbox.Dynamics(bare, ...
                FiniteDifferenceFallback = false);
            tc.verifyError(@() gjToolbox.modelVariational(dyn, "stm"), ...
                'gjToolbox:variational:noGradient');
        end

        function tUnknownModeIsRefused(tc)
            % [CONTRACT] Four modes, and no fifth.
            dyn = gjToolbox.Dynamics(gjToolbox.referenceTwoBody( ...
                tVariational.Mu));
            tc.verifyError(@() gjToolbox.modelVariational(dyn, "phi"), ...
                'gjToolbox:variational:mode');
        end

        function tBadParameterIndicesAreRefused(tc)
            % [CONTRACT] An index outside the declared count is a layout
            %   error, and a layout error has no later symptom.
            src = mockDynamicsSource(ParametersPerBucket = 1, ...
                BucketSeconds = 10, ...
                Gradient = @(t, r, v) deal(zeros(3), zeros(3)));
            dyn = gjToolbox.Dynamics(src, ValidateGradient = false);
            dyn = dyn.prepare(struct('Span', [0 30], ...
                'StencilSpan', [0 30]));
            tc.verifyError(@() gjToolbox.modelVariational(dyn, ...
                "stm+params", ActiveParameters = 99), ...
                'gjToolbox:variational:parameters');
            tc.verifyError(@() gjToolbox.modelVariational(dyn, ...
                "stm+params", ActiveParameters = 1, ...
                Windows = [1 2 3]), ...
                'gjToolbox:variational:parameters');
        end

        function tColumnCountMismatchIsRefused(tc)
            % [CONTRACT] The map is the one authority on the layout.
            vdyn = tVariational.build("stm");
            vdyn = vdyn.prepare(struct());
            tc.verifyError(@() vdyn.accel(0, ones(3, 4), ones(3, 4)), ...
                'gjToolbox:variational:columns');
        end
    end

    % =====================================================================
    methods (Static)
        function vdyn = build(mode)
            %BUILD A two-body variational dynamics, the common fixture.
            dyn = gjToolbox.Dynamics(gjToolbox.referenceTwoBody( ...
                tVariational.Mu));
            vdyn = gjToolbox.modelVariational(dyn, mode);
        end
    end
end
