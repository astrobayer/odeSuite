classdef tVariational < matlab.unittest.TestCase
%TVARIATIONAL Tests for the variational wrapper's layout and forcing.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    an identity that must hold for all inputs in a set
%     [CONTRACT]    the documented interface: shapes, identifiers, gate rules
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [SPEED]       cost, in force evaluations first and seconds second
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
%   THE ONE EXCEPTION IS THE TIME-WINDOWED SCHEME, because L3.3 names this
%   file for it and because it cannot be judged without integrating: a
%   closed bucket's reconstruction through Phi is compared against the same
%   bucket carried in a run of its own (decision D-187). Those tests call
%   gjToolbox.propagate and read the Solution; they copy none of the driver.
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
            tc.applyFixture(PathFixture(root));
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
            % NOT BIT FOR BIT, AND THE FIRST HOSTED RUN IS WHY (2026-12-14,
            % run 49244863730). The source forms all columns in ONE
            % matrix-matrix product, this test one matrix-vector product
            % per column. The BLAS may sum the six products of an element
            % in a different order, or fused, in the two calls: on A8 the
            % two agree to the bit, on GitHub's machines (Ubuntu and
            % Windows alike) three elements differ by one unit in the last
            % place. The bound is the forward error of a six-term dot
            % product, taken twice: each computed value is within
            % gamma_6 * S of the exact one, S = |Gr||r| + |Gv||v| and
            % gamma_6 <= 6 * eps / 2, so two of them differ by at most
            % 6 * eps * S. A wrong wiring - the product of another column -
            % is wrong by the size of the value itself and still fails.
            for j = [map.PhiR, map.PhiV]
                expected = Gr * R(:, j) + Gv * V(:, j);
                bound = 6 * eps * (abs(Gr) * abs(R(:, j)) + abs(Gv) * abs(V(:, j)));
                tc.verifyLessThanOrEqual(abs(A(:, j) - expected), bound, ...
                    sprintf('column %d', j));
            end
            % THE BOUND IS NOT A LOOPHOLE: the product of the NEXT column
            % is outside it for every column.
            cols = [map.PhiR, map.PhiV];
            for k = 1:numel(cols)
                j = cols(k);
                other = cols(mod(k, numel(cols)) + 1);
                wrong = Gr * R(:, other) + Gv * V(:, other);
                bound = 6 * eps * (abs(Gr) * abs(R(:, j)) + abs(Gv) * abs(V(:, j)));
                tc.verifyTrue(any(abs(A(:, j) - wrong) > bound), ...
                    sprintf('column %d is within the bound of column %d', j, other));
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

        function tParamsBeforePrepareIsRefused(tc)
            % [CONTRACT] "stm+params" on an UNPREPARED dynamics is refused,
            %   because its parameters are declared at prepare (decision
            %   D-288). ORACLE: the help - "ActiveParameters default: all of
            %   them". MEASURED before the fix: bucketDynamicsSource declares
            %   12 parameters at prepare, and the unprepared call returned 7
            %   columns (no sensitivity) without a word; prepared, it
            %   returns 1 + 6 + 12 = 19, which is checked here too.
            dyn = gjToolbox.Dynamics(bucketDynamicsSource());
            tc.verifyError(@() gjToolbox.modelVariational(dyn, ...
                "stm+params"), 'gjToolbox:variational:notPrepared');
            % "stm" alone needs no parameter and is still answered.
            vdyn = gjToolbox.modelVariational(dyn, "stm");
            tc.verifyEqual(vdyn.Source.ColumnMap.Columns, 7);
            dyn = dyn.prepare(struct('Span', [0 3600], ...
                'StencilSpan', [0 3600]));
            vdyn = gjToolbox.modelVariational(dyn, "stm+params");
            tc.verifyEqual(vdyn.Source.ColumnMap.Columns, ...
                7 + dyn.Source.ParameterSpec.Count);
            tc.verifyEqual(dyn.Source.ParameterSpec.Count, 12);
        end

        function tAGpNarrowerThanItsParameterIsRefused(tc)
            % [CONTRACT] Gp is full width over every declared parameter, as
            %   the interface says (D-187). A source declaring twelve and
            %   answering with three columns used to leave nine parameters
            %   unforced without a word - the sensitivities came back as
            %   zeros that looked like an answer.
            % ZERO ACCELERATION, so the startup converges at any step and
            % the run reaches bucket 2, where parameter 4 needs a column.
            src = mockDynamicsSource(ParametersPerBucket = 3, ...
                BucketSeconds = 900, Accel = @(t, R, V) zeros(size(R)), ...
                Gradient = @(t, r, v) deal(zeros(3), zeros(3)), ...
                Gp = @(t, r, v) eye(3));
            dyn = gjToolbox.Dynamics(src, ValidateGradient = false);
            tc.verifyError(@() gjToolbox.propagate(dyn, [0 3600], ...
                tVariational.R0, tVariational.V0, gjToolbox.Options( ...
                Order = 8, Step = 60, Variational = "stm+params")), ...
                'gjToolbox:variational:gpWidth');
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
    methods (Test, TestTags = {'property'})

        function tAClosedBucketIsReconstructedAsIfItWereCarried(tc)
            % [PROPERTY] THE test of L3.3's time-windowed scheme (D-187).
            %   Twelve parameters in four 900 s buckets share three carried
            %   columns, so every column serves four parameters and a closed
            %   bucket is answered through Phi(t,t0) Phi(t_j,t0)^-1 S(t_j).
            %   The reference is each bucket in a run of its own: three
            %   parameters, three columns, no reuse, the column simply
            %   carried to the end of the arc. Before D-187 the windowed run
            %   forced its columns with parameters 1 to 3 over the whole arc
            %   and parameters 4 to 12 were never computed.
            windowed = tVariational.bucketRun(0);
            times = 60 * [7 15 22 30 37 45 52 60];
            for b = 1:4
                ref = tVariational.bucketRun(b);
                own = 3 * (b - 1) + (1:3);
                slots = ref.Plan.ActivationSchedule.Column.';
                for t = times
                    k = find(ref.T == t);
                    carried = [ref.RColumns(:, slots, k); ref.VColumns(:, slots, k)];
                    S = windowed.sensitivity(t);
                    % 1e-10 RELATIVE, L3.3's figure for this comparison: both
                    % runs integrate the same linear column equation with the
                    % same Gr on the same grid, so they differ by roundoff
                    % in the boundary solve and nothing else.
                    tc.verifyEqual(S(:, own), carried, 'RelTol', 1e-10, ...
                        'AbsTol', 1e-10 * max(norm(carried), 1), sprintf( ...
                        'bucket %d at %d s', b, t));
                end
            end
        end

        function tASensitivityIsExactlyZeroBeforeItsWindowOpens(tc)
            % [PROPERTY] dr/dp_j is IDENTICALLY zero before bucket j opens,
            %   and at the node where it opens (L3.3, D-187): not small, not
            %   roundoff - zero. And nonzero one step later, or zero would
            %   be the answer to every question.
            sol = tVariational.bucketRun(0);
            for b = 2:4
                own = 3 * (b - 1) + (1:3);
                opens = 900 * (b - 1);
                for t = sol.T(sol.T <= opens).'
                    S = sol.sensitivity(t);
                    tc.verifyEqual(S(:, own), zeros(6, 3), 'AbsTol', 0, ...
                        sprintf('bucket %d at %g s', b, t));
                end
                S = sol.sensitivity(opens + 60);
                tc.verifyGreaterThan(min(vecnorm(S(:, own))), 0, ...
                    sprintf('bucket %d was not forced after it opened', b));
            end
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'precision'})

        function tAFusedSourceCarriesTheStmThroughARestart(tc)
            % [PRECISION] A fused source's Phi across a declared restart
            %   (D-304). ORACLE: the exact solution and transition matrix
            %   of fusedStepSource, whose force, Gr and Gv all jump at 1800
            %   s, by matrix exponential; and the same source unfused, to
            %   the bit. The fused evaluate() is asked at the raw t, but
            %   the variational wrapper's own accel() has already moved the
            %   restart node onto the segment's side, so the pipeline was
            %   right before D-304 as well; this pins that. Measured at
            %   order 8, h = +/-60 s: Phi 5.4e-12 and 6.0e-12 relative,
            %   nodes 7.0e-08 m. With the side nudge removed (D-218) it
            %   reads 0.039 and 1.2e+03 m. Bounds 1e-10 and 1e-6 m, 17x and
            %   14x the measurement.
            w = fusedStepSource.W;
            r0 = [7e6; 0; 0];
            v0 = [0; 7e6 * w; 0];
            [r1, v1] = fusedStepSource.truth(5400, r0, v0);
            runs = {[0 5400], r0, v0, 60; [5400 0], r1, v1, -60};
            for k = 1:2
                [span, r, v, h] = runs{k, :};
                opts = gjToolbox.Options(Order = 8, Step = h, ...
                    Variational = "stm");
                fused = gjToolbox.propagate(fusedStepSource(), span, r, v, opts);
                plain = gjToolbox.propagate(fusedStepSource(Fused = false), ...
                    span, r, v, opts);
                [rt, ~, Pt] = fusedStepSource.truth(fused.T, r0, v0);
                [~, ~, P0] = fusedStepSource.truth(span(1), r0, v0);
                exact = Pt(:, :, end) / P0;
                Phi = fused.stm(span(1), span(2));
                err = max(abs(Phi - exact) ./ max(abs(exact), 1), [], 'all');
                node = max(vecnorm(fused.R - rt.', 2, 2));
                tc.verifyLessThan(err, 1e-10, sprintf('Phi error %.3g', err));
                tc.verifyLessThan(node, 1e-6, sprintf('node error %.3g m', node));
                tc.verifyEqual(fused.R, plain.R, 'AbsTol', 0);
                tc.verifyEqual(Phi, plain.stm(span(1), span(2)), 'AbsTol', 0);
                tc.verifyEqual(fused.Diagnostics.DiscontinuitiesFlagged, 0);
            end
        end

        function tLteMaxIsTheTrajectorysOnAVariationalRun(tc)
            % [PRECISION] The local error is the trajectory column's
            %   (D-305). ORACLE: the same arc with no variational columns,
            %   whose trajectory is the same to the bit. LteMax was a max
            %   over every column, and a sensitivity column is in m per
            %   parameter unit: 3.03e-06 under "stm+params" against the
            %   trajectory's 5.17e-09 m on the bucket arc. Measured after:
            %   LteMax and LteMean equal to the bit under all three modes.
            %   THE TRAJECTORY ITSELF IS COMPARED FIRST (D-326): on R2026a
            %   Update 5 the variational runs' LteMean moved by 8e-04
            %   relative while LteMax held. Column 1 was contracted inside
            %   an n*m-row BLAS product and the startup stopped on a
            %   residual over every column; D-326 removes both. A moved
            %   trajectory is reported as such, before the LTE it moves.
            mu = tVariational.Mu;
            r0 = [6.878e6; 0; 0];
            v0 = [0; sqrt(mu / 6.878e6); 0];
            modes = ["none", "stm", "stm+params"];
            d = cell(1, 3);
            R = cell(1, 3);
            for k = 1:3
                src = bucketDynamicsSource(Buckets = 4, Seconds = 900, ...
                    Only = 0, Mu = mu);
                dyn = gjToolbox.Dynamics(src, ValidateGradient = false);
                sol = gjToolbox.propagate(dyn, [0 3600], r0, v0, ...
                    gjToolbox.Options(Order = 8, Step = 60, ...
                    Startup = "onesided", Variational = modes(k)));
                d{k} = sol.Diagnostics;
                R{k} = sol.R;
            end
            tc.verifyGreaterThan(d{1}.LteMax, 0);
            for k = 2:3
                tc.verifyEqual(R{k}, R{1}, 'AbsTol', 0, ...
                    modes(k) + ": the trajectory moved with the columns");
                tc.verifyEqual(d{k}.LteMax, d{1}.LteMax, 'AbsTol', 0, modes(k));
                tc.verifyEqual(d{k}.LteMean, d{1}.LteMean, 'AbsTol', 0, modes(k));
            end
        end

        function tCondPhiIsReportedAndGrowsAsTSquared(tc)
            % [PRECISION] L3.3: cond(Phi) is reported and grows about as t^2
            %   along-track over a day (D-187). Measured on Tier A near 2, 4,
            %   8 and 15 LEO orbits: 1.16e9, 4.64e9, 1.86e10 and 6.53e10, a
            %   fitted exponent of 1.998. Whole orbits, because cond
            %   oscillates within one and a fit across that would measure
            %   the oscillation.
            mu = tVariational.Mu;
            r0 = [6.878e6; 0; 0];
            v0 = [0; sqrt(mu / 6.878e6); 0];
            period = 2 * pi * sqrt(6.878e6 ^ 3 / mu);
            ends = round([2 4 8 15] * period / 60) * 60;
            reported = zeros(size(ends));
            for k = 1:numel(ends)
                sol = gjToolbox.propagate(gjToolbox.referenceTwoBody(mu), ...
                    [0 ends(k)], r0, v0, gjToolbox.Options(Order = 8, ...
                    Step = 60, Variational = "stm"));
                cols = [sol.ColumnMap.PhiR, sol.ColumnMap.PhiV];
                last = [sol.RColumns(:, cols, end); sol.VColumns(:, cols, end)];
                reported(k) = sol.Diagnostics.CondPhi.Final;
                tc.verifyEqual(reported(k), cond(last), 'AbsTol', 0, ...
                    'CondPhi.Final is not the condition of the last Phi');
            end
            slope = polyfit(log(ends), log(reported), 1);
            % 0.1 is fifty times the measured distance from 2; what it
            % admits is a change in order or step, and what it refuses is a
            % cond that grows linearly or cubically, which is a different
            % Phi rather than a different run.
            tc.verifyEqual(slope(1), 2, 'AbsTol', 0.1, sprintf( ...
                'cond(Phi) grows as t^%.3f', slope(1)));
        end
    end

    % =====================================================================
    methods (Static)
        function sol = bucketRun(only)
            %BUCKETRUN One hour, four 900 s buckets; ONLY = 0 declares all.
            %   One-sided startup, so no evaluation reaches before t0 and
            %   the first bucket edge, at node 15, is past the startup's
            %   last node, 8.
            src = bucketDynamicsSource(Buckets = 4, Seconds = 900, ...
                Only = only, Mu = tVariational.Mu);
            dyn = gjToolbox.Dynamics(src, ValidateGradient = false);
            mu = tVariational.Mu;
            sol = gjToolbox.propagate(dyn, [0 3600], [6.878e6; 0; 0], ...
                [0; sqrt(mu / 6.878e6); 0], gjToolbox.Options(Order = 8, ...
                Step = 60, Startup = "onesided", ...
                Variational = "stm+params"));
        end

        function vdyn = build(mode)
            %BUILD A two-body variational dynamics, the common fixture.
            dyn = gjToolbox.Dynamics(gjToolbox.referenceTwoBody( ...
                tVariational.Mu));
            vdyn = gjToolbox.modelVariational(dyn, mode);
        end
    end
end
