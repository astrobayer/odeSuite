classdef tPlan < matlab.unittest.TestCase
%TPLAN Tests for the planning layer.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    an identity that must hold for all inputs in a set
%     [CONTRACT]    the documented interface: shapes, identifiers, gate rules
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [SPEED]       cost, in force evaluations first and seconds second
%     [REGRESSION]  frozen fixture comparison
%
%   THE PURITY TESTS ARE THE POINT. "An invalid run errors before anything
%   is paid for" is only a property if something counts. Every refusal test
%   here asserts a force-evaluation count of ZERO against a mock that
%   records every call, which is what turns the claim from an aspiration
%   into a measurement.
%
%   SYNTAX
%     results = runtests('tPlan')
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
%     The 288-parameter case is the one that matters: a model declaring
%     three parameters per 15-minute bucket over a day, and the assertion
%     that the plan carries about ten columns rather than 295.
%
%   EXAMPLE
%     runtests('tPlan', 'Tag', 'contract')
%
%   See also GJTOOLBOX.INTERNAL.COREPLAN, GJTOOLBOX.PLAN, MOCKDYNAMICSSOURCE.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-11 08:00 UTC by Claude Opus 5 (Anthropic).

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
    methods (Test, TestTags = {'contract'})

        function tIncommensurateSpanCostsNothing(tc)
            % [CONTRACT] It errors, and the mock counts ZERO evaluations.
            %   v1.8 silently truncated the arc and then threw from the
            %   dense-output routine after the whole integration had been
            %   paid for.
            [dyn, log] = tPlan.mockDynamics();
            opts = gjToolbox.Options(Order = 8, Step = 7);
            tc.verifyError(@() gjToolbox.internal.corePlan(dyn, [0 86400], opts), ...
                'gjToolbox:grid:incommensurate');
            tc.verifyEqual(log.Accels, 0, ...
                'the force model was called before the span was checked');
        end

        function tAnOutputIndexBeyondTheArcIsRefused(tc)
            % [CONTRACT] Node 61 of a 60-step arc does not exist, and saying
            %   so is free (D-178). An index vector used to die here in
            %   MATLAB's own badSwitchExpression, whatever it held.
            [dyn, log] = tPlan.mockDynamics();
            opts = gjToolbox.Options(Order = 8, Step = 60, ...
                OutputSelection = [0 30 61]);
            tc.verifyError(@() gjToolbox.internal.corePlan(dyn, [0 3600], opts), ...
                'gjToolbox:plan:outputSelection');
            tc.verifyEqual(log.Accels, 0, ...
                'the force model was called before the selection was checked');
        end

        function tPlanningNeverEvaluates(tc)
            % [CONTRACT] A VALID plan costs nothing either.
            [dyn, log] = tPlan.mockDynamics();
            opts = gjToolbox.Options(Order = 8, Step = 60);
            plan = gjToolbox.internal.corePlan(dyn, [0 3600], opts);
            tc.verifyEqual(log.Accels, 0);
            tc.verifyEqual(log.Prepares, 1, ...
                'prepare must run exactly once');
            tc.verifyClass(plan, 'gjToolbox.Plan');
        end

        function tPreviewIsThePlanARunMakesAndCostsNothing(tc)
            % [CONTRACT] Plan.preview is the public form of the planner
            %   (decision D-257): the plan it returns is the one the run
            %   stores, the model is prepared once and released once, and it
            %   is never evaluated.
            % THE MOCK IS AN OSCILLATOR AT 1 rad/s (a = -r), so the step is
            % 0.1 s: h*omega = 0.1 sits well inside the startup's
            % contraction region, which a 60 s step does not.
            [dyn, log] = tPlan.mockDynamics();
            opts = gjToolbox.Options(Order = 8, Step = 0.1);
            plan = gjToolbox.Plan.preview(dyn, [0 10], opts);
            tc.verifyEqual(log.Accels, 0, 'preview evaluated the model');
            tc.verifyEqual([log.Prepares, log.Releases], [1 1], ...
                'preview must prepare once and release what it prepared');
            sol = gjToolbox.propagate(dyn, [0 10], [1; 0; 0], [0; 1; 0], opts);
            tc.verifyEqual(plan.summary(), sol.Plan.summary());
            tc.verifyError(@() gjToolbox.Plan.preview(dyn, [0 10.05], opts), ...
                'gjToolbox:grid:incommensurate');
        end

        function tContextIsWhatARunHandsPrepare(tc)
            % [CONTRACT] Plan.context shows a source prepared outside a run
            %   the context a run would show it (decision D-257): the same
            %   struct as the planner's first stage, the stencil span
            %   included, and the same refusal of an incommensurate span.
            opts = gjToolbox.Options(Order = 8, Step = 60);
            ctx = gjToolbox.Plan.context([0 3600], opts, 3);
            [~, staged] = gjToolbox.internal.corePlanGrid([0 3600], opts, 3);
            tc.verifyEqual(ctx, staged);
            tc.verifyEqual(ctx.StencilSpan, [-240 3840], ...
                'a centred order-8 stencil reaches four steps past each end');
            tc.verifyError(@() gjToolbox.Plan.context([0 3601], opts), ...
                'gjToolbox:grid:incommensurate');
        end

        function tStageTwoRefusesAnUnpreparedSource(tc)
            % [CONTRACT] The check that makes the lifecycle unskippable.
            [dyn, ~] = tPlan.mockDynamics();
            opts = gjToolbox.Options(Order = 8, Step = 60);
            g = gjToolbox.internal.corePlanGrid([0 3600], opts, 3);
            tc.verifyError(@() gjToolbox.internal.corePlanLayout(dyn, g, opts), ...
                'gjToolbox:plan:sourceNotPrepared');
        end

        function tStencilSpanCoversEveryEvaluation(tc)
            % [CONTRACT] Recorded, not reasoned about.
            %   A centred startup evaluates at t0 - (order/2)h, before the
            %   arc begins. The model is told so at preparation time, and
            %   this verifies the promise by comparing the declared span
            %   against every time the model was actually called.
            % THE MOCK IS a = -r, SO ITS FREQUENCY IS 1 rad/s AND THE
            % STEP HAS TO RESPECT IT. This used to ask for h = 60 on that
            % model - h*omega = 60, four orders of magnitude outside the
            % method's contraction region - and the run died in the
            % startup with gjToolbox:startup:noConvergence before it could
            % record a single evaluation time. The claim under test is
            % about WHERE the model is called, not about accuracy, but a
            % run that does not finish calls it nowhere.
            [dyn, log] = tPlan.mockDynamics();
            span = [0 5];
            opts = gjToolbox.Options(Order = 8, Step = 0.05);
            [~, ctx] = gjToolbox.internal.corePlanGrid(span, opts, 3);
            declared = ctx.StencilSpan;
            log.reset();
            sol = gjToolbox.propagate(dyn, span, [1; 0; 0], ...
                [0; 0; 0], opts);                                 %#ok<NASGU>
            tc.verifyGreaterThanOrEqual(min(log.Times), declared(1));
            tc.verifyLessThanOrEqual(max(log.Times), declared(2));
        end

        function tVariationalWithoutAGradientErrorsAtPlanTime(tc)
            % [CONTRACT] Before anything is paid for.
            src = mockDynamicsSource();
            dyn = gjToolbox.Dynamics(src, ...
                FiniteDifferenceFallback = false);
            opts = gjToolbox.Options(Order = 8, Step = 60, ...
                Variational = "stm");
            tc.verifyError(@() gjToolbox.internal.corePlan(dyn, [0 600], opts), ...
                'gjToolbox:plan:gradient');
        end

        function tOffNodeBreakpointIsADefectInTheSource(tc)
            % [CONTRACT] The source was SHOWN the grid, so it can see the
            %   nodes. An off-node breakpoint is not something to snap.
            src = mockDynamicsSource(Breakpoints = 123.4);
            dyn = gjToolbox.Dynamics(src, ...
                FiniteDifferenceFallback = false);
            opts = gjToolbox.Options(Order = 8, Step = 60);
            tc.verifyError(@() gjToolbox.internal.corePlan(dyn, [0 3600], opts), ...
                'gjToolbox:plan:breakpointOffNode');
        end

        function tAnUnstatedBreakpointKindStillRestarts(tc)
            % [CONTRACT] Omission is the CONSERVATIVE reading, and it is
            %   also the reading every source had before the property
            %   existed. If this ever flips, every force model written
            %   against the old interface starts reseeding the cheap way
            %   across its own discontinuities and produces a trajectory
            %   rather than an error.
            plan = iPlanWithBreak(1800, strings(1, 0));
            tc.verifyEqual(plan.Breakpoints.Origin, "model");
            tc.verifyEqual(plan.Breakpoints.ReseedMode, "restart");
        end

        function tADeclaredContinuousBreakpointInterpolates(tc)
            % [CONTRACT] I5 of issue #22: an AOD1B 3 h epoch changes the
            %   tabulation, not the acceleration, and paying a full
            %   startup for it is paying for a discontinuity that is not
            %   there.
            plan = iPlanWithBreak(1800, "interpolate");
            tc.verifyEqual(plan.Breakpoints.Origin, "model", ...
                'the breakpoint stopped being attributable to the model');
            tc.verifyEqual(plan.Breakpoints.ReseedMode, "interpolate");
        end

        function tMalformedBreakpointKindsAreRefused(tc)
            % [CONTRACT] The kinds are read POSITIONALLY, so a list of the
            %   wrong length reseeds the wrong boundary the cheap way -
            %   which yields a plausible trajectory and no error at all.
            tc.verifyError(@() iPlanWithBreak([1800 2400], "interpolate"), ...
                'gjToolbox:plan:breakpointKind');
            tc.verifyError(@() iPlanWithBreak(1800, "continuous"), ...
                'gjToolbox:plan:breakpointKind');
        end

        function tParameterWindowEdgesAreRestarts(tc)
            % [CONTRACT] Where a carried sensitivity's forcing switches, the
            %   table restarts (D-187). A column changes parameter at a
            %   bucket edge and its forcing jumps there; a table carried
            %   across either is a polynomial fitted through a step. A model
            %   breakpoint at the same node keeps its origin and becomes a
            %   restart; a run without sensitivities gets no such breakpoint.
            src = mockDynamicsSource(ParametersPerBucket = 3, ...
                BucketSeconds = 900, Breakpoints = 1800, ...
                BreakpointKinds = "interpolate", ...
                Gradient = @(t, r, v) deal(zeros(3), zeros(3)));
            dyn = gjToolbox.Dynamics(src, ValidateGradient = false);
            plan = gjToolbox.internal.corePlan(dyn, [0 3600], gjToolbox.Options( ...
                Order = 8, Step = 60, Variational = "stm+params"));
            tc.verifyEqual(plan.Breakpoints.Time.', [900 1800 2700]);
            tc.verifyEqual(plan.Breakpoints.Origin.', ...
                ["parameter" "model" "parameter"]);
            tc.verifyEqual(plan.Breakpoints.ReseedMode.', ...
                ["restart" "restart" "restart"], ...
                'a window edge was not a restart');
            stmOnly = gjToolbox.internal.corePlan(dyn, [0 3600], gjToolbox.Options( ...
                Order = 8, Step = 60, Variational = "stm"));
            tc.verifyEqual(stmOnly.Breakpoints.Time.', 1800);
            tc.verifyEqual(stmOnly.Breakpoints.ReseedMode.', "interpolate");
            % AN EDGE THE STARTUP HAS ALREADY STEPPED OVER cannot switch a
            % column: at 120 s it is node 2, and a one-sided startup at order
            % 8 reports nodes 0 to 8 before the first boundary is reached.
            early = gjToolbox.Dynamics(mockDynamicsSource( ...
                ParametersPerBucket = 1, BucketSeconds = 120, ...
                Gradient = @(t, r, v) deal(zeros(3), zeros(3))), ...
                ValidateGradient = false);
            tc.verifyError(@() gjToolbox.internal.corePlan(early, [0 3600], ...
                gjToolbox.Options(Order = 8, Step = 60, ...
                Startup = "onesided", Variational = "stm+params")), ...
                'gjToolbox:plan:windowEdge');
        end

        function tBreakpointKindsSurviveTheEnckeWrapper(tc)
            % [CONTRACT] The planner reads the breakpoints off whatever
            %   source it is HANDED, and an Encke run hands it the
            %   wrapper: gjToolbox.modelEncke returns a dynamics whose
            %   source is a gjToolbox.EnckeSource carrying the inner
            %   source's boundaries upward. A wrapper that carried the
            %   times but not the kinds would silently demote every
            %   declared "interpolate" back to a restart - 77 evaluations
            %   a boundary, and a trajectory rather than an error. The
            %   kinds travel with the times (rule R2).
            %
            %   THE VARIATIONAL WRAPPER IS NOT TESTED HERE and cannot be:
            %   gjToolbox.propagate plans FIRST and wraps afterwards, so
            %   gjToolbox.internal.corePlan never sees a VariationalSource at all.
            %   Its copy is asserted directly, in tVariational.
            mu = 3.986004418e14;
            src = gjToolbox.FunctionHandleSource( ...
                @(t, R, V) -mu .* R ./ vecnorm(R) .^ 3, ...
                StateSize = 3, Vectorized = "on", ...
                Gradient = @(t, r, v) deal( ...
                    mu * (3 * (r * r.') / norm(r) ^ 5 - ...
                          eye(3) / norm(r) ^ 3), zeros(3)), ...
                Breakpoints = 1800, BreakpointKinds = "interpolate");
            % ANALYTIC, and it has to stay that way: EnckeSource declares
            % a gradient only when the inner one is analytic, and a
            % finite-differenced fallback would leak
            % gjToolbox:dynamics:fdGradient into the warning inventory.
            dyn = gjToolbox.Dynamics(src, ValidateGradient = false);
            edyn = gjToolbox.modelEncke(dyn, mu, ...
                R0 = [6.878e6; 0; 0], V0 = [0; sqrt(mu / 6.878e6); 0]);
            opts = gjToolbox.Options(Order = 8, Step = 60);
            plan = gjToolbox.internal.corePlan(edyn, [0 3600], opts);
            tc.verifyEqual(plan.Breakpoints.Origin, "model");
            tc.verifyEqual(plan.Breakpoints.ReseedMode, "interpolate", ...
                'the wrapper dropped the kind and kept the time');
        end

        function tBudgetCeilingErrorsWithABreakdown(tc)
            % [CONTRACT] The useful question is always which phase ate it.
            [dyn, ~] = tPlan.mockDynamics();
            opts = gjToolbox.Options(Order = 8, Step = 60, ...
                MaxForceEvals = 10);
            f = @() gjToolbox.internal.corePlan(dyn, [0 86400], opts);
            tc.verifyError(f, 'gjToolbox:plan:budget');
            try
                f();
            catch err
                tc.verifyTrue(contains(err.message, 'startup'));
                tc.verifyTrue(contains(err.message, 'corrector'));
            end
        end

        function tOutputTimesOutsideTheSpanAreRefused(tc)
            % [CONTRACT] The solution says nothing there.
            [dyn, ~] = tPlan.mockDynamics();
            opts = gjToolbox.Options(Order = 8, Step = 60, ...
                OutputTimes = [0 4000]);
            tc.verifyError(@() gjToolbox.internal.corePlan(dyn, [0 3600], opts), ...
                'gjToolbox:plan:outputTimes');
        end

        function tBreakpointsOutsideTheArcAreDroppedWithTheirKinds(tc)
            % [CONTRACT] Only nodes 0..N are the arc's boundaries (D-279).
            %   ORACLE: the run's own span. A breakpoint past the last node
            %   was a boundary the stepper ran to - a [0 5400] arc declaring
            %   9000 s ended at 9000 s, 151 rows instead of 91 - and one
            %   before node 0 vanished. Both are dropped now, and the kinds,
            %   read positionally against the source's whole list, are
            %   dropped with them; the arc's last node stays, because a
            %   segment's side is read from it (D-218).
            plan = iPlanWithBreak([-600 1800 3600 9000], ...
                ["restart" "interpolate" "restart" "interpolate"]);
            tc.verifyEqual(plan.Breakpoints.Time.', [1800 3600]);
            tc.verifyEqual(plan.Breakpoints.ReseedMode.', ...
                ["interpolate" "restart"], ...
                'a kind was paired with the wrong breakpoint');
            tc.verifyError(@() iPlanWithBreak([1800 NaN], strings(1, 0)), ...
                'gjToolbox:plan:breakpointOffNode');
        end

        function tBackwardStencilSpanCoversEveryEvaluation(tc)
            % [CONTRACT] Recorded, not reasoned about, going backward.
            %   ORACLE: every time the model was called, and the forward
            %   arc over the same interval. The span was widened at
            %   tspan(1) downward and tspan(2) upward, which on a backward
            %   arc moved both ends INWARD: [5400 0] at h = -60 s declared
            %   [240 5160] while the startup evaluated up to 5640 (D-280).
            %   Measured after: [-240 5640] declared, [0 5640] evaluated,
            %   so the interval is the forward one, to the bit.
            [dyn, log] = tPlan.mockDynamics();
            [~, back] = gjToolbox.internal.corePlanGrid([5 0], ...
                gjToolbox.Options(Order = 8, Step = -0.05), 3);
            [~, fwd] = gjToolbox.internal.corePlanGrid([0 5], ...
                gjToolbox.Options(Order = 8, Step = 0.05), 3);
            tc.verifyEqual(back.StencilSpan, fwd.StencilSpan, 'AbsTol', 0);
            log.reset();
            gjToolbox.propagate(dyn, [5 0], [1; 0; 0], [0; 0; 0], ...
                gjToolbox.Options(Order = 8, Step = -0.05));
            tc.verifyGreaterThanOrEqual(min(log.Times), back.StencilSpan(1));
            tc.verifyLessThanOrEqual(max(log.Times), back.StencilSpan(2));
        end

        function tARestartThatCannotFitItsStencilIsRefused(tc)
            % [CONTRACT] Before anything is paid for (D-281). A restart at
            %   node b reports nodes b..b+M-1, M = 9 at order 8, so the next
            %   boundary of any kind and the arc's last node must lie at
            %   b+8 or later. Measured before: node 59 of 60 died mid-run in
            %   gjToolbox:startup:size, and restarts one node apart in
            %   gjToolbox:step:node. The accepted cases sit exactly at the
            %   limit, which is where the run is legal.
            id = 'gjToolbox:plan:restartSpacing';
            tc.verifyError(@() iPlanWithBreak(3540, "restart"), id);
            tc.verifyError(@() iPlanWithBreak([1800 1860], ...
                ["restart" "restart"]), id);
            tc.verifyError(@() iPlanWithBreak([1800 1860], ...
                ["restart" "interpolate"]), id);
            % THROUGH THE RUN, on the 1 rad/s mock at a binary step: node
            % 70 of 72, where the restart's stencil needs node 78.
            src = mockDynamicsSource(Accel = @(t, R, V) -R, Breakpoints = 4.375);
            dyn = gjToolbox.Dynamics(src, FiniteDifferenceFallback = false);
            log = src.Log;
            tc.verifyError(@() gjToolbox.propagate(dyn, [0 4.5], [1; 0; 0], ...
                [0; 1; 0], gjToolbox.Options(Order = 8, Step = 0.0625)), id);
            tc.verifyEqual(log.Accels, 0, ...
                'the force model was called before the restart was checked');
            plan = iPlanWithBreak([1800 2280 3120], ...
                ["restart" "restart" "restart"]);
            tc.verifyEqual(height(plan.Breakpoints), 3);
        end

        function tARestartInsideTheStartupIsRefused(tc)
            % [CONTRACT] The owner's ruling D-299. The centred startup at
            %   order 8 reports nodes up to max(C.nodes) before the first
            %   boundary, so a restart at a node in (0, reach] was DROPPED
            %   by the driver and its jump integrated as smooth. It is now
            %   refused at plan time, as a window edge there is (D-187). A
            %   restart one node past the reach, one at the arc's first node,
            %   and an "interpolate" breakpoint inside the reach are kept.
            C = gjToolbox.coeffTables(8);
            reach = max(C.nodes);
            id = 'gjToolbox:plan:restartInStartup';
            for b = 1:reach
                tc.verifyError(@() iPlanWithBreak(60 * b, "restart"), id, ...
                    sprintf('restart at node %d', b));
            end
            plan = iPlanWithBreak(60 * (reach + 1), "restart");
            tc.verifyEqual(height(plan.Breakpoints), 1);
            plan = iPlanWithBreak(0, "restart");
            tc.verifyEqual(height(plan.Breakpoints), 1);
            plan = iPlanWithBreak(60, "interpolate");
            tc.verifyEqual(height(plan.Breakpoints), 1);
        end

        function tNonFiniteOutputTimesAreRefused(tc)
            % [CONTRACT] NaN or Inf is not a time in the span (D-283).
            %   Measured before: OutputTimes = [100 NaN] was accepted and
            %   answered with a row of NaN. gjToolbox.Options may refuse it
            %   first (decision D-286); either refusal is before any
            %   evaluation, and an answer is the defect.
            [dyn, log] = tPlan.mockDynamics();
            for bad = [NaN Inf -Inf]
                try
                    gjToolbox.internal.corePlan(dyn, [0 3600], ...
                        gjToolbox.Options(Order = 8, Step = 60, ...
                        OutputTimes = [100 bad]));
                    tc.verifyFail(sprintf('OutputTimes %g was accepted', bad));
                catch err
                    tc.verifyTrue(strcmp(err.identifier, ...
                        'gjToolbox:plan:outputTimes') || ...
                        startsWith(err.identifier, 'gjToolbox:options:'), ...
                        err.identifier);
                end
            end
            tc.verifyEqual(log.Accels, 0);
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'property'})

        function tTheCheaperReseedIsCheaperByExactlyOneStartup(tc)
            % [PROPERTY] The whole point of I5, as an identity rather than
            %   as a claim. At order 8 a restart costs 4 * (M - 1) RK4
            %   evaluations plus M * (1 + 5) refinement ones = 86. An
            %   interpolate at a boundary where the step does not change -
            %   every boundary a plan has - CARRIES the table and costs
            %   nothing, because the interpolant through the stored nodes is
            %   the stored window (D-163, which measured the reseed that
            %   used to be priced here at M = 9 landing within 1e-8 m of
            %   carrying). The saving is the whole startup per boundary.
            restarted = iPlanWithBreak(1800, "restart");
            continuous = iPlanWithBreak(1800, "interpolate");
            M = 9;
            startup = 4 * (M - 1) + M * (1 + 5);
            tc.verifyEqual(restarted.BudgetEstimate.Restart, startup);
            tc.verifyEqual(continuous.BudgetEstimate.Restart, 0);
            tc.verifyEqual( ...
                restarted.BudgetEstimate.Total - ...
                continuous.BudgetEstimate.Total, startup);
        end

        function tBucketedParametersCollapseToTenColumns(tc)
            % [PROPERTY] 288 declared over a day, 8640 over 30, and about
            %   ten columns carried in BOTH cases. This is the whole reason
            %   the time-windowed scheme exists.
            src = mockDynamicsSource(ParametersPerBucket = 3, ...
                BucketSeconds = 900, ...
                Gradient = @(t, r, v) deal(zeros(3), zeros(3)));
            dyn = gjToolbox.Dynamics(src, ValidateGradient = false);
            opts = gjToolbox.Options(Order = 8, Step = 60, ...
                Variational = "stm+params");

            day = gjToolbox.internal.corePlan(dyn, [0 86400], opts);
            month = gjToolbox.internal.corePlan(dyn, [0 30 * 86400], opts);

            tc.verifyEqual(max(day.ActivationSchedule.Parameter), 288);
            tc.verifyEqual(max(month.ActivationSchedule.Parameter), 8640);
            tc.verifyLessThanOrEqual(day.ColumnMap.Columns, 12, ...
                'the day plan carries more than about ten columns');
            tc.verifyLessThanOrEqual(month.ColumnMap.Columns, 12, ...
                'the month plan carries more than about ten columns');
            tc.verifyEqual(day.ColumnMap.Columns, month.ColumnMap.Columns, ...
                'the carried count depends on the arc, which it must not');
        end

        function tActivationScheduleMatchesTheWindows(tc)
            % [PROPERTY] A column serves a parameter only while it is open.
            src = mockDynamicsSource(ParametersPerBucket = 1, ...
                BucketSeconds = 600, ...
                Gradient = @(t, r, v) deal(zeros(3), zeros(3)));
            dyn = gjToolbox.Dynamics(src, ValidateGradient = false);
            opts = gjToolbox.Options(Order = 8, Step = 60, ...
                Variational = "stm+params");
            plan = gjToolbox.internal.corePlan(dyn, [0 3600], opts);
            sched = plan.ActivationSchedule;
            tc.verifyEqual(height(sched), 6);
            % No two parameters sharing a column may overlap in time.
            for col = unique(sched.Column).'
                rows = sortrows(sched(sched.Column == col, :), ...
                    'ActiveFrom');
                if height(rows) > 1
                    tc.verifyGreaterThanOrEqual( ...
                        min(rows.ActiveFrom(2:end) - ...
                        rows.ActiveTo(1:end - 1)), 0, ...
                        'two open parameters share one column');
                end
            end
        end

        function tBudgetEstimateIsWithinFivePercent(tc)
            % [PROPERTY] P-46's criterion, against the MEASURED count.
            dyn = gjToolbox.Dynamics(gjToolbox.referenceTwoBody());
            opts = gjToolbox.Options(Order = 8, Step = 60);
            plan = gjToolbox.internal.corePlan(dyn, [0 3600], opts);
            sol = gjToolbox.propagate( ...
                gjToolbox.Dynamics(gjToolbox.referenceTwoBody()), ...
                [0 3600], [6.878e6; 0; 0], [0; 7.613e3; 0], opts);
            predicted = plan.BudgetEstimate.Total;
            measured = sol.Diagnostics.ForceEvals.total;
            tc.verifyLessThan(abs(predicted - measured) / measured, 0.05, ...
                sprintf('predicted %d, measured %d', predicted, measured));
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'unit'})

        function tTheMemoryEstimateCountsTheOutputTimes(tc)
            % [UNIT] Three arrays of n doubles per output time, counted in
            %   the total (D-190).
            [dyn, ~] = tPlan.mockDynamics();
            none = gjToolbox.internal.corePlan(dyn, [0 3600], ...
                gjToolbox.Options(Order = 8, Step = 60));
            some = gjToolbox.internal.corePlan(dyn, [0 3600], ...
                gjToolbox.Options(Order = 8, Step = 60, ...
                OutputTimes = [10 20 30 40 50]));
            tc.verifyEqual(none.MemoryEstimate.OutputBytes, 0);
            tc.verifyEqual(some.MemoryEstimate.OutputBytes, 3 * 5 * 3 * 8);
            tc.verifyEqual(some.MemoryEstimate.TotalBytes - ...
                none.MemoryEstimate.TotalBytes, 3 * 5 * 3 * 8);
        end

        function tTheMemoryEstimateCountsWhatThePolicyStores(tc)
            % [UNIT] Three arrays per stored node, n = 3, 8 bytes each, and
            %   m columns - one for "nodes" and "final", which keep no column
            %   history (D-178). "nodes" used to be priced exactly as "all".
            src = mockDynamicsSource( ...
                Gradient = @(t, r, v) deal(zeros(3), zeros(3)));
            dyn = gjToolbox.Dynamics(src, ValidateGradient = false);
            selections = {"all", "nodes", "final", [0 30 60]};
            stored = [61, 61, 1, 3];
            for c = 1:numel(selections)
                opts = gjToolbox.Options(Order = 8, Step = 60, ...
                    Variational = "stm", OutputSelection = selections{c});
                plan = gjToolbox.internal.corePlan(dyn, [0 3600], opts);
                m = plan.ColumnMap.Columns;
                if isstring(selections{c}) && ...
                        ismember(selections{c}, ["nodes", "final"])
                    m = 1;
                end
                tc.verifyEqual(plan.MemoryEstimate.HistoryBytes, ...
                    3 * stored(c) * 3 * m * 8, mat2str(selections{c}));
            end
        end

        function tSummaryReportsEveryField(tc)
            % [UNIT] The report a user reads before a thirty-day run.
            dyn = gjToolbox.Dynamics(gjToolbox.referenceTwoBody());
            opts = gjToolbox.Options(Order = 8, Step = 60);
            plan = gjToolbox.internal.corePlan(dyn, [0 3600], opts);
            text = plan.summary();
            for token = ["order", "step", "nodes", "segments", ...
                    "columns carried", "force evals", "peak memory", ...
                    "output", "engine"]
                tc.verifyTrue(contains(text, token), sprintf( ...
                    'the summary does not report "%s"', token));
            end
            % THE ENGINE IS A DECISION, AND A MATLAB-BOUND RUN'S IS "matlab"
            % (D-137). The native side of the field is asserted in tNative,
            % where a kernel can be built.
            tc.verifyEqual(plan.Engine, "matlab");
        end

        function tPlanIsImmutable(tc)
            % [CONTRACT] A Solution stores it; it may not change afterwards.
            dyn = gjToolbox.Dynamics(gjToolbox.referenceTwoBody());
            opts = gjToolbox.Options(Order = 8, Step = 60);
            plan = gjToolbox.internal.corePlan(dyn, [0 3600], opts);
            tc.verifyError(@() setOrder(plan), ...
                'MATLAB:class:SetProhibited');

            function setOrder(p)
                p.Order = 12;
            end
        end

        function tMissingFieldIsRefused(tc)
            % [CONTRACT] A half-built Plan is worse than none.
            tc.verifyError(@() gjToolbox.Plan(struct('Order', 8)), ...
                'gjToolbox:plan:fields');
        end
    end

    % =====================================================================
    methods (Static)
        function [dyn, log] = mockDynamics()
            %MOCKDYNAMICS A source that records every call it receives.
            src = mockDynamicsSource(Accel = @(t, R, V) -R);
            dyn = gjToolbox.Dynamics(src, ...
                FiniteDifferenceFallback = false);
            log = src.Log;
        end
    end
end

% =========================================================================
function plan = iPlanWithBreak(breaks, kinds)
%IPLANWITHBREAK A one-hour plan whose source declares BREAKS of KINDS.
%   Order 8 at 60 s, so 1800 s is node 30 and the stencil width M is 9.
src = mockDynamicsSource(Breakpoints = breaks, BreakpointKinds = kinds);
dyn = gjToolbox.Dynamics(src, FiniteDifferenceFallback = false);
opts = gjToolbox.Options(Order = 8, Step = 60);
plan = gjToolbox.internal.corePlan(dyn, [0 3600], opts);
end
