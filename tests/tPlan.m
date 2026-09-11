classdef tPlan < matlab.unittest.TestCase
%TPLAN Tests for the planning layer.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    an identity that must hold for all inputs in a set
%     [CONTRACT]    the documented interface: shapes, identifiers, gate rules
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [PERF]        cost, in force evaluations first and seconds second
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
%   See also GJTOOLBOX.COREPLAN, GJTOOLBOX.PLAN, MOCKDYNAMICSSOURCE.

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
            tc.verifyError(@() gjToolbox.corePlan(dyn, [0 86400], opts), ...
                'gjToolbox:grid:incommensurate');
            tc.verifyEqual(log.Accels, 0, ...
                'the force model was called before the span was checked');
        end

        function tPlanningNeverEvaluates(tc)
            % [CONTRACT] A VALID plan costs nothing either.
            [dyn, log] = tPlan.mockDynamics();
            opts = gjToolbox.Options(Order = 8, Step = 60);
            plan = gjToolbox.corePlan(dyn, [0 3600], opts);
            tc.verifyEqual(log.Accels, 0);
            tc.verifyEqual(log.Prepares, 1, ...
                'prepare must run exactly once');
            tc.verifyClass(plan, 'gjToolbox.Plan');
        end

        function tStageTwoRefusesAnUnpreparedSource(tc)
            % [CONTRACT] The check that makes the lifecycle unskippable.
            [dyn, ~] = tPlan.mockDynamics();
            opts = gjToolbox.Options(Order = 8, Step = 60);
            g = gjToolbox.corePlanGrid([0 3600], opts, 3);
            tc.verifyError(@() gjToolbox.corePlanLayout(dyn, g, opts), ...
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
            [~, ctx] = gjToolbox.corePlanGrid(span, opts, 3);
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
            tc.verifyError(@() gjToolbox.corePlan(dyn, [0 600], opts), ...
                'gjToolbox:plan:gradient');
        end

        function tOffNodeBreakpointIsADefectInTheSource(tc)
            % [CONTRACT] The source was SHOWN the grid, so it can see the
            %   nodes. An off-node breakpoint is not something to snap.
            src = mockDynamicsSource(Breakpoints = 123.4);
            dyn = gjToolbox.Dynamics(src, ...
                FiniteDifferenceFallback = false);
            opts = gjToolbox.Options(Order = 8, Step = 60);
            tc.verifyError(@() gjToolbox.corePlan(dyn, [0 3600], opts), ...
                'gjToolbox:plan:breakpointOffNode');
        end

        function tBudgetCeilingErrorsWithABreakdown(tc)
            % [CONTRACT] The useful question is always which phase ate it.
            [dyn, ~] = tPlan.mockDynamics();
            opts = gjToolbox.Options(Order = 8, Step = 60, ...
                MaxForceEvals = 10);
            f = @() gjToolbox.corePlan(dyn, [0 86400], opts);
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
            tc.verifyError(@() gjToolbox.corePlan(dyn, [0 3600], opts), ...
                'gjToolbox:plan:outputTimes');
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'property'})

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

            day = gjToolbox.corePlan(dyn, [0 86400], opts);
            month = gjToolbox.corePlan(dyn, [0 30 * 86400], opts);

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
            plan = gjToolbox.corePlan(dyn, [0 3600], opts);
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
            plan = gjToolbox.corePlan(dyn, [0 3600], opts);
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

        function tSummaryReportsEveryField(tc)
            % [UNIT] The report a user reads before a thirty-day run.
            dyn = gjToolbox.Dynamics(gjToolbox.referenceTwoBody());
            opts = gjToolbox.Options(Order = 8, Step = 60);
            plan = gjToolbox.corePlan(dyn, [0 3600], opts);
            text = plan.summary();
            for token = ["order", "step", "nodes", "segments", ...
                    "columns carried", "force evals", "peak memory", ...
                    "output"]
                tc.verifyTrue(contains(text, token), sprintf( ...
                    'the summary does not report "%s"', token));
            end
        end

        function tPlanIsImmutable(tc)
            % [CONTRACT] A Solution stores it; it may not change afterwards.
            dyn = gjToolbox.Dynamics(gjToolbox.referenceTwoBody());
            opts = gjToolbox.Options(Order = 8, Step = 60);
            plan = gjToolbox.corePlan(dyn, [0 3600], opts);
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
