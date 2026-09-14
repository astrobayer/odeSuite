classdef tPlan < matlab.unittest.TestCase
%TPLAN Tests for gjToolbox.corePlan and gjToolbox.Plan.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    a mathematical identity that must hold for all inputs
%     [CONTRACT]    the documented interface: shapes, identifiers, counts
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [PERF]        cost, in force evaluations first and seconds second
%     [REGRESSION]  frozen fixture comparison

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-09-14 19:30 UTC by Claude Fable 5.1 (Anthropic).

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
        function [dyn, log] = recording(~, varargin)
            log = gjTestSupport.CallLog();
            dyn = gjToolbox.Dynamics(gjTestSupport.RecordingSource(log, varargin{:}));
        end
    end

    methods (Test, TestTags = {'contract'})

        function tIncommensurateSpanErrorsWithZeroForceEvaluations(tc)
            % [CONTRACT] Step 7 s over 100 s is refused by stage 1 with the
            % grid's identifier, before prepare and before any evaluation
            % (the mock counts both); a step table that ends early is the
            % planner's own error.
            [dyn, log] = tc.recording();
            opts = gjToolbox.Options(Step = 7);
            tc.verifyError(@() gjToolbox.corePlan.all(dyn, [0 100], opts), ...
                'gjToolbox:grid:incommensurate');
            tc.verifyError(@() gjToolbox.corePlan.all(dyn, [0 100], ...
                gjToolbox.Options(Step = [5 50; 10 80])), 'gjToolbox:plan:stepTable');
            tc.verifyEqual(log.Prepared, 0);
            tc.verifyEmpty(log.T);
            tc.verifyEqual(dyn.Budget.total, 0);
        end

        function tStageTwoRefusesAnUnpreparedSourceAndBothStagesArePure(tc)
            % [CONTRACT] layout on an unprepared dynamics raises the
            % documented identifier; the full plan prepares exactly once
            % and evaluates nothing.
            [dyn, log] = tc.recording();
            opts = gjToolbox.Options(Step = 60, Restarts = 1800);
            arc = gjToolbox.corePlan.grid([0 3600], opts);
            tc.verifyError(@() gjToolbox.corePlan.layout(dyn, arc, opts), ...
                'gjToolbox:plan:sourceNotPrepared');
            tc.verifyEqual(log.Prepared, 0);
            plan = gjToolbox.corePlan.all(dyn, [0 3600], opts);
            tc.verifyEqual(log.Prepared, 1);
            tc.verifyEmpty(log.T);
            tc.verifyEqual(dyn.Budget.total, 0);
            tc.verifyClass(plan, 'gjToolbox.Plan');
            tc.verifyEqual(height(plan.Breakpoints), 1);
            tc.verifyEqual(plan.Breakpoints.ReseedMode, "restart");
        end

        function tStencilSpanCoversEveryEvaluation(tc)
            % [CONTRACT] Two segments (60 s then 30 s), centred startup, a
            % user restart and a model discontinuity, run with the L4
            % kernels through gjTestSupport.runPlan: every force evaluation
            % time the mock recorded lies inside the context's StencilSpan,
            % and the span is tight - its lower edge is exactly the centred
            % stencil's reach, -half x 60 s.
            log = gjTestSupport.CallLog();
            src = gjTestSupport.RecordingSource(log, Value = [-1e-6; 0; 0]);
            dyn = gjToolbox.Dynamics(src);
            opts = gjToolbox.Options(Step = [60 3600; 30 Inf], Restarts = 5400);
            plan = gjToolbox.corePlan.all(dyn, [0 7200], opts);
            span = plan.Context.StencilSpan;
            tc.verifyEqual(span, [-4 * 60, 7200]);
            tc.verifyEqual(log.Prepared, 1);
            [~, run] = gjTestSupport.runPlan(dyn, plan, [1; 0; 0], [0; 1e-3; 0]);
            tc.verifyEqual(run.reseeds.Mode, ["interpolate"; "restart"]);
            tc.verifyGreaterThan(numel(log.T), 100);
            tc.verifyGreaterThanOrEqual(min(log.T), span(1));
            tc.verifyLessThanOrEqual(max(log.T), span(2));
            tc.verifyEqual(min(log.T), span(1));            % tight
            tc.verifyEqual(max(log.T), span(2));
        end

        function tVariationalWithoutAGradientErrorsAtPlanTime(tc)
            % [CONTRACT] A source without a gradient cannot be asked for
            % the STM; the refusal costs nothing.
            [dyn, log] = tc.recording();
            opts = gjToolbox.Options(Step = 60, Variational = "stm");
            tc.verifyError(@() gjToolbox.corePlan.all(dyn, [0 3600], opts), ...
                'gjToolbox:plan:noGradient');
            tc.verifyEmpty(log.T);
            % the callbacks' arity is checked here too
            [dyn2, ~] = tc.recording();
            tc.verifyError(@() gjToolbox.corePlan.all(dyn2, [0 3600], ...
                gjToolbox.Options(Step = 60, Events = @(t, r) r(3))), ...
                'gjToolbox:plan:callbackSignature');
            [dyn3, ~] = tc.recording();
            tc.verifyError(@() gjToolbox.corePlan.all(dyn3, [0 3600], ...
                gjToolbox.Options(Step = 60, OutputFcn = @(t, r, v) false)), ...
                'gjToolbox:plan:callbackSignature');
        end

        function tOutputPolicyTimesAndSelection(tc)
            % [CONTRACT] Output times are located as (segment, node, sigma)
            % across a step change and on the last node; times and node
            % indices outside the arc are refused; the four selections give
            % the documented storage counts and the memory follows the
            % D-49 formula.
            [dyn, ~] = tc.recording();
            % Epoch offsets 100.. ; the arc starts at 100, so arc offsets
            % are 100 less and the step table's 3600 is an ARC offset
            opts = gjToolbox.Options(Step = [60 3600; 30 Inf], ...
                OutputTimes = [100 130 3600 3715 7300]);
            plan = gjToolbox.corePlan.all(dyn, [100 7300], opts);
            q = plan.OutputPolicy.OutputTimes;
            tc.verifyEqual(q.Offset.', [0 30 3500 3615 7200]);
            tc.verifyEqual(q.Segment.', [1 1 1 2 2]);
            tc.verifyEqual(q.Node.', [0 0 58 0 120]);
            tc.verifyEqual(q.Sigma.', [0 0.5 1/3 0.5 0], 'AbsTol', 1e-12);
            tc.verifyEqual(plan.OutputPolicy.StoredNodes, 60 + 120 + 1);
            tc.verifyEqual(plan.MemoryEstimate.nodesBytes, 24 * 3 * 1 * 181);
            tc.verifyEqual(plan.MemoryEstimate.outputTimesBytes, 24 * 3 * 5);
            [dyn2, ~] = tc.recording();
            tc.verifyError(@() gjToolbox.corePlan.all(dyn2, [0 3600], ...
                gjToolbox.Options(Step = 60, OutputTimes = 3601)), ...
                'gjToolbox:plan:outputTimeOutside');
            [dyn3, ~] = tc.recording();
            tc.verifyError(@() gjToolbox.corePlan.all(dyn3, [0 3600], ...
                gjToolbox.Options(Step = 60, OutputSelection = [0 61])), ...
                'gjToolbox:plan:outputTimeOutside');
            for sel = {"all", "nodes", "final", [0 10 20 60]}
                [d, ~] = tc.recording();
                p = gjToolbox.corePlan.all(d, [0 3600], ...
                    gjToolbox.Options(Step = 60, OutputSelection = sel{1}));
                o = p.OutputPolicy;
                if isstring(sel{1}) && sel{1} == "final"
                    tc.verifyEqual(o.StoredNodes, 1);
                    tc.verifyEqual(o.GlobalNodes, 60);
                elseif isstring(sel{1})
                    tc.verifyEqual(o.StoredNodes, 61);
                    tc.verifyEqual(o.FullState, sel{1} == "all");
                else
                    tc.verifyEqual(o.StoredNodes, 4);
                end
            end
        end

        function tEveryDocumentedErrorIdentifierExists(tc)
            % [CONTRACT] Documented equals raised, both directions, for the
            % planner and the plan.
            for name = ["gjToolbox.corePlan", "gjToolbox.Plan"]
                file = string(which(name));
                lines = readlines(file);
                [~, ~, block] = gjToolboxBuild.helpBlock(file);
                pat = 'gjToolbox:(plan|grid):[a-zA-Z]\w*';
                documented = unique(string(regexp(strjoin(block, newline), pat, ...
                    'match')));
                code = lines(~startsWith(strtrim(lines), "%"));
                thrown = unique(string(regexp(strjoin(code, newline), pat, 'match')));
                if name == "gjToolbox.corePlan"
                    % the grid's identifier is documented as delegated
                    thrown = union(thrown, "gjToolbox:grid:incommensurate");
                end
                tc.verifyEqual(sort(documented(:)), sort(thrown(:)), name);
            end
        end

    end

    methods (Test, TestTags = {'unit'})

        function tBreakpointsMergeSortAndKeepTheirOrigin(tc)
            % [UNIT] Three origins over three segments: a step change
            % coincident with a model marker is one interpolate boundary
            % naming both origins; a model discontinuity coincident with a
            % user restart is one restart; the rest keep their own mode; a
            % model breakpoint at the arc start and one outside the arc are
            % dropped; the table is sorted along the arc.
            src = gjTestSupport.OscillatorSource( ...
                Breakpoints = [0 1800 3600 9000 20000], ...
                BreakpointKinds = ["discontinuity" "discontinuity" "marker" ...
                                   "discontinuity" "discontinuity"]);
            dyn = gjToolbox.Dynamics(src);
            opts = gjToolbox.Options(Step = [60 3600; 30 7200; 30 Inf], ...
                Restarts = [9000 5400]);
            plan = gjToolbox.corePlan.all(dyn, [0 10800], opts);
            bp = plan.Breakpoints;
            tc.verifyEqual(bp.Offset.', [1800 3600 5400 7200 9000]);
            tc.verifyEqual(bp.Origin.', ["model" "model+segment" "user" "segment" ...
                "model+user"]);
            tc.verifyEqual(bp.ReseedMode.', ...
                ["restart" "interpolate" "restart" "carry" "restart"]);
            tc.verifyEqual(bp.Kind.', ["discontinuity" "marker" "" "" "discontinuity"]);
            tc.verifyEqual(bp.Segment.', [1 1 2 2 3]);
            tc.verifyEqual(bp.Node.', [30 60 60 120 60]);
            tc.verifyEqual(bp.NextSegment.', [1 2 2 3 3]);
            tc.verifyEqual(bp.GlobalNode.', [30 60 120 180 240]);
            tc.verifyEqual(bp.HistoryNodes.', [0 0 0 0 0]);
            st = plan.Stretches;
            tc.verifyEqual(st.StartMode.', ...
                ["centred" "restart" "interpolate" "restart" "carry" "restart"]);
            tc.verifyEqual(st.Steps.', [30 30 60 60 60 60]);
            tc.verifyEqual(st.FromNode.', [0 30 0 60 0 60]);
            tc.verifyEqual(st.ToNode.', [30 60 60 120 60 120]);
            % refusals
            bad = gjToolbox.Dynamics( ...
                gjTestSupport.OscillatorSource(Breakpoints = 1830));
            tc.verifyError(@() gjToolbox.corePlan.all(bad, [0 3600], ...
                gjToolbox.Options(Step = 60)), 'gjToolbox:plan:breakpointOffNode');
            tc.verifyError(@() gjToolbox.corePlan.all(gjToolbox.Dynamics( ...
                gjTestSupport.OscillatorSource()), [0 3600], ...
                gjToolbox.Options(Step = 60, Restarts = 3700)), ...
                'gjToolbox:plan:restartOutside');
            tc.verifyError(@() gjToolbox.corePlan.all(gjToolbox.Dynamics( ...
                gjTestSupport.OscillatorSource()), [0 3600], ...
                gjToolbox.Options(Step = 60, Restarts = 1830)), ...
                'gjToolbox:plan:breakpointOffNode');
        end

        function tReseedModeSelectionHistoryAndShortStretches(tc)
            % [UNIT] Coarsening 30 -> 60 s records the history the
            % interpolate needs (ceil(order h2/h1) + M = 25 nodes at order
            % 8); refining records none; a same-step segment boundary is a
            % carry; a stretch too short for its startup is refused (a
            % centred first stretch of 2 steps against top = 4; a restart
            % 60 s before the end against order 8); a backward arc plans
            % with negative steps and offsets.
            [d1, ~] = tc.recording();
            p1 = gjToolbox.corePlan.all(d1, [0 7200], ...
                gjToolbox.Options(Step = [30 3600; 60 Inf]));
            tc.verifyEqual(p1.Breakpoints.HistoryNodes, 25);
            tc.verifyEqual(p1.Breakpoints.ReseedMode, "interpolate");
            [d2, ~] = tc.recording();
            p2 = gjToolbox.corePlan.all(d2, [0 7200], ...
                gjToolbox.Options(Step = [60 3600; 30 Inf]));
            tc.verifyEqual(p2.Breakpoints.HistoryNodes, 0);
            [d3, ~] = tc.recording();
            p3 = gjToolbox.corePlan.all(d3, [0 7200], ...
                gjToolbox.Options(Step = [60 3600; 60 Inf]));
            tc.verifyEqual(p3.Breakpoints.ReseedMode, "carry");
            tc.verifyEqual(numel(p3.Grids), 2);
            [d4, ~] = tc.recording();
            tc.verifyError(@() gjToolbox.corePlan.all(d4, [0 7200], ...
                gjToolbox.Options(Step = [60 120; 30 Inf])), ...
                'gjToolbox:plan:segmentTooShort');
            [d5, ~] = tc.recording();
            tc.verifyError(@() gjToolbox.corePlan.all(d5, [0 7200], ...
                gjToolbox.Options(Step = 60, Restarts = 7140)), ...
                'gjToolbox:plan:segmentTooShort');
            % backward
            [d6, ~] = tc.recording();
            p6 = gjToolbox.corePlan.all(d6, [3600 0], gjToolbox.Options(Step = 60, ...
                Restarts = 1800, OutputTimes = 2400));
            tc.verifyEqual(p6.Direction, -1);
            tc.verifyEqual(p6.Grids{1}.Step, -60);
            tc.verifyEqual(p6.Span, [0 -3600]);
            tc.verifyEqual(p6.Breakpoints.Offset, -1800);
            tc.verifyEqual(p6.Breakpoints.Node, 30);
            tc.verifyEqual(p6.OutputPolicy.OutputTimes.Offset, -1200);
            tc.verifyEqual(p6.OutputPolicy.OutputTimes.Node, 20);
            tc.verifyEqual(p6.Context.StencilSpan, [-3600, 240]);
            tc.verifyEqual(seconds(p6.Epoch - p6.Grids{1}.Epoch), 0);
        end

        function tSummaryReportsEveryFieldAndIsStableOnAMinimalPlan(tc)
            % [UNIT] The report names every section on a rich plan and on
            % the smallest legal one (four steps, nothing else).
            src = gjTestSupport.OscillatorSource(BucketSeconds = 900, ...
                Breakpoints = 1800);
            dyn = gjToolbox.Dynamics(src);
            opts = gjToolbox.Options(Step = [60 3600; 30 Inf], ...
                Variational = "stm+params", OutputTimes = 100, ...
                Events = @(t, r, v) deal(r(3), 0, 1));
            plan = gjToolbox.corePlan.all(dyn, [0 7200], opts);
            txt = plan.summary();
            for key = ["order 8", "epoch (TAI)", "segments      : 2", ...
                       "boundaries    : 2", "1 restart, 1 interpolate", ...
                       "first startup : centred", ...
                       "10 carried (stm+params) for 24 parameter(s)", ...
                       "1 output time(s)", "Events yes", "force evals", "memory"]
                tc.verifyTrue(contains(txt, key), key);
            end
            printed = evalc('plan.summary()');
            tc.verifyEqual(string(strtrim(printed)), strtrim(txt));
            [d, ~] = tc.recording();
            small = gjToolbox.corePlan.all(d, [0 240], gjToolbox.Options(Step = 60));
            t2 = small.summary();
            tc.verifyTrue(contains(t2, "boundaries    : 0 (none)"));
            tc.verifyTrue(contains(t2, "5 node(s)"));
            tc.verifyTrue(contains(t2, "1 carried (none) for 0 parameter(s)"));
            % the plan is immutable and the constructor checks its fields
            tc.verifyError(@() iAssign(small), 'MATLAB:class:SetProhibited');
            tc.verifyError(@() gjToolbox.Plan(struct('Order', 8)), ...
                'gjToolbox:plan:fields');
        end

    end

    methods (Test, TestTags = {'property'})

        function tParametersDeclaredAgainstColumnsCarried(tc)
            % [PROPERTY] The same source over 1 day and 30 days declares
            % 288 and 8640 parameters (3 per 15-minute bucket) and carries
            % 10 columns in both cases: 1 + 2n + pMax with pMax = 3, not
            % 1 + 2n + p.
            for days = [1 30]
                src = gjTestSupport.OscillatorSource(BucketSeconds = 900);
                dyn = gjToolbox.Dynamics(src);
                opts = gjToolbox.Options(Step = 60, Variational = "stm+params");
                plan = gjToolbox.corePlan.all(dyn, [0 86400 * days], opts);
                tc.verifyEqual(plan.Parameters.declared, 288 * days);
                tc.verifyEqual(plan.Parameters.windowed, 288 * days);
                tc.verifyEqual(plan.Parameters.carried, 3);
                tc.verifyEqual(plan.ColumnMap.m, 1 + 2 * 3 + 3);
                tc.verifyNotEqual(plan.ColumnMap.m, 1 + 2 * 3 + 288 * days);
                tc.verifyEqual(height(plan.ActivationSchedule), 288 * days);
                tc.verifyEqual(dyn.Budget.total, 0);
            end
        end

        function tActivationScheduleMatchesTheWindowsExactly(tc)
            % [PROPERTY] At every node of a 1-day + 10-minute arc but the
            % last, the parameters the schedule holds open equal
            % DynamicsSource.activeAt on the spec; the closing node of each
            % bucket is its store point; slots repeat 1, 2, 3; the last
            % bucket, which the arc cuts, is marked clipped and closes on
            % the last node (where the spec still says open - the clip IS
            % the difference); an off-node window edge is refused.
            src = gjTestSupport.OscillatorSource(BucketSeconds = 900);
            dyn = gjToolbox.Dynamics(src);
            opts = gjToolbox.Options(Step = 60, Variational = "stm+params");
            plan = gjToolbox.corePlan.all(dyn, [0 86400 + 600], opts);
            sch = plan.ActivationSchedule;
            spec = dyn.ParameterSpec;
            tc.verifyEqual(spec.Count, 97 * 3);
            for k = 0:1449
                t = 60 * k;
                open = sch.OpenOffset <= t & t < sch.CloseOffset;
                fromSchedule = sort(sch.Parameter(open)).';
                fromSpec = find(gjToolbox.DynamicsSource.activeAt(spec, t));
                tc.assertEqual(fromSchedule, fromSpec, sprintf('t = %g', t));
            end
            tEnd = 60 * 1450;
            open = sch.OpenOffset <= tEnd & tEnd < sch.CloseOffset;
            tc.verifyEmpty(sch.Parameter(open));
            tc.verifyEqual(find(gjToolbox.DynamicsSource.activeAt(spec, tEnd)), ...
                289:291);
            tc.verifyEqual(sch.SlotAtOpen, repmat([1; 2; 3], 97, 1));
            tc.verifyEqual(sch.CloseNode(1:3), [15; 15; 15]);
            tc.verifyEqual(sch.OpenNode(4:6), [15; 15; 15]);
            tc.verifyEqual(sch.CloseNode(end), 1450);
            tc.verifyTrue(all(sch.ClippedClose(end - 2:end)));
            tc.verifyFalse(any(sch.ClippedClose(1:end - 3)));
            tc.verifyFalse(any(sch.ClippedOpen));
            tc.verifyEqual(plan.MemoryEstimate.closedBucketBytes, 8 * 291 * (6 + 36));
            off = gjToolbox.Dynamics(gjTestSupport.OscillatorSource( ...
                BucketSeconds = 900, BucketOffset = 30));
            tc.verifyError(@() gjToolbox.corePlan.all(off, [0 7200], opts), ...
                'gjToolbox:plan:windowOffNode');
        end

        function tBudgetEstimateWithinFivePercentOfAMeasuredRun(tc)
            % [PROPERTY] A two-body day at the GRACE step h = 5 s, order 8,
            % centred start, three user restarts, corrector "auto": the
            % plan's estimate against dyn.Budget.total after
            % gjTestSupport.runPlan, printed, within 5 % (the L5 acceptance
            % figure). The D-49 model puts startups at 57 and 41
            % evaluations and "auto" at one pass, which holds where the
            % predictor's local error is below CorrectorTol |r| - true at
            % h = 5 s; the same arc at h = 60 s is printed as the
            % counter-example (MEASURED 2026-09-14: 1.9 passes on average,
            % 65 evaluations per one-sided restart, the estimate 32 %
            % low), and its totalMax bounds it.
            dyn = gjToolbox.Dynamics(gjToolbox.referenceTwoBody());
            opts = gjToolbox.Options(Step = 5, Restarts = [21600 43200 64800]);
            plan = gjToolbox.corePlan.all(dyn, [0 86400], opts);
            est = plan.BudgetEstimate;
            tc.verifyEqual(est.startup, 57);
            tc.verifyEqual(est.reseed, 3 * 41);
            tc.verifyEqual(est.predictor, 17280);
            tc.verifyEqual(est.totalMax, est.total + 3 * 17280);
            [~, run] = gjTestSupport.runPlan(dyn, plan, tc.R0, tc.V0);
            measured = dyn.Budget.total;
            fprintf(['    budget at h = 5 s: estimated %d, measured %d (%.2f %%); ' ...
                'restarts cost %s evaluations\n'], est.total, measured, ...
                100 * (est.total / measured - 1), mat2str(run.reseeds.Evals.'));
            tc.verifyEqual(est.total / measured, 1, 'AbsTol', 0.05);
            dyn60 = gjToolbox.Dynamics(gjToolbox.referenceTwoBody());
            plan60 = gjToolbox.corePlan.all(dyn60, [0 86400], ...
                gjToolbox.Options(Step = 60, Restarts = [21600 43200 64800]));
            gjTestSupport.runPlan(dyn60, plan60, tc.R0, tc.V0);
            fprintf('    budget at h = 60 s: estimated %d, max %d, measured %d\n', ...
                plan60.BudgetEstimate.total, plan60.BudgetEstimate.totalMax, ...
                dyn60.Budget.total);
            tc.verifyLessThan(dyn60.Budget.total, plan60.BudgetEstimate.totalMax);
            tc.verifyError(@() gjToolbox.corePlan.all(gjToolbox.Dynamics( ...
                gjToolbox.referenceTwoBody()), [0 86400], ...
                gjToolbox.Options(Step = 60, MaxForceEvals = 1000)), ...
                'gjToolbox:plan:budget');
        end

    end

    methods (Test, TestTags = {'perf'})

        function tPlanningAThirtyDayArcIsCheap(tc)
            % [PERF] A 30-day, 5 s, 15-minute-bucket arc (8640 parameters,
            % 2880 boundaries) plans in under 3 x the 1-day time scaled by
            % 30 (linear), and the 1-day time itself is printed.
            t1 = zeros(1, 3); t30 = zeros(1, 3);
            for rep = 1:3
                src = gjTestSupport.OscillatorSource(BucketSeconds = 900);
                t0 = tic;
                gjToolbox.corePlan.all(gjToolbox.Dynamics(src), [0 86400], ...
                    gjToolbox.Options(Step = 5, Variational = "stm+params"));
                t1(rep) = toc(t0);
                t0 = tic;
                gjToolbox.corePlan.all(gjToolbox.Dynamics(src), [0 30 * 86400], ...
                    gjToolbox.Options(Step = 5, Variational = "stm+params"));
                t30(rep) = toc(t0);
            end
            fprintf('    planning: 1 day %.3f s, 30 days %.3f s\n', median(t1), ...
                median(t30));
            tc.verifyLessThan(median(t30), 3 * 30 * median(t1));
        end

    end
end

function iAssign(plan)
%IASSIGN Try to change an immutable plan.
plan.Order = 10;                                                   %#ok<NASGU>
end
