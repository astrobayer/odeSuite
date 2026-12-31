classdef Plan
%PLAN Everything decided before the first force evaluation.
%   A Plan is what gjToolbox.propagate is handed and what
%   gjToolbox.Solution stores, so every result carries a complete,
%   inspectable record of how it was produced. It is also what a user reads
%   BEFORE committing to a thirty-day run: summary() prints the node count,
%   the breakpoints by origin, the columns carried against the parameters
%   declared, the predicted force evaluations and the predicted peak memory.
%
%   IMMUTABLE. A plan cannot be edited after construction; re-plan instead.
%   The reason is not tidiness: gjToolbox.Solution stores the plan it was
%   built from, and a plan that could change afterwards would make that
%   record a description of something else.
%
%   SYNTAX
%     plan = gjToolbox.Plan.preview(dyn, tspan, opts)
%     ctx  = gjToolbox.Plan.context(tspan, opts, n)
%     plan = gjToolbox.Plan(fields)
%     plan.summary()
%     t = plan.summary()
%
%   PROPERTIES
%     Grid          gjToolbox.Grid [1 x 1]  The time base.
%     Segments      table [S x 5]   From the grid: the unbroken node ranges.
%     Breakpoints   table [B x 3]   Variables Time (double, s), Origin
%                                   (string: "segment" | "model" | "event" |
%                                   "parameter"),
%                                   ReseedMode (string: "carry" |
%                                   "interpolate" | "restart" | "kink"). The
%                                   ORIGIN
%                                   is kept so a diagnostic can attribute a
%                                   restart to whoever asked for it. It
%                                   does NOT determine the mode: a
%                                   "segment" boundary interpolates and a
%                                   "model" one takes the kind its source
%                                   declared in BreakpointKinds, which
%                                   defaults to "restart" but may be
%                                   "interpolate" where the source says
%                                   the acceleration is continuous. A
%                                   "parameter" boundary is the edge of a
%                                   carried sensitivity's window, and is
%                                   a "restart" (decision D-187) unless the
%                                   source declares a "kink" there (D-334).
%     ColumnMap     struct [1 x 1]  What every column of the state is.
%     ActivationSchedule table [Q x 4]  Variables Column, Parameter,
%                                   ActiveFrom, ActiveTo. Empty when no
%                                   sensitivities are carried.
%     OutputPolicy  struct [1 x 1]  Fields .Selection ("all" | "nodes" |
%                                   "final" | "index"), .Nodes (the grid
%                                   nodes the policy names; for "final" the
%                                   arc's last), .InterpolationTimes,
%                                   .HasOutputFcn. Applied through stored().
%     BudgetEstimate struct [1 x 1] The predicted force evaluations.
%                                   Fields .Startup, .Predictor,
%                                   .Corrector, .Restart (the declared
%                                   restarts' reseeds), .Total (their
%                                   sum, the figure compared with
%                                   opts.MaxForceEvals) and .Columns (the
%                                   state columns carried, NOT a phase).
%                                   At run time the counter is the
%                                   dynamics' gjToolbox.Budget, whose
%                                   phases are lowercase
%                                   (gjToolbox.Phase.names) and which
%                                   counts a reseed under "startup": the
%                                   predicted .Restart is found in the
%                                   run's Diagnostics.ForceEvals.byPhase
%                                   .startup. Its ceiling, MaxEvals, holds
%                                   the evaluations actually spent.
%     MemoryEstimate struct [1 x 1] Fields .HistoryBytes, .StateBytes,
%                                   .OutputBytes (the answers to
%                                   OutputTimes), .TotalBytes, in bytes;
%                                   summary() prints .TotalBytes in MiB
%                                   (2^20 bytes).
%     Order         double [1 x 1]  opts.Order, the Gauss-Jackson order
%                                   of the literature ("GJ8"); the global
%                                   convergence order is Order+2
%                                   (decision D-248).
%     StartupMode   string [1 x 1]  "centred" | "onesided" | "seeded".
%     Engine        string [1 x 1]  "matlab" | "native": what steps the
%                                   arc. "native" means every stepping span
%                                   runs in C, through
%                                   gjToolbox.internal.coreStepNative; the startup,
%                                   the reseeds and event location stay in
%                                   MATLAB either way. It is DECIDED here
%                                   and READ by gjToolbox.propagate, so the
%                                   engine a run pays for can be read before
%                                   it is paid for (decision D-137).
%
%   METHODS
%     preview  (Static) The plan gjToolbox.propagate would make, without
%              integrating: what a run will cost, decided before it is paid
%              for. INPUTS dyn gjToolbox.Dynamics | gjToolbox.DynamicsSource |
%              function_handle, tspan double [1x2] in s from opts.Epoch, opts
%              gjToolbox.Options [1x1] (default options). OUTPUT plan. The
%              model is prepared, planned against and released; it is never
%              evaluated (decision D-257).
%     context  (Static) The struct a gjToolbox.DynamicsSource's prepare()
%              receives, exactly as gjToolbox.propagate builds it, for a
%              model prepared outside a run. INPUTS tspan double [1x2], opts
%              gjToolbox.Options [1x1], n double [1x1] the state size
%              (default 3). OUTPUT ctx struct [1x1] with .Grid, .Epoch,
%              .Span, .StencilSpan, .MaxColumns, .WantGradient,
%              .WantParamPartials, .CorrectorIters (decision D-257).
%     Plan     Constructor. INPUT fields struct [1x1] carrying every
%              property above. OUTPUT plan. Built by the planner
%              (gjToolbox.internal.corePlan); constructing one by hand is
%              possible and is how the tests exercise the printer.
%     summary  The whole plan as a readable report. INPUTS none. OUTPUT t
%              string [1x1] when an output is requested, otherwise printed.
%     stored   Which rows of a history the output policy keeps - THE rule,
%              which every integrator applies and none copies (decision
%              D-178). INPUT nodes double [1xK], the grid node of each row,
%              in order. OUTPUTS rows logical [1xK]: every row for "all" and
%              "nodes", the listed nodes for "index", the LAST row for
%              "final"; columns logical [1x1]: whether the column history
%              (Solution.RColumns, .VColumns) is kept, false for "nodes" and "final".
%     windowNodes  Every declared parameter's activation window as grid
%              nodes - THE conversion, which the driver and the Solution both
%              read (decision D-187). INPUTS none. OUTPUTS lo, hi double
%              [1xp]: the window is nodes lo..hi along the arc, -Inf or +Inf
%              where it has no edge; slot double [1xp], which of
%              ColumnMap.Parameter serves each parameter.
%
%   ERRORS
%     gjToolbox:plan:fields  A required field is missing from the struct.
%     preview raises every identifier the planner documents
%     (gjToolbox.internal.corePlan), the incommensurate span
%     gjToolbox:grid:incommensurate first among them; context raises those of
%     the grid (gjToolbox.internal.corePlanGrid).
%
%   ALGORITHM
%     None. A Plan is a record; the deciding is done in gjToolbox.internal.corePlan.
%
%   EXAMPLE
%     opts = gjToolbox.Options(Order = 8, Step = 60);
%     plan = gjToolbox.Plan.preview(gjToolbox.referenceJ2(), [0 86400], opts);
%     plan.summary();
%
%   REFERENCES
%     (none) This class implements no algorithm.
%
%   See also GJTOOLBOX.PROPAGATE, GJTOOLBOX.SOLUTION,
%   GJTOOLBOX.INTERNAL.COREPLAN.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-10 19:30 UTC by Claude Opus 5 (Anthropic).

    properties (SetAccess = immutable)
        Grid
        Segments
        Breakpoints
        ColumnMap
        ActivationSchedule
        OutputPolicy
        BudgetEstimate
        MemoryEstimate
        Order
        StartupMode
        Engine
    end

    methods
        function obj = Plan(fields)
            %PLAN Construct from a fully populated struct.
            arguments
                fields (1, 1) struct
            end
            % ENGINE IS REQUIRED, NOT DEFAULTED. A plan built without saying
            % what steps the arc would default to one engine silently, and
            % the point of the field is that nobody has to infer it (R5).
            required = ["Grid", "Segments", "Breakpoints", "ColumnMap", ...
                "ActivationSchedule", "OutputPolicy", "BudgetEstimate", ...
                "MemoryEstimate", "Order", "StartupMode", "Engine"];
            missing = setdiff(required, string(fieldnames(fields)).');
            if ~isempty(missing)
                error('gjToolbox:plan:fields', ...
                    ['A Plan needs every field; missing %s. It is built ' ...
                     'by gjToolbox.internal.corePlan, which fills all of them.'], ...
                    strjoin(missing, ", "));
            end
            for f = required
                obj.(f) = fields.(f);
            end
        end

        function out = summary(obj, varargin)
            %SUMMARY The whole plan, as the report a user reads before a run.
            %   obj.summary(FileID = fid, ShowOnScreen = false) prints through
            %   gjToolbox.internal.logbook (ci-admin R8) when called without an
            %   output: FileID, a file identifier from fopen the text also goes to
            %   (-1, default: none); ShowOnScreen, print it on screen (default true).
            options = gjToolbox.internal.optionsEntry("Plan_summary", ...
                string.empty, varargin);
            lines = strings(0, 1);
            lines(end + 1) = "Gauss-Jackson plan";
            lines(end + 1) = sprintf("  order            %d", obj.Order);
            lines(end + 1) = sprintf("  step             %.17g s", ...
                obj.Grid.Step);
            lines(end + 1) = sprintf("  nodes            %d (0..%d)", ...
                obj.Grid.N + 1, obj.Grid.N);
            lines(end + 1) = sprintf("  span             [%.17g %.17g] s", ...
                obj.Grid.span());
            lines(end + 1) = sprintf("  startup          %s", ...
                obj.StartupMode);
            lines(end + 1) = sprintf("  engine           %s", obj.Engine);

            lines(end + 1) = sprintf("  segments         %d", ...
                height(obj.Segments));
            if isempty(obj.Breakpoints)
                lines(end + 1) = "  breakpoints      none";
            else
                origins = unique(obj.Breakpoints.Origin);
                for o = origins.'
                    n = sum(obj.Breakpoints.Origin == o);
                    modes = unique(obj.Breakpoints.ReseedMode( ...
                        obj.Breakpoints.Origin == o));
                    lines(end + 1) = sprintf( ...
                        "  breakpoints      %4d from %-8s (%s)", ...
                        n, o, strjoin(modes.', ", "));           %#ok<AGROW>
                end
            end

            map = obj.ColumnMap;
            declared = 0;
            if ~isempty(obj.ActivationSchedule)
                declared = max(obj.ActivationSchedule.Parameter);
            end
            lines(end + 1) = sprintf("  columns carried  %d", map.Columns);
            lines(end + 1) = sprintf( ...
                "    trajectory 1, transition %d, sensitivity %d", ...
                numel(map.PhiR) + numel(map.PhiV), numel(map.Parameter));
            lines(end + 1) = sprintf( ...
                "  parameters       %d declared, %d carried at once", ...
                declared, numel(map.Parameter));

            b = obj.BudgetEstimate;
            lines(end + 1) = sprintf("  force evals      %d predicted", ...
                b.Total);
            for f = ["Startup", "Predictor", "Corrector", "Restart"]
                if isfield(b, f)
                    lines(end + 1) = sprintf("    %-10s %8d", f, ...
                        b.(f));                                  %#ok<AGROW>
                end
            end

            mem = obj.MemoryEstimate;
            lines(end + 1) = sprintf("  peak memory      %.1f MiB", ...
                mem.TotalBytes / 2 ^ 20);
            lines(end + 1) = sprintf("  output           %s", ...
                obj.OutputPolicy.Selection);

            text = strjoin(lines, newline);
            if nargout == 0
                gjToolbox.internal.logbook(sprintf("%s\n", text), options.FileID, ...
                    options.ShowOnScreen);                              % R8
            else
                out = text;
            end
        end

        function [rows, columns] = stored(obj, nodes)
            %STORED Which rows of a history the output policy keeps (D-178).
            %   ONE RULE, read by gjToolbox.propagate and by every
            %   alternative integrator, so no copy can disagree with it.
            %   "final" keeps the LAST of NODES, not node N: a terminal
            %   event can end the arc early, and the last node it reports is
            %   the final one. The comparison for "index" is exact, because
            %   nodes are integers.
            arguments
                obj (1, 1) gjToolbox.Plan
                nodes (1, :) double
            end
            [rows, columns] = gjToolbox.Plan.storedBy(obj.OutputPolicy, nodes);
        end

        function [lo, hi, slot] = windowNodes(obj)
            %WINDOWNODES Each parameter's window as nodes lo..hi, and its slot.
            %   IN NODES, NOT TIMES, because the driver decides at a node
            %   whether a column changes parameter, and comparing a source's
            %   times with node times in a double would miss by an ulp on any
            %   grid whose origin or step is not a small integer. The planner
            %   has already refused an edge that is not on a node, so the
            %   rounding here moves nothing. A backward arc runs its nodes
            %   against time, so lo and hi are ordered by node rather than by
            %   which edge is ActiveFrom (decision D-187).
            arguments
                obj (1, 1) gjToolbox.Plan
            end
            sched = obj.ActivationSchedule;
            p = height(sched);
            lo = -Inf(1, p);
            hi = Inf(1, p);
            slot = zeros(1, p);
            if p == 0
                return
            end
            order = sched.Parameter.';
            from = iNode(obj.Grid, sched.ActiveFrom.');
            to = iNode(obj.Grid, sched.ActiveTo.');
            lo(order) = min(from, to);
            hi(order) = max(from, to);
            [~, slot(order)] = ismember(sched.Column.', ...
                obj.ColumnMap.Parameter);
        end
    end

    methods (Static)
        function plan = preview(dyn, tspan, opts)
            %PREVIEW The plan gjToolbox.propagate would make, without integrating.
            %   The public form of the planner (decision D-257): the kernels
            %   are gjToolbox.internal, and seeing the cost of a run before
            %   paying for it is a user's question, not an internal one.
            %   PREPARED AND RELEASED HERE, because planning needs a prepared
            %   model and a caller who only looks at the plan must not be
            %   left holding one.
            arguments
                dyn
                tspan (1, 2) double
                opts (1, 1) gjToolbox.Options = gjToolbox.Options()
            end
            if ~isa(dyn, 'gjToolbox.Dynamics')
                dyn = gjToolbox.Dynamics(dyn);
            end
            [plan, prepared] = gjToolbox.internal.corePlan(dyn, tspan, opts);
            prepared.release();
        end

        function ctx = context(tspan, opts, n)
            %CONTEXT What prepare() receives, as gjToolbox.propagate builds it.
            %   For a source prepared outside a run - a test, or a caller that
            %   tabulates its own inputs - so that it is shown the grid and
            %   the stencil span a run would show it (decision D-257).
            arguments
                tspan (1, 2) double
                opts (1, 1) gjToolbox.Options
                n (1, 1) double {mustBeInteger, mustBePositive} = 3
            end
            [~, ctx] = gjToolbox.internal.corePlanGrid(tspan, opts, n);
        end
    end

    methods (Static, Hidden)
        function [rows, columns] = storedBy(policy, nodes)
            %STOREDBY The rule behind stored(), for a policy with no Plan yet.
            %   gjToolbox.internal.corePlanLayout prices the stored history before the
            %   Plan exists, and it prices it by this rule rather than by a
            %   copy of it.
            rows = true(size(nodes));
            switch policy.Selection
                case "final"
                    rows(1:end - 1) = false;
                case "index"
                    rows = ismember(nodes, policy.Nodes);
            end
            columns = ~ismember(policy.Selection, ["nodes", "final"]);
        end
    end
end

% =========================================================================
function k = iNode(grid, t)
%INODE The node of each time on GRID; an infinite time stays infinite.
k = t;
finite = isfinite(t);
k(finite) = round(grid.indexOf(t(finite)));
if grid.Step < 0
    k(~finite) = -t(~finite);
end
end
