classdef Plan
%PLAN Everything decided before the first force evaluation, as one object.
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
%                                   "interpolate" | "restart"). The ORIGIN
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
%                                   always a "restart" (decision D-187).
%     ColumnMap     struct [1 x 1]  What every column of the state is.
%     ActivationSchedule table [Q x 4]  Variables Column, Parameter,
%                                   ActiveFrom, ActiveTo. Empty when no
%                                   sensitivities are carried.
%     OutputPolicy  struct [1 x 1]  Fields .Selection ("all" | "nodes" |
%                                   "final" | "index"), .Nodes (the grid
%                                   nodes the policy names; for "final" the
%                                   arc's last), .InterpolationTimes,
%                                   .HasOutputFcn. Applied through stored().
%     BudgetEstimate struct [1 x 1] Predicted evaluations by phase, plus
%                                   .Total.
%     MemoryEstimate struct [1 x 1] Fields .HistoryBytes, .StateBytes,
%                                   .OutputBytes (the answers to
%                                   OutputTimes), .TotalBytes.
%     Order         double [1 x 1]  The integration order.
%     StartupMode   string [1 x 1]  "centred" | "onesided" | "seeded".
%     Engine        string [1 x 1]  "matlab" | "native": what steps the
%                                   arc. "native" means every stepping span
%                                   runs in C, through
%                                   gjToolbox.coreStepNative; the startup,
%                                   the reseeds and event location stay in
%                                   MATLAB either way. It is DECIDED here
%                                   and READ by gjToolbox.propagate, so the
%                                   engine a run pays for can be read before
%                                   it is paid for (decision D-137).
%
%   METHODS
%     Plan     Constructor. INPUT fields struct [1x1] carrying every
%              property above. OUTPUT plan. Built by gjToolbox.corePlan;
%              constructing one by hand is possible and is how the tests
%              exercise the printer.
%     summary  The whole plan as a readable report. INPUTS none. OUTPUT t
%              string [1x1] when an output is requested, otherwise printed.
%     stored   Which rows of a history the output policy keeps - THE rule,
%              which every integrator applies and none copies (decision
%              D-178). INPUT nodes double [1xK], the grid node of each row,
%              in order. OUTPUTS rows logical [1xK]: every row for "all" and
%              "nodes", the listed nodes for "index", the LAST row for
%              "final"; columns logical [1x1]: whether the column history
%              (Solution.Y, .Yv) is kept, false for "nodes" and "final".
%     windowNodes  Every declared parameter's activation window as grid
%              nodes - THE conversion, which the driver and the Solution both
%              read (decision D-187). INPUTS none. OUTPUTS lo, hi double
%              [1xp]: the window is nodes lo..hi along the arc, -Inf or +Inf
%              where it has no edge; slot double [1xp], which of
%              ColumnMap.Parameter serves each parameter.
%
%   ERRORS
%     gjToolbox:plan:fields  A required field is missing from the struct.
%
%   ALGORITHM
%     None. A Plan is a record; the deciding is done in gjToolbox.corePlan.
%
%   EXAMPLE
%     plan = gjToolbox.corePlan(dyn, [0 86400], opts);
%     plan.summary();
%
%   REFERENCES
%     (none) This class implements no algorithm.
%
%   See also GJTOOLBOX.COREPLAN, GJTOOLBOX.PROPAGATE, GJTOOLBOX.SOLUTION.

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
                     'by gjToolbox.corePlan, which fills all of them.'], ...
                    strjoin(missing, ", "));
            end
            for f = required
                obj.(f) = fields.(f);
            end
        end

        function out = summary(obj)
            %SUMMARY The whole plan, as the report a user reads before a run.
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
            lines(end + 1) = sprintf("  peak memory      %.1f MB", ...
                mem.TotalBytes / 2 ^ 20);
            lines(end + 1) = sprintf("  output           %s", ...
                obj.OutputPolicy.Selection);

            text = strjoin(lines, newline);
            if nargout == 0
                fprintf("%s\n", text);
            else
                out = text;
            end
        end

        function [rows, columns] = stored(obj, nodes)
            %STORED Which rows of a history the output policy keeps (D-178).
            %   ONE RULE. gjToolbox.propagate, gjToolbox.altStormerCowell and
            %   gjToolbox.altIrkGauss each used to handle "final" in a copy of
            %   the same lines and nothing else, so "nodes" stored what "all"
            %   did. "final" keeps the LAST of NODES, not node N: a terminal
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

    methods (Static, Hidden)
        function [rows, columns] = storedBy(policy, nodes)
            %STOREDBY The rule behind stored(), for a policy with no Plan yet.
            %   gjToolbox.corePlanLayout prices the stored history before the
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
