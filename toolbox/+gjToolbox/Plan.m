classdef Plan
%PLAN Everything decided before the first force evaluation, as an immutable record.
%   Built by gjToolbox.corePlan and stored by gjToolbox.Solution, so every
%   result carries a complete, inspectable account of how it was produced
%   (handover L5, decisions D-45..D-49). A Plan cannot be edited; re-plan
%   instead. Every offset below is an ARC offset: 0 at the arc start, the
%   sign of the direction of integration (D-45).
%
%   SYNTAX
%     plan = gjToolbox.corePlan.all(dyn, tspan, opts)
%     plan.summary()
%     txt = plan.summary()
%
%   PROPERTIES
%     All read-only.
%     Epoch               datetime  [1 x 1]  TAI, unzoned: the arc start
%                                            (node 0 of Grids{1}).
%     Span                double    [1 x 2]  [0, tEnd] arc offsets, s.
%     Direction           double    [1 x 1]  +1 forward, -1 backward.
%     Order               double    [1 x 1]  From the options.
%     Grids               cell      [1 x S]  One gjToolbox.Grid per
%                                            constant-step segment, all on
%                                            the arc epoch with the
%                                            segment's start as Origin
%                                            (D-50), no breakpoints of their
%                                            own (D-47: Breakpoints below is
%                                            the one list).
%     Segments            table     [S x 7]  Segment, Step (signed h, s),
%                                            Steps, StartOffset, EndOffset,
%                                            FirstGlobalNode, LastGlobalNode.
%                                            Global nodes count every
%                                            boundary node once, with the
%                                            segment it ends.
%     Breakpoints         table     [B x 9]  Offset, GlobalNode, Segment
%                                            (the one that arrives there),
%                                            Node (in that segment's grid),
%                                            NextSegment, Origin ("segment"
%                                            | "model" | "user", joined
%                                            with "+" when coincident),
%                                            Kind (the model's, "" else),
%                                            ReseedMode ("carry" |
%                                            "interpolate" | "restart"),
%                                            HistoryNodes (old nodes a
%                                            coarsening interpolate needs,
%                                            0 otherwise). Sorted along the
%                                            arc.
%     Stretches           table     [B+1 x 6] Every run between boundaries:
%                                            Stretch, StartMode (the first
%                                            is the options' Startup, the
%                                            rest the boundary's ReseedMode),
%                                            Segment, FromNode, ToNode
%                                            (grid indices in that segment),
%                                            Steps.
%     ColumnMap           struct    [1 x 1]  gjToolbox.modelVariational's
%                                            map: .n .m .mode .trajectory
%                                            .stmPosition .stmVelocity
%                                            .params .pMax.
%     ActivationSchedule  table     [W x 10] One row per WINDOWED parameter:
%                                            Parameter (spec index),
%                                            OpenOffset, CloseOffset (clipped
%                                            to the arc), OpenSegment,
%                                            OpenNode, CloseSegment,
%                                            CloseNode (where the closed
%                                            column and the boundary Phi are
%                                            stored), SlotAtOpen (1 + the
%                                            earlier-spec parameters active
%                                            at the opening instant, the
%                                            gjToolbox.VariationalSource
%                                            convention), ClippedOpen,
%                                            ClippedClose (logical).
%     Parameters          struct    [1 x 1]  .declared, .windowed, .global,
%                                            .carried (= ColumnMap.pMax),
%                                            .Id (the spec's).
%     OutputPolicy        struct    [1 x 1]  .Selection (the option),
%                                            .StoreEveryNode, .FullState,
%                                            .StoredNodes (count),
%                                            .GlobalNodes (the stored
%                                            indices, [] for every node),
%                                            .OutputTimes table (Offset,
%                                            Segment, Node, Sigma),
%                                            .HasOutputFcn, .HasEvents.
%     BudgetEstimate      struct    [1 x 1]  .startup .predictor .corrector
%                                            .reseed .event .total, force
%                                            evaluations by phase under the
%                                            D-49 model; .MaxForceEvals;
%                                            .assumptions (string).
%     MemoryEstimate      struct    [1 x 1]  .nodesBytes .closedBucketBytes
%                                            .outputTimesBytes .totalBytes.
%     Options             gjToolbox.Options [1 x 1]  The options planned.
%     Context             struct    [1 x 1]  The context handed to prepare.
%
%   METHODS
%     Plan      Constructor. INPUT s, a struct with one field per property
%               (gjToolbox.corePlan builds it). Not for direct use.
%     summary   Print (no output) or return (one output, string) the plan
%               as a readable report: nodes, steps, order, boundaries by
%               origin and mode, columns carried against parameters
%               declared, the force-evaluation and memory estimates. The
%               call to make before a 30-day run.
%
%   ERRORS
%     gjToolbox:plan:fields   The constructor struct lacks a property or
%                             carries an unknown one.
%
%   ALGORITHM
%     None: a record. summary formats what is stored.
%
%   EXAMPLE
%     dyn = gjToolbox.Dynamics(gjToolbox.referenceTwoBody());
%     opts = gjToolbox.Options(Step = 60);
%     plan = gjToolbox.corePlan.all(dyn, [0 86400], opts);
%     plan.summary()
%
%   See also GJTOOLBOX.COREPLAN, GJTOOLBOX.OPTIONS, GJTOOLBOX.GRID.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-09-14 19:30 UTC by Claude Fable 5.1 (Anthropic).

    properties (SetAccess = immutable)
        Epoch
        Span
        Direction
        Order
        Grids
        Segments
        Breakpoints
        Stretches
        ColumnMap
        ActivationSchedule
        Parameters
        OutputPolicy
        BudgetEstimate
        MemoryEstimate
        Options
        Context
    end

    methods
        function obj = Plan(s)
            %PLAN Freeze the planner's record.
            arguments
                s (1, 1) struct
            end
            names = properties('gjToolbox.Plan');
            have = fieldnames(s);
            missing = setdiff(names, have);
            extra = setdiff(have, names);
            if ~isempty(missing) || ~isempty(extra)
                error('gjToolbox:plan:fields', ...
                    'The plan struct is missing [%s] and carries unknown [%s].', ...
                    strjoin(missing, ', '), strjoin(extra, ', '));
            end
            for i = 1:numel(names)
                obj.(names{i}) = s.(names{i});
            end
        end

        function txt = summary(obj)
            %SUMMARY The plan as a readable report.
            sg = obj.Segments; bp = obj.Breakpoints; p = obj.Parameters;
            o = obj.OutputPolicy; b = obj.BudgetEstimate; mem = obj.MemoryEstimate;
            S = height(sg); B = height(bp);
            nodes = sg.LastGlobalNode(end) + 1;
            L = strings(9 + S + B, 1);
            L(1) = sprintf('gjToolbox.Plan: order %d, %d node(s) over %g s, %s', ...
                obj.Order, nodes, abs(obj.Span(2)), iDir(obj.Direction));
            L(2) = sprintf('  epoch (TAI)   : %s', ...
                string(obj.Epoch, 'yyyy-MM-dd HH:mm:ss.SSS'));
            L(3) = sprintf('  segments      : %d', S);
            for i = 1:S
                L(3 + i) = sprintf('    %d: h = %g s, %d step(s), [%g, %g] s', i, ...
                    sg.Step(i), sg.Steps(i), sg.StartOffset(i), sg.EndOffset(i));
            end
            L(4 + S) = sprintf('  boundaries    : %d (%s)', B, iCount(bp));
            for k = 1:B
                L(4 + S + k) = sprintf('    at %g s: %s -> %s%s', bp.Offset(k), ...
                    bp.Origin(k), bp.ReseedMode(k), iHistory(bp.HistoryNodes(k)));
            end
            r = 5 + S + B;
            L(r) = sprintf('  first startup : %s', obj.Stretches.StartMode(1));
            f = '  columns       : %d carried (%s) for %d parameter(s) declared, ';
            L(r + 1) = sprintf([f '%d windowed, %d global'], obj.ColumnMap.m, ...
                obj.ColumnMap.mode, p.declared, p.windowed, p.global);
            f = '  output        : %s, %d node(s) stored (%s), %d output time(s), ';
            L(r + 2) = sprintf([f 'OutputFcn %s, Events %s'], iSel(o.Selection), ...
                o.StoredNodes, iState(o.FullState), height(o.OutputTimes), ...
                iYes(o.HasOutputFcn), iYes(o.HasEvents));
            f = ['  force evals   : %d predicted (startup %d, predictor %d, ' ...
                 'corrector %d, reseed %d, event %d), limit %g'];
            L(r + 3) = sprintf(f, b.total, b.startup, b.predictor, b.corrector, ...
                b.reseed, b.event, b.MaxForceEvals);
            f = ['  memory        : %s peak (%s nodes, %s closed buckets, ' ...
                 '%s output times)'];
            L(r + 4) = sprintf(f, iBytes(mem.totalBytes), iBytes(mem.nodesBytes), ...
                iBytes(mem.closedBucketBytes), iBytes(mem.outputTimesBytes));
            out = strjoin(L, newline);
            if nargout == 0
                fprintf('%s\n', out);
            else
                txt = out;
            end
        end
    end
end

% =========================================================================
function s = iDir(d)
if d > 0
    s = 'forward';
else
    s = 'backward';
end
end

function s = iCount(bp)
%ICOUNT "k restart, k interpolate, k carry".
modes = ["restart", "interpolate", "carry"];
parts = strings(1, 0);
for m = modes
    k = nnz(bp.ReseedMode == m);
    if k > 0
        parts(end + 1) = sprintf('%d %s', k, m);                          %#ok<AGROW>
    end
end
if isempty(parts)
    s = 'none';
else
    s = strjoin(parts, ', ');
end
end

function s = iHistory(k)
if k > 0
    s = sprintf(', keeps %d old node(s)', k);
else
    s = '';
end
end

function s = iSel(sel)
if isstring(sel)
    s = char(sel);
else
    s = sprintf('%d listed node(s)', numel(sel));
end
end

function s = iState(full)
if full
    s = 'full state';
else
    s = 'trajectory column';
end
end

function s = iYes(tf)
if tf
    s = 'yes';
else
    s = 'no';
end
end

function s = iBytes(b)
if b < 1024
    s = sprintf('%d B', round(b));
elseif b < 1024^2
    s = sprintf('%.1f kB', b / 1024);
elseif b < 1024^3
    s = sprintf('%.1f MB', b / 1024^2);
else
    s = sprintf('%.2f GB', b / 1024^3);
end
end
