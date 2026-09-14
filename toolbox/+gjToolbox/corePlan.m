classdef corePlan
%COREPLAN The planning layer: every decision before the first force evaluation.
%   Two PURE stages with the force model's prepare between them (handover
%   L5, decisions D-45..D-49), because the column layout needs the
%   materialised ParameterSpec, the ParameterSpec needs the grid, and the
%   grid needs only the span and the options:
%
%     arc  = gjToolbox.corePlan.grid(tspan, opts)     % stage 1: no model
%     dyn.prepare(arc.Context)                        % L3, once per run
%     plan = gjToolbox.corePlan.layout(dyn, arc, opts) % stage 2: no evaluation
%
%   gjToolbox.corePlan.all runs the three in order and is what
%   gjToolbox.propagate calls; gjToolbox.propagateBatch prepares once per
%   worker against a shared arc and calls the stages itself. Neither stage
%   evaluates the force model, and stage 2 refuses an unprepared source, so
%   "errors before any force evaluation" is a tested property, not a hope.
%
%   OFFSETS. Every offset a plan holds is an ARC offset: 0 at tspan(1),
%   carrying the sign of the direction. The grid handed to the model has
%   its epoch there, so the model's t is the same quantity (D-45). The
%   options' tspan, OutputTimes and Restarts are offsets from opts.Epoch and
%   are shifted by tspan(1) on the way in.
%
%   SYNTAX
%     arc  = gjToolbox.corePlan.grid(tspan, opts)
%     arc  = gjToolbox.corePlan.grid(tspan, opts, StateSize = n, Columns = c)
%     plan = gjToolbox.corePlan.layout(dyn, arc, opts)
%     plan = gjToolbox.corePlan.all(dyn, tspan, opts)
%     [seg, node, sigma, gn] = gjToolbox.corePlan.locate(arc, t)
%     c    = gjToolbox.corePlan.startupCost(order, mode)
%
%   PROPERTIES
%     (none: a class of static methods, D-45)
%
%   METHODS
%     All Static.
%     grid         Stage 1. INPUTS tspan double [1 x 2] offsets from
%                  opts.Epoch, s, increasing or decreasing; opts
%                  gjToolbox.Options. OPTIONS StateSize (default 3),
%                  Columns (trajectory columns the model will see, default
%                  1), ProbeState (for the adapter's gradient check, default
%                  []). OUTPUT arc struct: .Grids (cell, one gjToolbox.Grid
%                  per constant-step segment, all on the arc epoch with the
%                  segment's start as Origin, D-50), .Segments (table, see
%                  gjToolbox.Plan), .Epoch (datetime TAI of the arc start),
%                  .Span [0 tEnd], .Direction, .Tspan, .Context (the struct
%                  for prepare: the first segment's grid, the arc .Span, a
%                  .Segments table of Step/StartOffset/EndOffset, and a
%                  StencilSpan that covers the arc plus the centred
%                  startup's reach before it, D-47).
%     layout       Stage 2. INPUTS dyn gjToolbox.Dynamics, PREPARED; arc
%                  from grid; opts. OUTPUT plan gjToolbox.Plan.
%     all          INPUTS dyn, tspan, opts; the same options as grid, with
%                  StateSize defaulting to dyn.Source.StateSize (a bare
%                  function handle has none: the driver passes n). OUTPUT
%                  plan.
%     locate       INPUTS arc (or a plan), t double [any shape] arc
%                  offsets. OUTPUTS seg, node, sigma, gn [same shape]: the
%                  segment, the node index in that segment's grid, the
%                  fraction of the following step (0 on a node, to the grid
%                  tolerance) and the global node. A boundary node belongs
%                  to the segment it ENDS (D-47).
%     startupCost  INPUTS order, mode ("centred" | "onesided" | "seeded").
%                  OUTPUT force evaluations under the D-49 model: M +
%                  iterations (M - 1) with iterations 6 centred and 4
%                  one-sided (measured, section 5d), M for seeded.
%
%   ERRORS
%     gjToolbox:plan:stepTable          The step table ends before the arc
%                                       does.
%     gjToolbox:grid:incommensurate     A segment length is not a whole
%                                       number of its step (raised by
%                                       gjToolbox.Grid, before prepare).
%     gjToolbox:plan:sourceNotPrepared  layout on a dynamics whose source
%                                       was not prepared.
%     gjToolbox:plan:noGradient         Variational other than "none" on a
%                                       source without a gradient.
%     gjToolbox:plan:callbackSignature  Events is not @(t, r, v) or
%                                       OutputFcn not @(t, r, v, a).
%     gjToolbox:plan:restartOutside     An opts.Restarts offset is outside
%                                       the arc.
%     gjToolbox:plan:breakpointOffNode  A model breakpoint or a user
%                                       restart is not on a node of the
%                                       segment it falls in (never snapped).
%     gjToolbox:plan:windowOffNode      A parameter window edge inside the
%                                       arc is not on a node.
%     gjToolbox:plan:segmentTooShort    A stretch between boundaries has
%                                       fewer steps than its startup needs.
%     gjToolbox:plan:outputTimeOutside  An OutputTimes offset or an
%                                       OutputSelection node index is
%                                       outside the arc.
%     gjToolbox:plan:budget             The estimate exceeds MaxForceEvals;
%                                       the message carries the breakdown.
%
%   ALGORITHM
%     grid: the step table is cut at the arc end (a scalar step is one row
%     to Inf); segment i is gjToolbox.Grid(epoch, dir h_i, Span = length,
%     Origin = its start), one epoch for all; global nodes are cumulative
%     step counts. layout: candidate boundaries from the three
%     origins are located on the segment grids, refused off-node, dropped
%     at the arc ends, merged by global node with the strongest mode
%     (restart > interpolate > carry); stretches between them are checked
%     for the steps their startup needs (top for centred, order for
%     one-sided and restart, 1 otherwise); the column map comes from
%     gjToolbox.modelVariational on the prepared dynamics; the schedule
%     clips every windowed parameter to the arc and locates its edges in
%     traversal order; the output policy, the D-49 budget and the memory
%     figures follow from counts.
%
%   EXAMPLE
%     dyn = gjToolbox.Dynamics(gjToolbox.referenceJ2());
%     opts = gjToolbox.Options(Step = [60 3600; 30 Inf], Restarts = 5400, ...
%         Variational = "stm");
%     plan = gjToolbox.corePlan.all(dyn, [0 7200], opts);
%     plan.summary()
%     plan.Breakpoints            % 3600 s interpolate, 5400 s restart
%
%   See also GJTOOLBOX.PLAN, GJTOOLBOX.OPTIONS, GJTOOLBOX.GRID,
%   GJTOOLBOX.DYNAMICSSOURCE, GJTOOLBOX.CORERESEED.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-09-14 19:30 UTC by Claude Fable 5.1 (Anthropic).

    methods (Static)

        function arc = grid(tspan, opts, options)
            %GRID Stage 1: the segment grids and the context for prepare.
            arguments
                tspan (1, 2) double {gjToolbox.mustBeMonotonicTime}
                opts (1, 1) gjToolbox.Options
                options.StateSize (1, 1) double {mustBePositive, mustBeInteger} = 3
                options.Columns (1, 1) double {mustBePositive, mustBeInteger} = 1
                options.ProbeState = []
            end
            span = tspan(2) - tspan(1);
            dir = sign(span);
            L = abs(span);
            st = opts.Step;
            if isscalar(st)
                st = [st, Inf];
            end
            last = find(st(:, 2) >= L * (1 - 1e-12), 1);
            if isempty(last)
                error('gjToolbox:plan:stepTable', ...
                    ['The step table ends at %g s but the arc is %g s long; the ' ...
                     'last row''s end must reach the arc end (Inf means "to the ' ...
                     'end").'], st(end, 2), L);
            end
            ends = st(1:last, 2);
            ends(last) = L;
            starts = [0; ends(1:end - 1)];
            S = last;
            epoch0 = iArcEpoch(opts.Epoch, tspan(1));
            grids = cell(1, S);
            steps = zeros(S, 1);
            for i = 1:S
                h = dir * st(i, 1);
                len = dir * (ends(i) - starts(i));
                % one epoch for every segment; the axis starts at the
                % segment's origin (D-50), so the model's t is arc time
                grids{i} = gjToolbox.Grid(epoch0, h, Span = len, ...
                    Origin = dir * starts(i));
                steps(i) = grids{i}.N;
            end
            lastGlobal = cumsum(steps);
            firstGlobal = [0; lastGlobal(1:end - 1)];
            segments = table((1:S).', dir * st(1:S, 1), steps, dir * starts, ...
                dir * ends, firstGlobal, lastGlobal, 'VariableNames', ...
                {'Segment', 'Step', 'Steps', 'StartOffset', 'EndOffset', ...
                 'FirstGlobalNode', 'LastGlobalNode'});
            % the context: the first grid, the whole arc, the startup's reach
            C = gjToolbox.coeffTables(opts.Order);
            reach = 0;
            if opts.Startup == "centred"
                reach = C.half * abs(segments.Step(1));
            end
            % the arc end as the last grid holds it (its rounded N h, R1)
            lastSpan = grids{S}.span();
            arcSpan = [0, lastSpan(2)];
            stencil = sort([-dir * reach, lastSpan(2)]);
            ci = opts.CorrectorIters;
            if isstring(ci)
                ci = 1;
            end
            ctx = gjToolbox.DynamicsSource.context(grids{1}, StencilSpan = stencil, ...
                StateSize = options.StateSize, MaxColumns = options.Columns, ...
                WantGradient = opts.Variational ~= "none", ...
                WantParamPartials = opts.Variational == "stm+params", ...
                CorrectorIters = ci, OffNodeEvaluations = false, ...
                ProbeState = options.ProbeState);
            ctx.Span = arcSpan;
            ctx.Segments = segments(:, {'Step', 'StartOffset', 'EndOffset'});
            arc = struct('Grids', {grids}, 'Segments', segments, 'Epoch', epoch0, ...
                'Span', arcSpan, 'Direction', dir, 'Tspan', tspan, 'Context', ctx);
        end

        function plan = layout(dyn, arc, opts)
            %LAYOUT Stage 2: boundaries, columns, schedule, outputs, budget.
            arguments
                dyn (1, 1) gjToolbox.Dynamics
                arc (1, 1) struct
                opts (1, 1) gjToolbox.Options
            end
            if ~dyn.IsPrepared
                error('gjToolbox:plan:sourceNotPrepared', ...
                    ['Stage 2 needs the PREPARED dynamics: call ' ...
                     'dyn.prepare(arc.Context) between corePlan.grid and ' ...
                     'corePlan.layout (the lifecycle of gjToolbox.DynamicsSource).']);
            end
            if opts.Variational ~= "none" && ~dyn.HasGradient
                error('gjToolbox:plan:noGradient', ...
                    ['Variational = "%s" needs an analytic gradient and %s ' ...
                     'declares none (decision Q2: finite differences cap the ' ...
                     'STM at ~1e-8).'], opts.Variational, class(dyn.Source));
            end
            iCheckCallback(opts.Events, 3, 'Events', '@(t, r, v)');
            iCheckCallback(opts.OutputFcn, 4, 'OutputFcn', '@(t, r, v, a)');
            C = gjToolbox.coeffTables(opts.Order);
            order = opts.Order;
            M = C.M;
            top = C.nodes(end);
            seg = arc.Segments;
            dir = arc.Direction;
            L = abs(arc.Span(2));
            tol = 4 * eps * max(L, 1);
            t0 = arc.Tspan(1);
            totalNodes = seg.LastGlobalNode(end) + 1;

            % ---- candidate boundaries from the three origins (D-48) ----------
            bp = dyn.Breakpoints;
            kinds = dyn.BreakpointKinds;
            if isempty(kinds)
                kinds = repmat("discontinuity", size(bp));
            end
            nc = height(seg) - 1 + numel(bp) + numel(opts.Restarts);
            cOff = zeros(nc, 1); cOrigin = strings(nc, 1); cKind = strings(nc, 1);
            cMode = strings(nc, 1);
            c = 0;
            for i = 1:height(seg) - 1
                c = c + 1;
                cOff(c) = seg.EndOffset(i); cOrigin(c) = "segment";
                if seg.Step(i + 1) ~= seg.Step(i)
                    cMode(c) = "interpolate";
                else
                    cMode(c) = "carry";
                end
            end
            for j = 1:numel(bp)
                a = dir * bp(j);
                if a < -tol || a > L + tol
                    continue                        % outside the arc: nothing to do
                end
                c = c + 1;
                cOff(c) = bp(j); cOrigin(c) = "model"; cKind(c) = kinds(j);
                if kinds(j) == "marker"
                    cMode(c) = "carry";
                else
                    cMode(c) = "restart";
                end
            end
            for j = 1:numel(opts.Restarts)
                off = opts.Restarts(j) - t0;
                a = dir * off;
                if a < -tol || a > L + tol
                    error('gjToolbox:plan:restartOutside', ...
                        ['Restarts(%d) = %g s is outside the arc [%g, %g] s ' ...
                         '(offsets from Epoch).'], j, opts.Restarts(j), t0, ...
                        arc.Tspan(2));
                end
                c = c + 1;
                cOff(c) = off; cOrigin(c) = "user"; cMode(c) = "restart";
            end
            cOff = cOff(1:c); cOrigin = cOrigin(1:c); cKind = cKind(1:c);
            cMode = cMode(1:c);
            [cSeg, cNode, cSigma, cGlobal] = gjToolbox.corePlan.locate(arc, cOff);
            for j = 1:numel(cOff)
                if cSigma(j) ~= 0
                    error('gjToolbox:plan:breakpointOffNode', ...
                        ['The %s boundary at %g s is not on a node of segment %d ' ...
                         '(h = %g s): a prepared source returns node-aligned ' ...
                         'breakpoints, and a restart is never snapped.'], ...
                        cOrigin(j), cOff(j), cSeg(j), seg.Step(cSeg(j)));
                end
            end
            keep = cGlobal > 0 & cGlobal < totalNodes - 1;
            cOff = cOff(keep); cOrigin = cOrigin(keep); cKind = cKind(keep);
            cMode = cMode(keep); cSeg = cSeg(keep); cNode = cNode(keep);
            cGlobal = cGlobal(keep);
            [gn, ~, grp] = unique(cGlobal);
            B = numel(gn);
            bOff = zeros(B, 1); bSeg = zeros(B, 1); bNode = zeros(B, 1);
            bNext = zeros(B, 1); bOrigin = strings(B, 1); bKind = strings(B, 1);
            bMode = strings(B, 1); bHist = zeros(B, 1);
            rank = ["carry", "interpolate", "restart"];
            for b = 1:B
                rows = find(grp == b);
                s = cSeg(rows(1)); k = cNode(rows(1));
                bSeg(b) = s; bNode(b) = k;
                bOff(b) = arc.Grids{s}.offset(k);
                if k == seg.Steps(s) && s < height(seg)
                    bNext(b) = s + 1;
                else
                    bNext(b) = s;
                end
                origins = unique(cOrigin(rows), 'stable');
                bOrigin(b) = strjoin(sort(origins), "+");
                kk = cKind(rows); kk = unique(kk(kk ~= ""));
                bKind(b) = strjoin(kk, "+");
                [~, ri] = max(arrayfun(@(m) find(rank == m), cMode(rows)));
                bMode(b) = cMode(rows(ri));
                if bMode(b) == "interpolate"
                    hOld = abs(seg.Step(s)); hNew = abs(seg.Step(bNext(b)));
                    if hNew > hOld
                        bHist(b) = ceil(order * hNew / hOld) + M;
                    end
                end
            end
            breakpoints = table(bOff, gn, bSeg, bNode, bNext, bOrigin, bKind, bMode, ...
                bHist, 'VariableNames', {'Offset', 'GlobalNode', 'Segment', 'Node', ...
                'NextSegment', 'Origin', 'Kind', 'ReseedMode', 'HistoryNodes'});

            % ---- stretches between boundaries -------------------------------
            edges = [0; gn; totalNodes - 1];
            Q = numel(edges) - 1;
            sStart = strings(Q, 1); sSeg = zeros(Q, 1); sFrom = zeros(Q, 1);
            sTo = zeros(Q, 1); sSteps = zeros(Q, 1);
            for q = 1:Q
                from = edges(q); to = edges(q + 1);
                s = find(seg.FirstGlobalNode <= from & seg.LastGlobalNode >= to, 1);
                sSeg(q) = s;
                sFrom(q) = from - seg.FirstGlobalNode(s);
                sTo(q) = to - seg.FirstGlobalNode(s);
                sSteps(q) = to - from;
                if q == 1
                    sStart(q) = opts.Startup;
                else
                    sStart(q) = bMode(q - 1);
                end
                switch sStart(q)
                    case "centred"
                        need = top;
                    case {"onesided", "seeded", "restart"}
                        need = order;
                    otherwise
                        need = 1;
                end
                if sSteps(q) < need
                    error('gjToolbox:plan:segmentTooShort', ...
                        ['Stretch %d (segment %d, nodes %d..%d) has %d step(s) but ' ...
                         'its "%s" start needs %d: move the boundary, shorten the ' ...
                         'step or lower the order.'], q, s, sFrom(q), sTo(q), ...
                        sSteps(q), sStart(q), need);
                end
            end
            stretches = table((1:Q).', sStart, sSeg, sFrom, sTo, sSteps, ...
                'VariableNames', {'Stretch', 'StartMode', 'Segment', 'FromNode', ...
                'ToNode', 'Steps'});

            % ---- columns and the activation schedule -------------------------
            [~, map] = gjToolbox.modelVariational(dyn, opts.Variational);
            spec = dyn.ParameterSpec;
            if isempty(spec)
                spec = gjToolbox.DynamicsSource.parameterSpec(zeros(1, 0), ...
                    zeros(1, 0), "none");
            end
            windowed = find(~gjToolbox.DynamicsSource.isGlobal(spec));
            W = numel(windowed);
            pIdx = zeros(W, 1); openOff = zeros(W, 1); closeOff = zeros(W, 1);
            openSeg = zeros(W, 1); openNode = zeros(W, 1); closeSeg = zeros(W, 1);
            closeNode = zeros(W, 1); slot = zeros(W, 1);
            clipO = false(W, 1); clipC = false(W, 1);
            for w = 1:W
                j = windowed(w);
                pIdx(w) = j;
                if dir > 0
                    o = spec.ActiveFrom(j); c = spec.ActiveTo(j);
                else
                    o = spec.ActiveTo(j); c = spec.ActiveFrom(j);
                end
                % in traversal coordinates a = dir * t the arc is [0, L]
                clipO(w) = dir * o < -tol;
                clipC(w) = dir * c > L + tol;
                o = dir * min(max(dir * o, 0), L);
                c = dir * min(max(dir * c, 0), L);
                openOff(w) = o; closeOff(w) = c;
                [openSeg(w), openNode(w), sg] = gjToolbox.corePlan.locate(arc, o);
                iCheckWindow(sg, j, o, 'opens');
                [closeSeg(w), closeNode(w), sg] = gjToolbox.corePlan.locate(arc, c);
                iCheckWindow(sg, j, c, 'closes');
                earlier = windowed(windowed < j);
                slot(w) = 1 + nnz(iActiveInTraversal(spec, earlier, o, dir));
            end
            schedule = table(pIdx, openOff, closeOff, openSeg, openNode, closeSeg, ...
                closeNode, slot, clipO, clipC, 'VariableNames', ...
                {'Parameter', 'OpenOffset', 'CloseOffset', 'OpenSegment', ...
                 'OpenNode', 'CloseSegment', 'CloseNode', 'SlotAtOpen', ...
                 'ClippedOpen', 'ClippedClose'});
            schedule = sortrows(schedule, {'OpenOffset', 'Parameter'}, ...
                {iSortDir(dir), 'ascend'});
            parameters = struct('declared', spec.Count, 'windowed', W, ...
                'global', spec.Count - W, 'carried', map.pMax, 'Id', spec.Id);

            % ---- output policy ------------------------------------------------
            sel = opts.OutputSelection;
            storeEvery = false; fullState = true; globalNodes = zeros(1, 0);
            if isstring(sel)
                switch sel
                    case "all"
                        storeEvery = true; stored = totalNodes;
                    case "nodes"
                        storeEvery = true; fullState = false; stored = totalNodes;
                    otherwise                                       % "final"
                        stored = 1; globalNodes = totalNodes - 1;
                end
            else
                globalNodes = unique(sel(:)).';
                if any(globalNodes > totalNodes - 1)
                    error('gjToolbox:plan:outputTimeOutside', ...
                        ['OutputSelection names node %d but the arc has nodes ' ...
                         '0..%d.'], max(globalNodes), totalNodes - 1);
                end
                stored = numel(globalNodes);
            end
            tq = opts.OutputTimes - t0;
            a = dir * tq;
            if any(a < -tol | a > L + tol)
                bad = find(a < -tol | a > L + tol, 1);
                error('gjToolbox:plan:outputTimeOutside', ...
                    'OutputTimes(%d) = %g s is outside the arc [%g, %g] s.', bad, ...
                    opts.OutputTimes(bad), t0, arc.Tspan(2));
            end
            [qSeg, qNode, qSigma] = gjToolbox.corePlan.locate(arc, tq);
            outputTimes = table(tq(:), qSeg(:), qNode(:), qSigma(:), ...
                'VariableNames', ...
                {'Offset', 'Segment', 'Node', 'Sigma'});
            policy = struct('Selection', sel, 'StoreEveryNode', storeEvery, ...
                'FullState', fullState, 'StoredNodes', stored, ...
                'GlobalNodes', globalNodes, 'OutputTimes', outputTimes, ...
                'HasOutputFcn', ~isempty(opts.OutputFcn), ...
                'HasEvents', ~isempty(opts.Events));

            % ---- budget (D-49) and memory -----------------------------------
            ci = opts.CorrectorIters;
            if isstring(ci)
                ci = 1;
            end
            startup = gjToolbox.corePlan.startupCost(order, opts.Startup);
            reseed = 0;
            for q = 2:Q
                switch sStart(q)
                    case "restart"
                        reseed = reseed + gjToolbox.corePlan.startupCost(order, ...
                            "onesided");
                    case "interpolate"
                        reseed = reseed + M;
                end
            end
            steps = sum(sSteps);
            budget = struct('startup', startup, 'predictor', steps, ...
                'corrector', ci * steps, 'reseed', reseed, 'event', 0);
            budget.total = budget.startup + budget.predictor + budget.corrector ...
                + budget.reseed + budget.event;
            budget.totalMax = budget.total + (opts.MaxCorrectorIters - ci) * steps;
            budget.MaxForceEvals = opts.MaxForceEvals;
            budget.assumptions = sprintf(['D-49: startup M + iterations (M - 1), ' ...
                '6 centred / 4 one-sided iterations; corrector %d pass(es) per ' ...
                'step%s; totalMax with MaxCorrectorIters = %d passes; planned ' ...
                'boundaries only; one evaluation per call.'], ci, ...
                iAutoNote(opts.CorrectorIters), opts.MaxCorrectorIters);
            if budget.total > opts.MaxForceEvals
                error('gjToolbox:plan:budget', ...
                    ['The plan needs about %d force evaluations against ' ...
                     'MaxForceEvals = %g: startup %d, predictor %d, corrector %d, ' ...
                     'reseed %d.'], budget.total, opts.MaxForceEvals, ...
                    budget.startup, budget.predictor, budget.corrector, budget.reseed);
            end
            n = dyn.StateSize;
            cols = map.m;
            if ~fullState
                cols = 1;
            end
            memory = struct('nodesBytes', 24 * n * cols * stored, ...
                'closedBucketBytes', 8 * W * (2 * n + 4 * n^2), ...
                'outputTimesBytes', 24 * n * height(outputTimes));
            memory.totalBytes = memory.nodesBytes + memory.closedBucketBytes ...
                + memory.outputTimesBytes;

            plan = gjToolbox.Plan(struct('Epoch', arc.Epoch, 'Span', arc.Span, ...
                'Direction', dir, 'Order', order, 'Grids', {arc.Grids}, ...
                'Segments', seg, 'Breakpoints', breakpoints, 'Stretches', stretches, ...
                'ColumnMap', map, 'ActivationSchedule', schedule, ...
                'Parameters', parameters, 'OutputPolicy', policy, ...
                'BudgetEstimate', budget, 'MemoryEstimate', memory, ...
                'Options', opts, 'Context', arc.Context));
        end

        function plan = all(dyn, tspan, opts, options)
            %ALL The three steps in order: what gjToolbox.propagate calls.
            arguments
                dyn (1, 1) gjToolbox.Dynamics
                tspan (1, 2) double
                opts (1, 1) gjToolbox.Options
                options.Columns (1, 1) double {mustBePositive, mustBeInteger} = 1
                options.ProbeState = []
                options.StateSize double = []
            end
            n = options.StateSize;
            if isempty(n)
                n = dyn.Source.StateSize;       % [] for a bare handle: pass it
            end
            arc = gjToolbox.corePlan.grid(tspan, opts, StateSize = n, ...
                Columns = options.Columns, ProbeState = options.ProbeState);
            dyn.prepare(arc.Context);
            plan = gjToolbox.corePlan.layout(dyn, arc, opts);
        end

        function [seg, node, sigma, gn] = locate(arc, t)
            %LOCATE Segment, node, fraction and global node of arc offsets.
            arguments
                arc (1, 1)
                t double
            end
            segments = arc.Segments;
            grids = arc.Grids;
            dir = sign(segments.Step(1));
            a = dir * t;
            starts = dir * segments.StartOffset;
            seg = zeros(size(t)); node = zeros(size(t)); sigma = zeros(size(t));
            gn = zeros(size(t));
            for i = 1:numel(t)
                s = find(starts <= a(i) + 4 * eps * max(1, abs(a(i))), 1, 'last');
                if isempty(s)
                    s = 1;
                end
                k = grids{s}.indexOf(t(i));
                kn = floor(k);
                if kn >= segments.Steps(s)
                    kn = segments.Steps(s);
                end
                if k == 0 && s > 1                  % a boundary NODE belongs to
                    s = s - 1;                      % the segment it ends
                    kn = segments.Steps(s);
                    k = kn;
                end
                seg(i) = s; node(i) = kn; sigma(i) = k - kn;
                gn(i) = segments.FirstGlobalNode(s) + kn;
            end
        end

        function c = startupCost(order, mode)
            %STARTUPCOST The D-49 model of a startup's force evaluations.
            arguments
                order (1, 1) double {gjToolbox.mustBeOrder}
                mode (1, 1) string
            end
            M = order + 1;
            switch mode
                case "centred"
                    c = M + 6 * (M - 1);
                case "onesided"
                    c = M + 4 * (M - 1);
                otherwise                                       % "seeded"
                    c = M;
            end
        end

    end
end

% =========================================================================
function e = iArcEpoch(epoch, tStart)
%IARCEPOCH The arc's TAI epoch: the options' epoch shifted by tspan(1).
g = gjToolbox.Grid(epoch, 1, 1);                 % one parser for the three forms
e = g.Epoch + seconds(tStart);
end

% -------------------------------------------------------------------------
function iCheckCallback(f, nIn, name, form)
%ICHECKCALLBACK Refuse a callback with the wrong arity.
if isempty(f)
    return
end
na = nargin(f);
if na >= 0 && na ~= nIn
    error('gjToolbox:plan:callbackSignature', ...
        '%s must be %s and takes %d input(s); the handle given takes %d.', name, ...
            form, ...
        nIn, na);
end
end

% -------------------------------------------------------------------------
function iCheckWindow(sigma, j, t, verb)
%ICHECKWINDOW A window edge inside the arc must sit on a node.
if sigma ~= 0
    error('gjToolbox:plan:windowOffNode', ...
        ['Parameter %d %s at %g s, which is not a node: a source materialises ' ...
         'its windows against the grid it is given, and the schedule is never ' ...
         'snapped.'], j, verb, t);
end
end

% -------------------------------------------------------------------------
function tf = iActiveInTraversal(spec, idx, t, dir)
%IACTIVEINTRAVERSAL Which of idx are open at t, half-open in traversal order.
if dir > 0
    tf = spec.ActiveFrom(idx) <= t & t < spec.ActiveTo(idx);
else
    tf = spec.ActiveFrom(idx) < t & t <= spec.ActiveTo(idx);
end
end

% -------------------------------------------------------------------------
function s = iSortDir(dir)
if dir > 0
    s = 'ascend';
else
    s = 'descend';
end
end

% -------------------------------------------------------------------------
function s = iAutoNote(ci)
if isstring(ci)
    s = [' ("auto" estimated as 1 pass, which holds where the predictor''s local ' ...
         'error is below CorrectorTol |r|: h <= ~10 s at LEO, order 8)'];
else
    s = '';
end
end
