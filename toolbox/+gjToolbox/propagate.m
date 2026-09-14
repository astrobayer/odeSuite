function sol = propagate(dyn, tspan, r0, v0, stepOrOpts, options)
%PROPAGATE Integrate an orbit: the single point of access of the toolbox.
%   Everything else is something this function calls or something it
%   returns (handover L6.3). Its five responsibilities: normalise the
%   inputs, plan (gjToolbox.corePlan, which builds the grid, prepares the
%   force model and decides every boundary, column and output question
%   before the first force evaluation), assemble the initial state matrix,
%   EXECUTE the plan stretch by stretch with the L4 kernels, and return a
%   gjToolbox.Solution that carries the plan it was built from. No
%   coefficient arithmetic, no summation recurrence, no interpolation
%   formula and no force evaluation of its own live here.
%
%   TIME. tspan, and the options' OutputTimes and Restarts, are offsets in
%   SI seconds from opts.Epoch, a TAI instant (project decision Q5: the
%   toolbox never applies a leap second). Every time in the Solution is an
%   ARC offset, 0 at tspan(1), with sol.Epoch the TAI instant of 0 (D-51).
%
%   SYNTAX
%     sol = gjToolbox.propagate(dyn, tspan, r0, v0, h)
%     sol = gjToolbox.propagate(dyn, tspan, r0, v0, opts)
%     sol = gjToolbox.propagate(accelFcn, tspan, r0, v0, ...)
%     sol = gjToolbox.propagate(..., InitialState = sums)
%
%   INPUTS
%     dyn         gjToolbox.Dynamics | function_handle  The force model; a
%                 bare @(t, r, v) handle is wrapped in gjToolbox.Dynamics.
%     tspan       double  [1 x 2]  [t0 tEnd] offsets from opts.Epoch, s;
%                 decreasing for a backward arc.
%     r0, v0      double  [n x c]  Initial position, m, and velocity, m/s,
%                 as columns; c > 1 propagates c ensemble members at once
%                 (rule R4) and needs Variational = "none".
%     h           double  [1 x 1]  A step in s, i.e. gjToolbox.Options(Step
%                 = h) with every other default; OR
%     opts        gjToolbox.Options [1 x 1]  The full option set.
%
%   OPTIONS
%     InitialState  struct  [1 x 1]  A kernel state (gjToolbox.Solution.Sums)
%                   to continue from EXACTLY: the first stretch carries its
%                   ring buffer and sums instead of starting up (D-54).
%                   Needs the same order and step. Default []: start up.
%
%   OUTPUTS
%     sol  gjToolbox.Solution  [1 x 1]  The immutable result: history,
%          samples, events, sensitivities, the final sums, diagnostics and
%          the plan.
%
%   ERRORS
%     gjToolbox:propagate:dynamics      dyn is neither a Dynamics nor a
%                                       function handle.
%     gjToolbox:propagate:stepRequired  No step and no options were given
%                                       (Step has no default, D-46).
%     gjToolbox:propagate:options       The fifth argument is neither a
%                                       scalar step nor a gjToolbox.Options.
%     gjToolbox:propagate:state         r0 and v0 are not [n x c] of the
%                                       same size, or empty.
%     gjToolbox:propagate:columns       Ensemble columns with Variational
%                                       other than "none".
%     gjToolbox:propagate:seed          Startup = "seeded" without an
%                                       InitialState.
%     gjToolbox:propagate:continuation  InitialState has another order,
%                                       step or column count than the run.
%     (the planner's, before any evaluation: gjToolbox:plan:*,
%     gjToolbox:grid:incommensurate; the kernels' during it:
%     gjToolbox:startup:*, gjToolbox:step:*, gjToolbox:events:*)
%   Warnings:
%     gjToolbox:propagate:restartNearEnd  needsRestart fired fewer than
%                                         order steps before a stretch end,
%                                         where a one-sided restart cannot
%                                         fit; the table is kept.
%     Every warning a kernel issues (gjToolbox:step:weakContraction, ...)
%     is issued AND recorded in sol.Diagnostics.warnings.
%
%   ALGORITHM
%     The plan's stretches in order. The first is started as the options
%     say (or carried from InitialState); every later one is entered
%     through gjToolbox.coreReseed with the boundary's mode. Within a
%     stretch the step loop runs to the next STOP: an activation node of
%     the sensitivity schedule (closes applied before opens through
%     gjToolbox.coreColumns, the closing column and the boundary Phi
%     stored), a node an output time needs (served from the kernel state's
%     own interpolant, so a run under OutputSelection = "final" still
%     samples), the node before a coarsening reseed (its history is kept
%     for the interpolant), or the stretch end. With Events or an OutputFcn
%     the loop steps node by node (D-52). A needsRestart from the source
%     rectifies through the source when it can, swaps it in and reseeds
%     one-sided at that node. A terminal event truncates the history at the
%     event and ends the run; the sums are then not a continuation.
%
%   LIMITATIONS
%     Events are searched from the first stepped node on: the nodes a
%     startup produces at once (top of them for centred, order for
%     one-sided) are not searched. OutputTimes at the very first node are
%     the initial state itself; those inside a startup stencil are served
%     once M = order + 1 nodes exist, so an arc shorter than that leaves
%     them NaN.
%
%   EXAMPLE
%     dyn = gjToolbox.Dynamics(gjToolbox.referenceTwoBody());
%     sol = gjToolbox.propagate(dyn, [0 86400], [7e6; 0; 0], [0; 6.5e3; 3.8e3], 60);
%     sol.report()
%     [r, v] = sol.eval(43200);
%
%   See also GJTOOLBOX.SOLUTION, GJTOOLBOX.OPTIONS, GJTOOLBOX.COREPLAN,
%   GJTOOLBOX.DYNAMICS, GJTOOLBOX.SELECTSTEP.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-09-14 22:00 UTC by Claude Fable 5.1 (Anthropic).

arguments
    dyn
    tspan (1, 2) double {gjToolbox.mustBeMonotonicTime}
    r0 double {mustBeFinite}
    v0 double {mustBeFinite}
    stepOrOpts = []
    options.InitialState = []
end
tWall = tic;

% ---- 1. normalise ----------------------------------------------------------
if isa(dyn, 'function_handle')
    dyn = gjToolbox.Dynamics(dyn);
elseif ~isa(dyn, 'gjToolbox.Dynamics')
    error('gjToolbox:propagate:dynamics', ...
        'dyn must be a gjToolbox.Dynamics or a function handle; got %s.', ...
        gjToolbox.valueSummary(dyn));
end
if isempty(stepOrOpts)
    error('gjToolbox:propagate:stepRequired', ...
        ['Give a step h or a gjToolbox.Options: Step has no default (D-46), a ' ...
         'step is a claim about the problem.']);
elseif isa(stepOrOpts, 'gjToolbox.Options')
    opts = stepOrOpts;
elseif isnumeric(stepOrOpts) && isscalar(stepOrOpts)
    opts = gjToolbox.Options(Step = stepOrOpts);
else
    error('gjToolbox:propagate:options', ...
        'The fifth argument must be a scalar step or a gjToolbox.Options; got %s.', ...
        gjToolbox.valueSummary(stepOrOpts));
end
if isempty(r0) || ~ismatrix(r0) || ~isequal(size(r0), size(v0))
    error('gjToolbox:propagate:state', ...
        'r0 and v0 must be [n x c] of the same size; got %s and %s.', ...
        gjToolbox.valueSummary(r0), gjToolbox.valueSummary(v0));
end
[n, c] = size(r0);
if c > 1 && opts.Variational ~= "none"
    error('gjToolbox:propagate:columns', ...
        ['%d ensemble columns cannot be combined with Variational = "%s": the ' ...
         'variational columns belong to one trajectory.'], c, opts.Variational);
end
init = options.InitialState;
if opts.Startup == "seeded" && isempty(init)
    error('gjToolbox:propagate:seed', ...
        'Startup = "seeded" needs an InitialState (gjToolbox.Solution.restart).');
end

% ---- 2. plan (prepares the model), 3. columns ------------------------------
plan = gjToolbox.corePlan.all(dyn, tspan, opts, Columns = c, StateSize = n, ...
    ProbeState = struct('t', 0, 'r', r0(:, 1), 'v', v0(:, 1)));
cleanup = onCleanup(@() dyn.release());                               %#ok<NASGU>
[vdyn, map] = gjToolbox.modelVariational(dyn, opts.Variational);
if map.mode ~= "none"
    ctx = plan.Context;
    ctx.MaxColumns = map.m;
    ctx.ProbeState = [];                % the inner model was checked at plan
    vdyn.prepare(ctx);
    [R0, V0] = gjToolbox.VariationalSource.initialColumns(map, r0, v0);
else
    R0 = r0; V0 = v0;
end
m = size(R0, 2);
C = gjToolbox.coeffTables(opts.Order);
budget = dyn.Budget;
spec = dyn.ParameterSpec;

% ---- 4. execute --------------------------------------------------------------
run = iExecute(vdyn, plan, C, R0, V0, init, opts, map, spec, budget, n, m);

% ---- 5. assemble -------------------------------------------------------------
diag = run.diag;
diag.forceEvals = budget.byPhase;
diag.forceEvals.total = budget.total;
diag.wallTime = toc(tWall);
snapshot = struct('SourceClass', string(class(dyn.Source)), 'Source', dyn.Source, ...
    'Binding', dyn.Binding, 'HasGradient', dyn.HasGradient, ...
    'ForceEvals', budget.Counts);
coeff = struct('order', opts.Order, 'M', C.M, 'source', "gjToolbox.coeffTables", ...
    'version', gjToolbox.versionInfo());
sol = gjToolbox.Solution(struct('Epoch', plan.Epoch, 'Direction', plan.Direction, ...
    'Plans', {{plan}}, 'PlanOffsets', 0, 'Nodes', run.nodes(:), 'T', run.T, ...
    'R', run.R, 'V', run.V, 'A', run.A, 'Y', run.Y, 'Columns', map, ...
    'ParameterSpec', spec, 'Samples', run.samples, 'Events', run.evts, ...
    'Sensitivities', run.sens, 'Sums', run.sums, 'Terminated', run.terminated, ...
    'Coefficients', coeff, 'Options', opts, 'Dynamics', snapshot, ...
    'Diagnostics', diag));
end

% =========================================================================
function run = iExecute(vdyn, plan, C, R0, V0, init, opts, map, spec, budget, n, m)
%IEXECUTE The stretch loop: startup or reseed, step to every stop, collect.
st = plan.Stretches; bps = plan.Breakpoints; seg = plan.Segments;
sched = plan.ActivationSchedule; policy = plan.OutputPolicy;
dir = plan.Direction; order = opts.Order;
stepwise = policy.HasEvents || policy.HasOutputFcn;
lastGlobal = seg.LastGlobalNode(end);
% activation nodes (global); opens at the arc start need no surgery
if map.pMax > 0
    closeG = seg.FirstGlobalNode(sched.CloseSegment) + sched.CloseNode;
    openG = seg.FirstGlobalNode(sched.OpenSegment) + sched.OpenNode;
else                                            % no sensitivity columns carried
    closeG = zeros(0, 1); openG = zeros(0, 1);
end
actNodes = unique([closeG; openG(openG > 0)]).';
% output samples: the node to stop at and the sigma to ask the state for
q = policy.OutputTimes;
qG = seg.FirstGlobalNode(q.Segment) + q.Node;
qStop = qG + (q.Sigma > 0);
qSigma = q.Sigma; qSigma(q.Sigma == 0 & qG > 0) = 1;
qDone = false(height(q), 1);
qs = struct('q', q, 'G', qG, 'Stop', qStop, 'Sigma', qSigma);
samples = struct('T', q.Offset, 'R', NaN(height(q), n), 'V', NaN(height(q), n), ...
    'A', NaN(height(q), n));
atStart = find(qG == 0 & q.Sigma == 0).';       % served after the startup
% storage
storeMode = "all";
if ~policy.StoreEveryNode && isempty(policy.GlobalNodes) && ~policy.FullState
    storeMode = "none";
end
full = policy.FullState;
chunks = {};                                    % {globalNodes, R, V, A} per call
rec = struct('N', zeros(1, 0), 'R', zeros(n, m, 0), 'V', zeros(n, m, 0), ...
    'A', zeros(n, m, 0));                       % the rolling recent history
keepRecent = 2 * C.M + order + max([bps.HistoryNodes; 0]);
% diagnostics
lteP = {}; theta = {}; steps = 0; warns = strings(0, 1);
restarts = table(zeros(0, 1), strings(0, 1), zeros(0, 1), 'VariableNames', ...
    {'Offset', 'Origin', 'Evals'});
reseeds = table(zeros(0, 1), strings(0, 1), zeros(0, 1), 'VariableNames', ...
    {'Offset', 'Mode', 'Evals'});
evts = struct('T', zeros(0, 1), 'Index', zeros(0, 1), 'Terminal', false(0, 1), ...
    'R', zeros(0, n), 'V', zeros(0, n));
sens = struct('Parameter', {}, 'CloseOffset', {}, 'S', {}, 'Phi', {});
startupIters = 0; terminated = false; stopped = false; finalEvent = [];
state = [];

for s = 1:height(st)
    gi = st.Segment(s); g = plan.Grids{gi}; g0 = seg.FirstGlobalNode(gi);
    from = st.FromNode(s); to = st.ToNode(s);
    if s == 1
        if ~isempty(init)
            state = iCarry(init, g, opts, m);
            state.node = from;
            a0 = reshape(state.A(:, state.head), n, m);
            [chunks, rec] = iCollect(chunks, g0 + from, state.r, state.v, a0, full, ...
                rec, keepRecent);
        else
            [state, so] = gjToolbox.coreStartup(vdyn, g, R0, V0, C, ...
                struct('Mode', opts.Startup, 'StartNode', from));
            startupIters = so.iterations;
            stn = state.stencil;
            keep = stn.nodes >= from & stn.nodes <= to;
            [chunks, rec] = iCollect(chunks, g0 + stn.nodes(keep), ...
                stn.R(:, :, keep), stn.V(:, :, keep), stn.A(:, :, keep), full, rec, ...
                keepRecent);
            a0 = stn.A(:, :, stn.nodes == from);
        end
        for i = atStart                          % samples at the arc start
            samples.R(i, :) = R0(:, 1).'; samples.V(i, :) = V0(:, 1).';
            samples.A(i, :) = a0(:, 1).';
            qDone(i) = true;
        end
        [samples, qDone] = iServe(samples, qDone, qs, state, g0, C, rec);
    else
        b = bps(s - 1, :);
        args = {};
        if b.HistoryNodes > 0
            args = {'History', struct('nodes', rec.N - g0Prev, 'R', rec.R, ...
                'V', rec.V, 'A', rec.A, 'h', state.h)};
        end
        [state, ro] = gjToolbox.coreReseed(state, g, vdyn, C, b.ReseedMode, ...
            'StartNode', from, args{:});
        reseeds(end + 1, :) = {b.Offset, b.ReseedMode, ro.evals};        %#ok<AGROW>
        % the recent history serves this grid only (its spacing)
        rec = iTrim(rec, rec.N >= g0);
        if b.ReseedMode ~= "carry"
            stn = state.stencil;
            keep = stn.nodes > from & stn.nodes <= to;
            [chunks, rec] = iCollect(chunks, g0 + stn.nodes(keep), ...
                stn.R(:, :, keep), stn.V(:, :, keep), stn.A(:, :, keep), full, rec, ...
                keepRecent);
            [samples, qDone] = iServe(samples, qDone, qs, state, g0, C, rec);
        end
    end
    g0Prev = g0;
    % ---- the stops of this stretch
    stops = [actNodes(actNodes > g0 + state.node & actNodes <= g0 + to) - g0, ...
             qStop(~qDone & qStop > g0 + state.node & qStop <= g0 + to).' - g0, to];
    if s < height(st) && bps.HistoryNodes(s) > 0
        stops = [stops, to - bps.HistoryNodes(s)];                       %#ok<AGROW>
    end
    stops = unique(stops(stops > state.node));
    for target = stops
        while state.node < target
            if stepwise
                stopNode = state.node + 1;
            else
                stopNode = target;
            end
            lastwarn('');
            [state, out] = gjToolbox.coreStep(vdyn, g, state, C, ...
                struct('StopNode', stopNode, 'CorrectorIters', opts.CorrectorIters, ...
                       'CorrectorTol', opts.CorrectorTol, ...
                       'MaxCorrectorIters', opts.MaxCorrectorIters, ...
                       'EstimateError', opts.EstimateError, 'Store', storeMode, ...
                       'CheckRestart', true));
            [msg, id] = lastwarn;
            if ~isempty(id)
                warns(end + 1, 1) = string(id) + ": " + string(msg);     %#ok<AGROW>
            end
            steps = steps + out.steps;
            lteP{end + 1} = out.lte.position;                            %#ok<AGROW>
            theta{end + 1} = out.theta;                                  %#ok<AGROW>
            if storeMode == "all"
                [chunks, rec] = iCollect(chunks, g0 + out.nodes, out.R, out.V, ...
                    out.A, full, rec, keepRecent);
            end
            [samples, qDone] = iServe(samples, qDone, qs, state, g0, C, rec);
            if stepwise
                tCurr = g.offset(state.node); tPrev = g.offset(state.node - 1);
                if policy.HasEvents
                    [te, ye, ie, stopE] = gjToolbox.coreEvents(opts.Events, state, ...
                        C, ...
                        tPrev, tCurr, Budget = budget);
                    for j = 1:numel(te)
                        evts.T(end + 1, 1) = te(j);                    %#ok<AGROW>
                        evts.Index(end + 1, 1) = ie(j);                %#ok<AGROW>
                        evts.Terminal(end + 1, 1) = stopE && j == numel(te); %#ok<AGROW>
                        evts.R(end + 1, :) = ye.r(:, j).';             %#ok<AGROW>
                        evts.V(end + 1, :) = ye.v(:, j).';             %#ok<AGROW>
                    end
                    if stopE
                        terminated = true;
                        finalEvent = struct('T', te(end), 'r', ye.r(:, end), ...
                            'v', ye.v(:, end));
                        break
                    end
                end
                if policy.HasOutputFcn
                    aN = reshape(state.A(:, state.head), n, m);
                    if opts.OutputFcn(tCurr, state.r(:, 1), state.v(:, 1), aN(:, 1))
                        stopped = true;
                        break
                    end
                end
            end
            if ~isempty(out.restartAt) && state.node + order > to
                % a one-sided restart would reach past the stretch end:
                % finish on the old table and say so (once)
                if ~any(startsWith(warns, "gjToolbox:propagate:restartNearEnd"))
                    warning('gjToolbox:propagate:restartNearEnd', ...
                        ['needsRestart at %g s, fewer than %d steps before the ' ...
                         'stretch end: the table is not restarted there.'], ...
                        g.offset(state.node), order);
                    warns(end + 1, 1) = "gjToolbox:propagate:restartNearEnd: " + ...
                        sprintf('needsRestart at %g s not honoured', ...
                            g.offset(state.node));
                end
            elseif ~isempty(out.restartAt)
                tR = g.offset(state.node);
                if ismethod(vdyn.Source, 'rectify')
                    [src, R, V] = vdyn.Source.rectify(tR, state.r, state.v);
                    vdyn.swapSource(src);
                    state.r = R; state.v = V;
                end
                [state, ro] = gjToolbox.coreReseed(state, g, vdyn, C, "restart", ...
                    'StartNode', state.node);
                restarts(end + 1, :) = {tR, "needsRestart", ro.evals};   %#ok<AGROW>
                stn = state.stencil;
                keep = stn.nodes > out.restartAt & stn.nodes <= to;
                [chunks, rec] = iCollect(chunks, g0 + stn.nodes(keep), ...
                    stn.R(:, :, keep), stn.V(:, :, keep), stn.A(:, :, keep), full, ...
                    rec, keepRecent);
                [samples, qDone] = iServe(samples, qDone, qs, state, g0, C, rec);
            end
        end
        if terminated || stopped
            break
        end
        % ---- activation changes at this node: closes first, then opens
        gt = g0 + state.node;
        if any(closeG == gt) || any(openG == gt)
            tNow = g.offset(state.node);
            [state, closedNow] = iActivate(state, map, sched, closeG, openG, gt, ...
                tNow, dir);
            for k = 1:numel(closedNow)
                sens(end + 1) = closedNow(k);                            %#ok<AGROW>
            end
        end
    end
    if terminated || stopped
        break
    end
end

% ---- history ------------------------------------------------------------------
[nodes, R, V, A, Y] = iAssemble(chunks, policy, n, m, lastGlobal, state, full);
T = iOffsets(plan, nodes);
if terminated
    keep = dir * T < dir * finalEvent.T;
    nodes = nodes(keep); T = [T(keep); finalEvent.T];
    R = [R(keep, :); finalEvent.r(:, 1).']; V = [V(keep, :); finalEvent.v(:, 1).'];
    A = [A(keep, :); NaN(1, n)];
    if ~isempty(Y)
        Y.R = Y.R(:, :, keep); Y.V = Y.V(:, :, keep); Y.A = Y.A(:, :, keep);
    end
    nodes = [nodes, NaN];
end
sums = state;
if isfield(sums, 'stencil')
    sums = rmfield(sums, 'stencil');
end
sums.segment = st.Segment(min(s, height(st)));
sums.offset = iOffsets(plan, seg.FirstGlobalNode(sums.segment) + state.node);
lteAll = [lteP{:}]; thetaAll = [theta{:}];
warns = unique(warns, 'stable');
diag = struct('steps', steps, 'startupIters', startupIters, ...
    'lteMax', max(lteAll, [], 'omitnan'), 'lteMean', mean(lteAll, 'omitnan'), ...
    'ltePosition', lteAll, 'contraction', max(thetaAll, [], 'omitnan'), ...
    'reseeds', reseeds, 'restarts', restarts, 'warnings', warns, ...
    'terminatedAt', [], 'stoppedByOutputFcn', stopped, ...
    'discontinuitiesFlagged', NaN, 'suspectNodes', zeros(1, 0));
if terminated
    diag.terminatedAt = finalEvent.T;
end
if isempty(lteAll)
    diag.lteMax = NaN; diag.lteMean = NaN;
end
if opts.SmoothnessMonitor && policy.StoreEveryNode && ~isempty(A) && ~terminated
    [diag.discontinuitiesFlagged, diag.suspectNodes] = iSmoothness(nodes, A, seg, C);
end
run = struct('nodes', nodes, 'T', T, 'R', R, 'V', V, 'A', A, 'Y', Y, ...
    'samples', samples, 'evts', evts, 'sens', sens, 'sums', sums, ...
    'terminated', terminated, 'diag', diag);
end

% -------------------------------------------------------------------------
function state = iCarry(init, g, opts, m)
%ICARRY Check a continuation state against the run (D-54).
state = init;
for f = {'segment', 'offset', 'stencil'}
    if isfield(state, f{1})
        state = rmfield(state, f{1});
    end
end
if state.order ~= opts.Order || state.h ~= g.Step || state.m ~= m
    error('gjToolbox:propagate:continuation', ...
        ['InitialState is order %d, step %g s, %d column(s); the run is order %d, ' ...
         'step %g s, %d column(s). An exact continuation needs the same.'], ...
        state.order, state.h, state.m, opts.Order, g.Step, m);
end
end

% -------------------------------------------------------------------------
function [chunks, rec] = iCollect(chunks, nodes, R, V, A, full, rec, keepRecent)
%ICOLLECT Append a chunk to the store and to the rolling recent history.
if isempty(nodes)
    return
end
if full
    chunks{end + 1} = {nodes, R, V, A};
else
    chunks{end + 1} = {nodes, R(:, 1, :), V(:, 1, :), A(:, 1, :)};
end
rec.N = [rec.N, nodes];
rec.R = cat(3, rec.R, R); rec.V = cat(3, rec.V, V); rec.A = cat(3, rec.A, A);
if numel(rec.N) > keepRecent
    rec = iTrim(rec, [false(1, numel(rec.N) - keepRecent), true(1, keepRecent)]);
end
end

% -------------------------------------------------------------------------
function rec = iTrim(rec, keep)
%ITRIM Keep the selected nodes of the recent history.
rec.N = rec.N(keep); rec.R = rec.R(:, :, keep); rec.V = rec.V(:, :, keep);
rec.A = rec.A(:, :, keep);
end

% -------------------------------------------------------------------------
function [samples, qDone] = iServe(samples, qDone, qs, state, g0, C, rec)
%ISERVE Output times the state has passed: from its own interpolant when the
%   stop node is the newest node, else from the recent history (a startup or
%   restart stencil produced several nodes at once).
for i = find(~qDone & qs.Stop <= g0 + state.node).'
    if qs.Stop(i) == g0 + state.node
        [rq, vq, aq] = gjToolbox.coreInterpolant(state, C, qs.Sigma(i));
    elseif numel(rec.N) >= C.M
        hist = struct('nodes', rec.N - g0, 'R', rec.R, 'V', rec.V, 'A', rec.A, ...
            'h', state.h);
        [rq, vq, aq] = gjToolbox.coreInterpolant(hist, C, qs.G(i) - g0, qs.q.Sigma(i));
    else
        continue                % inside a startup stencil: served once M nodes exist
    end
    samples.R(i, :) = rq(:, 1).'; samples.V(i, :) = vq(:, 1).';
    samples.A(i, :) = aq(:, 1).';
    qDone(i) = true;
end
end

% -------------------------------------------------------------------------
function [state, closed] = iActivate(state, map, sched, closeG, openG, gt, tNow, dir)
%IACTIVATE Apply the schedule's closes and opens at global node gt.
closing = find(closeG == gt).';
opening = find(openG == gt).';
closeSlots = zeros(1, numel(closing));
for k = 1:numel(closing)
    j = sched.Parameter(closing(k));
    earlier = sched.Parameter < j;
    if dir > 0
        active = sched.OpenOffset < tNow & tNow <= sched.CloseOffset;
    else
        active = sched.OpenOffset > tNow & tNow >= sched.CloseOffset;
    end
    closeSlots(k) = 1 + nnz(active & earlier);
end
[state, cl] = gjToolbox.coreColumns(state, map, closeSlots, []);
closed = struct('Parameter', {}, 'CloseOffset', {}, 'S', {}, 'Phi', {});
for k = 1:numel(cl)
    closed(k) = struct('Parameter', sched.Parameter(closing(k)), 'CloseOffset', ...
        tNow, ...
        'S', cl(k).S, 'Phi', cl(k).Phi);
end
if ~isempty(opening)
    [~, ord] = sort(sched.Parameter(opening));
    opening = opening(ord);
    state = gjToolbox.coreColumns(state, map, [], sched.SlotAtOpen(opening).');
end
end

% -------------------------------------------------------------------------
function [nodes, R, V, A, Y] = iAssemble(chunks, policy, n, m, lastGlobal, state, full)
%IASSEMBLE Concatenate the chunks and apply the output policy.
mStore = m;
if ~full
    mStore = 1;
end
if isempty(chunks)
    nodes = zeros(1, 0); Rf = zeros(n, mStore, 0); Vf = Rf; Af = Rf;
else
    parts = vertcat(chunks{:});
    nodes = [parts{:, 1}];
    Rf = cat(3, parts{:, 2}); Vf = cat(3, parts{:, 3}); Af = cat(3, parts{:, 4});
end
[nodes, perm] = unique(nodes, 'stable');
Rf = Rf(:, :, perm); Vf = Vf(:, :, perm); Af = Af(:, :, perm);
if ~policy.StoreEveryNode
    want = policy.GlobalNodes;
    if isempty(want)
        want = lastGlobal;
    end
    keep = ismember(nodes, want);
    nodes = nodes(keep); Rf = Rf(:, :, keep); Vf = Vf(:, :, keep); Af = Af(:, :, keep);
    missing = setdiff(want, nodes);
    if ~isempty(missing) && any(missing == lastGlobal) && state.node >= 0
        % "final" without a stored history: the state itself
        aN = reshape(state.A(:, state.head), size(state.r));
        nodes = [nodes, lastGlobal];
        Rf = cat(3, Rf, state.r(:, 1:size(Rf, 2)));
        Vf = cat(3, Vf, state.v(:, 1:size(Vf, 2)));
        Af = cat(3, Af, aN(:, 1:size(Af, 2)));
    end
end
R = permute(Rf(:, 1, :), [3 1 2]); V = permute(Vf(:, 1, :), [3 1 2]);
A = permute(Af(:, 1, :), [3 1 2]);
if full
    Y = struct('R', Rf, 'V', Vf, 'A', Af);
else
    Y = [];
end
end

% -------------------------------------------------------------------------
function T = iOffsets(plan, nodes)
%IOFFSETS Arc offsets of global nodes, through each segment's grid.
seg = plan.Segments;
T = zeros(numel(nodes), 1);
for i = 1:numel(nodes)
    s = find(seg.FirstGlobalNode <= nodes(i) & seg.LastGlobalNode >= nodes(i), 1, ...
        'last');
    if isempty(s)
        s = height(seg);                        % beyond the arc: the last grid
    elseif nodes(i) == seg.LastGlobalNode(s) && s < height(seg)
        % a boundary node belongs to the segment it ends (D-47)
        s = find(seg.LastGlobalNode == nodes(i), 1);
    end
    T(i) = plan.Grids{s}.offset(nodes(i) - seg.FirstGlobalNode(s));
end
end

% -------------------------------------------------------------------------
function [count, suspect] = iSmoothness(nodes, A, seg, C)
%ISMOOTHNESS Run the monitor per segment over the stored trajectory accelerations.
count = 0; suspect = zeros(1, 0);
for s = 1:height(seg)
    in = nodes >= seg.FirstGlobalNode(s) & nodes <= seg.LastGlobalNode(s);
    if nnz(in) < C.M + 1
        continue
    end
    flag = gjToolbox.coreSmoothness(A(in, :).', C);
    idx = nodes(in);
    suspect = [suspect, idx(flag.suspect)];                              %#ok<AGROW>
    count = count + nnz(flag.suspect);
end
end
