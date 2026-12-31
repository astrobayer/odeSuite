function sol = propagate(dyn, tspan, r0, v0, varargin)
%PROPAGATE Propagate an orbit with the doubly summed Gauss-Jackson method.
%   The toolbox's entry point: everything else is called by it or returned
%   by it. Precise orbit propagation by the doubly summed Gauss-Jackson method, for
%   GRACE-class precise orbit determination. Fixed step, exact constant
%   coefficients, two-part time, and a state transition matrix integrated by
%   the same kernel on the same grid.
%
%   FIVE RESPONSIBILITIES, because planning is a level of its own:
%     1 normalise the inputs - wrap a bare handle, build the options, coerce
%       r0 and v0 to columns;
%     2 call gjToolbox.internal.corePlan, which builds the grid, PREPARES the force
%       model and returns the Plan; register release() with onCleanup at
%       once, so a throw mid-arc still tears the model down;
%     3 assemble the initial n-by-m state from the plan's column map,
%       wrapping the dynamics in gjToolbox.modelVariational when the plan
%       says so;
%     4 execute - startup or reseed as the plan dictates, step with the
%       engine the plan names, locate events in every step, collect;
%     5 assemble and return a gjToolbox.Solution, storing the Plan inside it.
%
%   IT DOES NO INTEGRATION ARITHMETIC OF ITS OWN. No coefficients, no
%   summation recurrences, no interpolation formulae, no force
%   evaluations: what it holds is the order of the calls and the
%   bookkeeping between them (the output times, the events, the history,
%   the Encke conversion at each end, and the diagnostics: the mean local
%   error, the smoothness flags, cond(Phi)). Integration arithmetic found
%   here belongs in a kernel or in the planner.
%
%   WHAT IT GUARANTEES
%     An incommensurate span ERRORS at planning time, before any force
%     evaluation.
%     The first segment's startup mode is opts.Startup ("seeded" from the
%     stored sums on a Resume) and every LATER segment uses
%     gjToolbox.internal.coreReseed, never a fresh startup.
%     Backward propagation works throughout, as a NEGATIVE STEP.
%     Warnings are collected into Diagnostics.Warnings AND issued, so a
%     non-interactive run leaves a record.
%
%   SYNTAX
%     sol = gjToolbox.propagate(dyn, tspan, r0, v0)
%     sol = gjToolbox.propagate(dyn, tspan, r0, v0, h)
%     sol = gjToolbox.propagate(dyn, tspan, r0, v0, opts)
%     sol = gjToolbox.propagate(dyn, tspan, r0, v0, Name = Value, ...)
%     sol = gjToolbox.propagate(dyn, tspan, r0, v0, opts, Name = Value)
%     sol = gjToolbox.propagate(accelFcn, tspan, r0, v0, ...)
%     sol = gjToolbox.propagate(dyn, tspan, r0, v0, opts, Resume = sums)
%
%   INPUTS
%     dyn    gjToolbox.Dynamics | gjToolbox.DynamicsSource | function_handle
%            The model. A bare @(t, r, v) is wrapped with no ceremony.
%     tspan  double [1 x 2]  Times in seconds from opts.Epoch. That axis is
%                            the ONE axis of the run: sol.T, the events,
%                            the t the model's accel() is given and every
%                            later eval() are on it (decision D-159).
%     r0     double [n x 1]  Initial position, m. A row is read as the
%                            same column.
%     v0     double [n x 1]  Initial velocity, m/s; as many elements as r0.
%     h      double [1 x 1]  Step size, s. A shorthand for
%                            gjToolbox.Options(Step = h): the one
%                            positional option, kept because L6.3
%                            specifies it (decision D-322).
%     opts   gjToolbox.Options [1 x 1]  The full option set.
%     Name = Value           Any gjToolbox.Options property, applied on
%                            top of opts (or of the defaults); names
%                            match without regard to case, as in
%                            gjToolbox.Options (decision D-322).
%     Resume struct [1 x 1]  Stored sums from a previous solution
%                            (Solution.Sums), for an exact continuation.
%                            Passed by gjToolbox.Solution.restart together
%                            with Startup = "seeded"; not for direct use.
%
%   OUTPUTS
%     sol  gjToolbox.Solution [1 x 1]
%
%   ERRORS
%     gjToolbox:propagate:tspan         tspan is not two finite times. A
%                                       longer vector is refused rather
%                                       than read as output times, as ode113
%                                       would; those are opts.OutputTimes.
%     gjToolbox:propagate:state         r0 and v0 disagree in size, or are
%                                       empty.
%     gjToolbox:grid:incommensurate     Raised by the planner, before any
%                                       force evaluation.
%     gjToolbox:plan:budget             The predicted cost exceeds
%                                       opts.MaxForceEvals.
%     gjToolbox:startup:noConvergence   The step is outside the method's
%                                       contraction region.
%     gjToolbox:plan:native             The dynamics is bound natively and
%                                       the run asks for something the C
%                                       arc cannot honour. Raised by the
%                                       planner, before any evaluation.
%     gjToolbox:native:accel            A native model refused an
%                                       evaluation inside a span. The
%                                       evaluations spent are charged.
%     Every identifier the kernels gjToolbox.internal.corePlan, .coreStartup,
%     .coreStep, .coreStepNative, .coreEvents and .coreReseed document is
%     reachable through this function and is not restated here.
%
%   WARNINGS
%     gjToolbox:propagate:parallelIgnored  opts.Parallel is not "off" and
%                                        this is ONE ARC, which is
%                                        sequential by construction: the
%                                        sums step n+1 reads are the ones
%                                        step n closed. The option is
%                                        honoured by
%                                        gjToolbox.propagateBatch, which
%                                        divides a batch BETWEEN arcs.
%                                        Accepting it here in silence is
%                                        how a run gets budgeted for four
%                                        workers and takes four times as
%                                        long with nothing to point at.
%     gjToolbox:propagate:discontinuity  The smoothness monitor flagged an
%                                        UNDECLARED discontinuity. The force
%                                        model should have declared it as a
%                                        breakpoint; a multistep method
%                                        silently loses its order across one
%                                        that it did not know about. The
%                                        monitor examines every node the
%                                        arc reports, restarts its rows at
%                                        every declared restart, and the
%                                        message names the first flag's time;
%                                        all of them are in
%                                        Diagnostics.DiscontinuityTimes
%                                        (decisions D-193, D-194).
%
%   ALGORITHM
%     The arc is walked segment by segment. The first segment starts with
%     gjToolbox.internal.coreStartup in opts.Startup mode; every later one reseeds in
%     the mode the plan chose from the breakpoint's origin. Within a segment
%     the stepper runs to the next boundary, gjToolbox.internal.coreEvents examines
%     every step it took when events are asked for, and the history is
%     collected according to the plan's output policy.
%
%     THE STEPPER IS THE PLAN'S. gjToolbox.internal.coreStep when Plan.Engine is
%     "matlab", gjToolbox.internal.coreStepNative when it is "native", chosen once
%     before the loop - the two take the same arguments and return the same
%     struct, so nothing else in this file knows which ran. Startup, reseeds
%     and event location stay in MATLAB for both (decisions D-134, D-137).
%
%     EVENTS ARE LOOKED FOR IN EVERY INTERVAL OF THE ARC THE SOLUTION
%     REPORTS - the startup's nodes, every stepped node, every restart's
%     stencil - and the same way for both engines. The event function is
%     called once at each reported node, in order, and a step is refined only
%     where its two values cross; that costs one call per node and about
%     eight per event, and no force evaluation (decision D-153).
%
%     A TERMINAL EVENT ENDS THE RUN AT THE NODE THAT CLOSES ITS STEP - or,
%     inside a startup or restart stencil, whose nodes converge together, at
%     that stencil's top node. The Solution is then the Solution of the same
%     run with its span ending at that node, trajectory and sums bit for bit.
%     Events are found after the stepper has passed them, so the steps from
%     the start of that span to the node are TAKEN AGAIN: at most one span
%     more, charged to the budget and reported in Diagnostics.ForceEvals, and
%     not part of the plan's prediction (decision D-154).
%
%   LIMITATIONS
%     An OutputFcn has been called for the steps between a terminal event and
%     the end of the span it lies in, because those steps were taken before
%     the event was found (decision D-154).
%
%   EXAMPLE
%     mu = 3.986004418e14;
%     r0 = [6878e3; 0; 0];
%     v0 = [0; sqrt(mu / 6878e3); 0];
%     sol = gjToolbox.propagate(gjToolbox.referenceTwoBody(mu), ...
%         [0 86400], r0, v0, gjToolbox.Options(Order = 8, Step = 60));
%     sol.report();
%
%   REFERENCES
%     Berry, M. M. and Healy, L. M. (2004). Implementation of Gauss-Jackson
%     integration for orbit propagation. J. Astronaut. Sci. 52(3), 331-357.
%     Montenbruck, O. and Gill, E. (2000). Satellite Orbits.
%
%   See also GJTOOLBOX.OPTIONS, GJTOOLBOX.SOLUTION, GJTOOLBOX.INTERNAL.COREPLAN,
%   GJTOOLBOX.SELECTSTEP.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-10 19:30 UTC by Claude Opus 5 (Anthropic).

wall = tic;
[opts, resume] = iOptionsFrom(varargin);
iSpan(tspan);
[r0, v0, n] = iState(r0, v0);
dyn = iDynamicsFrom(dyn);

% ---- 2. plan, and register the teardown at once -------------------------
[plan, dyn] = gjToolbox.internal.corePlan(dyn, tspan, opts);
closer = onCleanup(@() dyn.release());

% ---- 3. the initial n-by-m state ----------------------------------------
map = plan.ColumnMap;
if opts.Variational ~= "none"
    dyn = gjToolbox.modelVariational(dyn, opts.Variational, ...
        ActiveParameters = map.ParameterId, ...
        Windows = iWindows(plan, map));
    dyn = dyn.prepare(struct('Span', tspan, 'StencilSpan', tspan));
    % THE WRAPPER'S OWN TEARDOWN (D-238): the closer above holds the inner
    % dynamics, and a native wrapper also owns an adapter (gj_variational.h).
    vcloser = onCleanup(@() dyn.release());
    % WHICH PARAMETER EACH CARRIED COLUMN SERVES, for the first segment. It
    % is re-set at every boundary a window edge falls on (decision D-187).
    if ~isempty(map.Parameter)
        dyn = dyn.withSource(dyn.Source.withActive(iActiveAt(plan, 0)));
    end
end
[R0, V0] = gjToolbox.VariationalSource.initialState(map, r0, v0);

% ENCKE CARRIES THE DEVIATION AND THE CALLER SPEAKS IN TOTALS. The
% conversion is here, in one place at each end of the run, rather than asked
% of the caller: gjToolbox.Solution.restart hands back its own final state,
% which is a total, and a wrapper the user had to unwrap by hand would break
% exactly there. Everything outside this file - eval, events, report,
% restart - therefore never sees a deviation. Decision D-63.
encke = gjToolbox.EnckeSource.locate(dyn);
if ~isempty(encke)
    if ~isempty(resume) && isfield(resume, 'R')
        % A RESUME TAKES THE DEVIATION BACK FROM THE SUMS, not from the
        % total it was reported as. (d + r_ref) - r_ref is not d: the total
        % is 7e6 m and the deviation is a few hundred, so the round trip
        % costs four digits OF THE DEVIATION and restart() would reproduce
        % the long run to a nanometre rather than to the last bit. The bit
        % is the whole claim the stored sums exist to support.
        R0(:, 1) = resume.R(:, 1);
        V0(:, 1) = resume.V(:, 1);
    else
        [R0, V0] = encke.toDeviation(R0, V0, plan.Grid.offset(0));
    end
end
C = gjToolbox.coeffTables(opts.Order);

% ---- 4. execute ---------------------------------------------------------
[state, history, evt, diagnostics, dyn, closed, output, restarts] = ...
    iRun(dyn, plan, R0, V0, C, opts, resume);

% ---- 5. assemble --------------------------------------------------------
diagnostics.WallTime = toc(wall);
sol = iAssemble(plan, state, history, evt, diagnostics, C, opts, dyn, n, ...
    closed, output, restarts);
end

% =========================================================================
function [opts, resume] = iOptionsFrom(args)
%IOPTIONSFROM The documented trailing forms, resolved once: h, opts,
%   Resume = sums, and name-value pairs (decision D-322).
resume = [];
opts = gjToolbox.Options();
k = 1;
while k <= numel(args)
    a = args{k};
    if isa(a, 'gjToolbox.Options')
        opts = a;
        k = k + 1;
    elseif isnumeric(a) && isscalar(a)
        opts = gjToolbox.Options(opts, Step = a);
        k = k + 1;
    elseif (isstring(a) || ischar(a)) && string(a) == "Resume"
        resume = args{k + 1};
        k = k + 2;
    else
        opts = gjToolbox.Options(opts, args{k:end});
        break
    end
end
end

% =========================================================================
function iSpan(tspan)
%ISPAN Two finite times, and a sentence for the ode113 habit (D-254).
if ~(isnumeric(tspan) && isreal(tspan) && numel(tspan) == 2 && ...
        all(isfinite(tspan)))
    error('gjToolbox:propagate:tspan', ...
        ['tspan must be the two ends of the arc, [t0 t1] in seconds from ' ...
         'opts.Epoch; got %s. Times to report the solution at are the ' ...
         'option OutputTimes, or sol.eval(tq) afterwards.'], ...
        gjToolbox.valueSummary(tspan));
end
end

% =========================================================================
function [r0, v0, n] = iState(r0, v0)
%ISTATE Coerce to columns, and refuse a mismatch.
r0 = r0(:);
v0 = v0(:);
if numel(r0) ~= numel(v0)
    error('gjToolbox:propagate:state', ...
        'r0 has %d elements and v0 has %d; they must match.', ...
        numel(r0), numel(v0));
end
% AN EMPTY STATE IS NO ARC. It used to reach the startup and die there, as
% non-convergence with the advice to halve the step (decision D-285).
if isempty(r0)
    error('gjToolbox:propagate:state', ...
        'r0 and v0 are empty; the state needs at least one component.');
end
n = numel(r0);
end

% =========================================================================
function dyn = iDynamicsFrom(dyn)
%IDYNAMICSFROM Wrap a handle or a source with no ceremony (decision Q1).
if isa(dyn, 'gjToolbox.Dynamics')
    return
end
dyn = gjToolbox.Dynamics(dyn);
end

% =========================================================================
function W = iWindows(plan, map)
%IWINDOWS The activation window of each CARRIED sensitivity column.
q = numel(map.Parameter);
W = repmat([-Inf Inf], max(q, 0), 1);
if q == 0 || isempty(plan.ActivationSchedule)
    return
end
sched = plan.ActivationSchedule;
for k = 1:q
    rows = sched(sched.Column == map.Parameter(k), :);
    if ~isempty(rows)
        W(k, :) = [min(rows.ActiveFrom), max(rows.ActiveTo)];
    end
end
end

% =========================================================================
function [state, history, evt, diagnostics, dyn, closed, output, ...
    restarts] = iRun(dyn, plan, R0, V0, C, opts, resume)
%IRUN Walk the arc segment by segment. The only stepping loop in this file.
%   Four stages, each a local function below: iStartupSpan starts the arc
%   and reports its first nodes, iStepSegment steps one segment,
%   iCrossBoundary reseeds at the boundary that closes it, iDiagnostics
%   reads the record. ACC is everything the run accumulates and passes
%   from stage to stage; CTX is what is fixed before the first step.
[acc, ctx] = iStartupSpan(dyn, plan, R0, V0, C, opts, resume);

for b = 1:numel(ctx.boundaries)
    % EACH SEGMENT ASKS THE MODEL ON ITS OWN SIDE of any declared breakpoint
    % at its ends. One sample on the wrong branch costs the whole order -
    % 69 m against 2.7e-05 m on the measured case - because a wrong
    % acceleration over one step is a velocity error proportional to h with
    % the rest of the arc to grow in (decision D-218).
    acc.dyn = iSideBind(acc.dyn, ctx.grid, acc.state.Node, ...
        ctx.boundaries(b), ctx.breakNodes, ctx.breakModes);
    % A TERMINAL EVENT INSIDE THE STARTUP'S NODES ends the run at the top of
    % that stencil, the first node with a complete state (decision D-154).
    if acc.terminal
        break
    end
    acc = iStepSegment(acc, ctx, b);

    if acc.terminal || acc.userStopped
        break
    end

    if b < numel(ctx.boundaries)
        acc = iCrossBoundary(acc, ctx, b);
    end
end

[diagnostics, acc] = iDiagnostics(acc, ctx);
state = acc.state;
history = iJoin(acc.history);
evt = acc.evt;
dyn = acc.dyn;
closed = acc.closed;
output = acc.output;
restarts = acc.restarts;
end

% =========================================================================
function [acc, ctx] = iStartupSpan(dyn, plan, R0, V0, C, opts, resume)
%ISTARTUPSPAN Start the arc and report its first nodes.
%   Builds the run's fixed context CTX (grid, stepper, boundaries) and its
%   accumulator ACC, runs the startup - or the seeded one of a Resume - and
%   collects the nodes it holds before the first step.
grid = plan.Grid;
closed = iNoClosed(plan);
% THE OUTPUT TIMES ARE ANSWERED AS THE RUN PASSES THEM, from the rows it holds
% before the output selection discards any, with the computation eval uses
% (decision D-190). TAIL carries the last M-1 rows from one span to the next,
% which is all a later query's stencil can reach back into.
asked = plan.OutputPolicy.InterpolationTimes(:);
output = struct('T', asked, 'R', zeros(numel(asked), size(R0, 1)), ...
    'V', [], 'A', [], 'Done', false(numel(asked), 1));
output.V = output.R;
output.A = output.R;
tail = [];
encke = gjToolbox.EnckeSource.locate(dyn);
rectifications = 0;
userStopped = false;
startEvals = dyn.Budget.total;
warnings = strings(0, 1);

% R4: AN OPTION THIS FUNCTION CANNOT HONOUR IS SAID OUT LOUD. Parallel was
% accepted by gjToolbox.Options and read by nothing until
% gjToolbox.propagateBatch existed; a single arc still cannot honour it, and
% the difference between "ignored" and "not applicable here" is the whole
% content of the warning.
if opts.Parallel ~= "off"
    msg = sprintf(['Parallel = "%s" was requested for a SINGLE ARC, ' ...
        'which is sequential by construction and cannot use it. ' ...
        'gjToolbox.propagateBatch divides a batch between arcs, which is ' ...
        'where the option applies.'], opts.Parallel);
    warning('gjToolbox:propagate:parallelIgnored', '%s', msg);
    warnings(end + 1) = string(msg);
end

startupOpts = {};
if ~isempty(resume)
    startupOpts = {'Mode', "seeded", 'Seed', resume};
elseif opts.Startup ~= "centred"
    startupOpts = {'Mode', opts.Startup};
end
% AN ENCKE RIGHT-HAND SIDE IS A DIFFERENCE, so the startup's relative
% convergence test has to be told the size of the terms it was differenced
% from; with the default floor of zero the residual cannot reach the
% tolerance and the arc dies in the startup with a message about the step
% being too large. See gjToolbox.EnckeSource.scaleFloor.
reseedFloor = 0;
if ~isempty(encke)
    reseedFloor = encke.scaleFloor();
    startupOpts = [startupOpts, {'Floor', reseedFloor}];
end
[state, startupReport] = gjToolbox.internal.coreStartup(dyn, grid, R0, V0, C, ...
    startupOpts{:});

% NODES IS THE RECORD OF WHICH GRID NODE EACH ROW IS, taken from the kernel's
% own integer indices rather than recovered from T. Every Solution method maps
% rows to nodes through it; none may assume that row 1 is node 0 (D-159).
history = struct('T', {}, 'R', {}, 'V', {}, 'A', {}, 'Nodes', {});

% THE STARTUP'S OWN NODES ARE PART OF THE ARC (decision D-56). The stepper
% reports what IT produced, which begins one node past the top of the
% stencil; without this the solution for [t0 t1] would start at t0 + 4h at
% order 8, eval() would refuse everywhere inside the startup, and the arc
% would report its own span wrongly. They are converged states, not a
% guess, so they are kept.
%
% ON A RESUME, ONLY THE JOIN NODE. A seeded startup's other nodes reproduce
% what the previous arc already reported, and prepending them would duplicate
% it. The join node is different: it is the one node the two arcs share, it is
% the state the seed was handed - coreStartup returns it verbatim - and without
% it a continuation over [3600 7200] would begin at 3660, eval could not answer
% at 3600, and append would have no state to check the join against
% (decision D-160).
% EVERY NODE THE ARC REPORTS IS EXAMINED FOR EVENTS, ONCE AND IN ORDER, and
% the startup's nodes are the first of them (decision D-153). On a resume the
% join node opens the sequence and cannot close a step of its own.
evt = struct('T', zeros(1, 0), 'R', [], 'V', [], 'Index', zeros(1, 0));
watching = ~isempty(opts.Events);
scan = [];
terminal = false;

if isempty(resume)
    stencil = startupReport.Stencil;
    startupNodes = numel(stencil.Nodes);
    if watching
        [evt, scan, terminal] = iLocate(evt, scan, opts.Events, encke, ...
            state, iStencilSpan(stencil, true(1, startupNodes)), C, grid);
    end
    first = struct('T', arrayfun(@(k) grid.offset(k), stencil.Nodes(:)), ...
        'R', stencil.R, 'V', stencil.V, 'A', stencil.A, ...
        'Nodes', stencil.Nodes(:));
else
    startupNodes = 1;
    if watching
        [evt, scan] = iLocate(evt, scan, opts.Events, encke, state, ...
            struct('Nodes', state.Node, 'R', state.R, 'V', state.V), C, grid);
    end
    % THE NEWEST COLUMN OF THE WINDOW IS THE JOIN NODE'S ACCELERATION: Slot
    % is the 1-based column of the newest node, whatever the rotation.
    first = struct('T', grid.offset(state.Node), 'R', state.R, ...
        'V', state.V, ...
        'A', reshape(state.Aw(:, state.Slot), state.n, state.m), ...
        'Nodes', state.Node);
end
if ~isempty(encke)
    [first.R, first.V, first.A] = encke.toTotal(first.R, first.V, first.A, ...
        first.T(:).');
end
% EVERY DECLARED RESTART THE TABLE IS REBUILT AT, with the acceleration on
% the side it opens: dense output needs it to keep a stencil on one side of
% the jump, and the row at that node holds the side it closed (D-262).
restarts = gjToolbox.Solution.noRestarts(state.n);
[tail, output] = iAnswer(tail, first, output, plan, C, restarts);
% THE SMOOTHNESS MONITOR SEES EVERY NODE the run reports, in order, and its
% rows restart wherever the table does (decision D-193).
monitor = iMonitor([], first, C, opts, false);
history = iCollect(history, first, plan);

worstTheta = NaN;          % "not measured" - see coreStep and decision D-233
lteMax = 0;
lteSum = 0;
lteCount = 0;

% EACH BOUNDARY TAKES THE MODE OF THE BREAKPOINT AT ITS NODE, looked up by
% node and never paired by position: the boundaries are filtered and sorted
% by node, which reverses them on a backward arc and drops those the startup
% covered (decision D-163).
breakNodes = round(grid.indexOf(plan.Breakpoints.Time(:).'));
breakModes = plan.Breakpoints.ReseedMode(:).';
boundaries = unique([breakNodes(breakNodes > state.Node), grid.N]);

% ONE STEPPER, READ FROM THE PLAN AND CHOSEN HERE, ONCE. Plan.Engine is where
% the choice was made and refused if it could not be honoured; reading it
% back rather than re-deriving it from the binding is what makes the plan's
% record the thing that runs (decision D-137), and choosing before the loop
% keeps decision Q1's rule that the stepping loop never branches on a mode.
if plan.Engine == "native"
    stepper = @gjToolbox.internal.coreStepNative;
else
    stepper = @gjToolbox.internal.coreStep;
end
stepArgs = {'CorrectorIters', opts.CorrectorIters, ...
    'MaxCorrectorIters', opts.MaxCorrectorIters, ...
    'CorrectorTol', opts.CorrectorTol, ...
    'EstimateError', opts.EstimateError};

ctx = struct('plan', plan, 'grid', grid, 'C', C, 'opts', opts, ...
    'watching', watching, 'stepper', stepper, 'stepArgs', {stepArgs}, ...
    'breakNodes', breakNodes, 'breakModes', breakModes, ...
    'boundaries', boundaries, 'reseedFloor', reseedFloor, ...
    'startEvals', startEvals, 'startupReport', startupReport, ...
    'startupNodes', startupNodes);
acc = struct('state', state, 'dyn', dyn, 'encke', encke, ...
    'closed', closed, 'output', output, 'tail', tail, ...
    'history', history, 'evt', evt, 'scan', scan, ...
    'terminal', terminal, 'monitor', monitor, 'restarts', restarts, ...
    'worstTheta', worstTheta, 'lteMax', lteMax, 'lteSum', lteSum, ...
    'lteCount', lteCount, 'rectifications', rectifications, ...
    'userStopped', userStopped, 'warnings', warnings);
end

% =========================================================================
function acc = iStepSegment(acc, ctx, b)
%ISTEPSEGMENT Step the segment that boundary B closes, and collect it.
%   THE INNER LOOP EXISTS ONLY FOR ENCKE. A rectification stops the stepper
%   mid-segment, re-osculates the conic, rebuilds the table in closed form
%   and resumes at the SAME node - no force evaluation, no moved node, no
%   discontinuity in the total trajectory. Without Encke the condition below
%   never fires and the loop runs exactly once.
grid = ctx.grid;
C = ctx.C;
opts = ctx.opts;
plan = ctx.plan;
stepper = ctx.stepper;
boundaries = ctx.boundaries;
while true
    spanStart = acc.state;
    [acc.state, out] = stepper(acc.dyn, grid, acc.state, C, ...
        ctx.stepArgs{:}, ...
        LastNode = boundaries(b), ...
        OutputFcn = gjToolbox.EnckeSource.outputHook( ...
            acc.encke, opts.OutputFcn));
    if ctx.watching
        % BEFORE THE CONIC CAN MOVE: the span's states are deviations
        % from the conic that was in force while it was stepped.
        [acc.evt, acc.scan, acc.terminal] = iLocate(acc.evt, acc.scan, ...
            opts.Events, acc.encke, spanStart, out, C, grid);
        if acc.terminal && acc.scan.Node < acc.state.Node
            % THE STEPPER HAS PASSED THE EVENT, and the sums at the node
            % closing its step exist only inside a stepper. So step
            % again, from where this span started, to that node: the
            % same inputs give the same steps to the bit, and this
            % output replaces the first pass's (decision D-154). The
            % caller's OutputFcn has already seen these steps.
            [acc.state, out] = stepper(acc.dyn, grid, spanStart, C, ...
                ctx.stepArgs{:}, ...
                LastNode = acc.scan.Node, ...
                OutputFcn = gjToolbox.EnckeSource.outputHook(acc.encke, []));
        end
    end
    if ~isempty(acc.encke)
        [out.R, out.V, out.A] = acc.encke.toTotal(out.R, out.V, out.A, ...
            out.T(:).');
    end
    [acc.tail, acc.output] = iAnswer(acc.tail, out, acc.output, plan, C, ...
        acc.restarts);
    % THE NODE A RESTART IS DECLARED AT BELONGS TO THE NEW SIDE. A source
    % that sees only t evaluates the boundary on the side it opens, so the
    % old span's row there already carries the new acceleration; the
    % monitor leaves it to the restart's rows (decision D-194).
    endsAtRestart = ~acc.terminal && acc.state.Node == boundaries(b) && ...
        b < numel(boundaries) && ...
        iModeAt(boundaries(b), ctx.breakNodes, ctx.breakModes) == "restart";
    acc.monitor = iMonitor(acc.monitor, out, C, opts, endsAtRestart);
    acc.history = iCollect(acc.history, out, plan);
    acc.worstTheta = max(acc.worstTheta, out.Theta);
    acc.lteMax = max(acc.lteMax, out.LteMax);
    acc.lteSum = acc.lteSum + out.LteMean * max(out.Steps, 1);
    acc.lteCount = acc.lteCount + max(out.Steps, 1);
    if acc.terminal || ~out.Stopped
        break
    end
    % A STOP IS THE USER'S UNLESS THE CONIC ASKED FOR IT. The trigger is
    % re-read from the state rather than carried out of the closure,
    % because the closure runs inside the kernel and a flag smuggled out
    % of it would be state the value semantics elsewhere in this file
    % are written to avoid.
    if isempty(acc.encke) || ~acc.encke.triggered( ...
            grid.offset(acc.state.Node), acc.state.R)
        acc.userStopped = true;
        break
    end
    [acc.encke, acc.state] = acc.encke.rectify(acc.state, grid, C);
    acc.dyn = gjToolbox.EnckeSource.rebind(acc.dyn, acc.encke);
    acc.rectifications = acc.rectifications + 1;
    if acc.state.Node >= boundaries(b)
        break
    end
end
end

% =========================================================================
function acc = iCrossBoundary(acc, ctx, b)
%ICROSSBOUNDARY Reseed at boundary B, before the next segment is stepped.
%   Closes and opens the sensitivity windows that edge there, binds the
%   next segment's side, rebuilds or carries the table, and collects the
%   restart stencil's nodes past the boundary.
grid = ctx.grid;
C = ctx.C;
opts = ctx.opts;
plan = ctx.plan;
boundaries = ctx.boundaries;
mode = iModeAt(boundaries(b), ctx.breakNodes, ctx.breakModes);
% A CARRIED SENSITIVITY'S WINDOW CLOSES OR OPENS HERE, before the
% reseed builds its stencil: a closing window is stored, an opening
% one starts from zero, and every edge is a restart (D-187).
if ~isempty(plan.ColumnMap.Parameter)
    [acc.state, acc.closed, acc.dyn] = iSwitchWindows(acc.state, ...
        acc.closed, acc.dyn, plan, boundaries(b));
end
before = acc.state.Node;
% THE RESEED BUILDS THE NEXT SEGMENT'S STENCIL, so it must already be
% asking on the next segment's side of this breakpoint.
acc.dyn = iSideBind(acc.dyn, grid, boundaries(b), ...
    iNextBoundary(boundaries, b), ctx.breakNodes, ctx.breakModes);
[acc.state, reseedReport] = gjToolbox.internal.coreReseed(acc.dyn, grid, ...
    acc.state, C, mode, Floor = ctx.reseedFloor);
if mode ~= "carry"
    acc.monitor = iMonitorRestart(acc.monitor);
    acc.restarts = iAddRestart(acc.restarts, reseedReport.Stencil, ...
        before, grid, acc.encke);
end
% A RESTART ADVANCES THE NODE, and its stencil nodes are converged
% states rather than scaffolding (decisions D-56, D-57). Without
% this the arc would be missing M-1 nodes after every breakpoint
% that rebuilt its table, and the gap would be invisible: the
% times either side are both on the grid.
keep = reseedReport.Stencil.Nodes > before;
if any(keep)
    out2 = iStencilSpan(reseedReport.Stencil, keep);
    out2.T = arrayfun(@(k) grid.offset(k), out2.Nodes);
    if ctx.watching
        [acc.evt, acc.scan, acc.terminal] = iLocate(acc.evt, acc.scan, ...
            opts.Events, acc.encke, acc.state, out2, C, grid);
    end
    if ~isempty(acc.encke)
        [out2.R, out2.V, out2.A] = acc.encke.toTotal(out2.R, ...
            out2.V, out2.A, out2.T(:).');
    end
    [acc.tail, acc.output] = iAnswer(acc.tail, out2, acc.output, plan, ...
        C, acc.restarts);
    acc.monitor = iMonitor(acc.monitor, out2, C, opts, false);
    acc.history = iCollect(acc.history, out2, plan);
end
end

% =========================================================================
function [diagnostics, acc] = iDiagnostics(acc, ctx)
%IDIAGNOSTICS The run's Diagnostics, read from what it accumulated.
%   Issues the discontinuity warning, which therefore also lands in
%   ACC.warnings and so in Diagnostics.Warnings.
monitor = acc.monitor;
closed = acc.closed;
state = acc.state;
flagged = monitor.Flagged;
if flagged > 0
    msg = sprintf(['%d undeclared discontinuity flag(s), the first at ' ...
        '%.17g s. A force model that knows where its own discontinuities ' ...
        'are should declare them as breakpoints; a multistep method ' ...
        'silently loses its order across one it did not know about.'], ...
        flagged, monitor.Times(1));
    warning('gjToolbox:propagate:discontinuity', '%s', msg);
    acc.warnings(end + 1) = string(msg);
end

% cond(Phi) AT EVERY Phi THE SOLUTION WILL INVERT: the arc's last, and each
% one stored where a window closed. NaN, not a number, for a run without the
% transition columns (L3.3, decision D-187).
condPhi = struct('Final', NaN, 'Closed', closed.Cond, 'Max', NaN);
map = ctx.plan.ColumnMap;
if ~isempty(map.PhiR)
    phiCols = [map.PhiR, map.PhiV];
    condPhi.Final = cond([state.R(:, phiCols); state.V(:, phiCols)]);
    condPhi.Max = max([condPhi.Final, closed.Cond]);
end

diagnostics = struct( ...
    'ForceEvals', struct('total', acc.dyn.Budget.total - ctx.startEvals, ...
        'byPhase', acc.dyn.Budget.byPhase), ...
    'LteMax', acc.lteMax, ...
    'LteMean', acc.lteSum / max(acc.lteCount, 1), ...
    'Contraction', acc.worstTheta, ...
    'StartupIterations', ctx.startupReport.Iterations, ...
    'StartupNodes', ctx.startupNodes, ...
    'Rectifications', acc.rectifications, ...
    'WallTime', 0, ...
    'DiscontinuitiesFlagged', flagged, ...
    'DiscontinuityTimes', monitor.Times, ...
    'CondPhi', condPhi, ...
    'Warnings', acc.warnings);
end

% =========================================================================
function active = iActiveAt(plan, node)
%IACTIVEAT The parameter each carried column serves from NODE on, 0 for none.
%   A window covers the segment starting at NODE when it covers the step
%   from NODE to NODE + 1, because every window edge is a boundary.
[lo, hi, slot] = plan.windowNodes();
active = zeros(1, numel(plan.ColumnMap.Parameter));
covers = find(lo <= node & hi >= node + 1);
for j = covers
    if active(slot(j)) == 0
        active(slot(j)) = j;
    end
end
end

% =========================================================================
function [state, closed, dyn] = iSwitchWindows(state, closed, dyn, plan, node)
%ISWITCHWINDOWS Store the windows closing at NODE and clear the ones opening.
map = plan.ColumnMap;
[~, hi] = plan.windowNodes();
current = dyn.Source.Active;
next = iActiveAt(plan, node);
phiCols = [map.PhiR, map.PhiV];
Phi = [state.R(:, phiCols); state.V(:, phiCols)];
t = plan.Grid.offset(node);
for k = 1:numel(map.Parameter)
    col = map.Parameter(k);
    j = current(k);
    if j > 0 && hi(j) == node
        closed.Parameter(end + 1) = j;
        closed.Node(end + 1) = node;
        closed.Time(end + 1) = t;
        closed.S(:, end + 1) = [state.R(:, col); state.V(:, col)];
        closed.Phi(:, :, end + 1) = Phi;
        closed.Cond(end + 1) = cond(Phi);
    end
    if next(k) > 0 && next(k) ~= j
        state.R(:, col) = 0;
        state.V(:, col) = 0;
        % ITS TABLE IS ZERO TOO: the parameter did not act before. A restart
        % rebuilds it; a "kink" corrects what is there, which must not be the
        % previous parameter's (decision D-334).
        rows = (col - 1) * state.n + (1:state.n);
        state.Aw(rows, :) = 0;
        for f = ["sum", "comp"]
            state.sHalf.(f)(:, col) = 0;
            state.S.(f)(:, col) = 0;
        end
    end
end
dyn = dyn.withSource(dyn.Source.withActive(next));
end

% =========================================================================
function closed = iNoClosed(plan)
%INOCLOSED The empty record of closed windows, shaped for this run.
twoN = 2 * plan.ColumnMap.StateSize;
closed = struct('Parameter', zeros(1, 0), 'Node', zeros(1, 0), ...
    'Time', zeros(1, 0), 'S', zeros(twoN, 0), 'Phi', zeros(twoN, twoN, 0), ...
    'Cond', zeros(1, 0));
end

% =========================================================================
function dyn = iSideBind(dyn, grid, openNode, closeNode, breakNodes, breakModes)
%ISIDEBIND Bind the segment's own side of any breakpoint at its ends.
%   A node counts only when it is a DECLARED RESTART: an "interpolate"
%   breakpoint says the acceleration is continuous there, so both sides agree
%   and there is nothing to choose between.
%   INPUTS   dyn         gjToolbox.Dynamics [1x1]
%            grid        gjToolbox.Grid [1x1]
%            openNode    double [1x1]  this segment's first node
%            closeNode   double [1x1]  this segment's last node
%            breakNodes  double [1xB]  declared breakpoint nodes
%            breakModes  string [1xB]  their reseed modes
%   OUTPUTS  dyn         gjToolbox.Dynamics [1x1]
tOpen = iRestartTime(grid, openNode, breakNodes, breakModes);
tClose = iRestartTime(grid, closeNode, breakNodes, breakModes);
% THE SIDE IS TAKEN ALONG THE STEP: a backward arc's closing segment lies at
% later times (decision D-261).
dyn = dyn.withBreakpointSides(tOpen, tClose, sign(grid.Step));
end

% -------------------------------------------------------------------------
function t = iRestartTime(grid, node, breakNodes, breakModes)
%IRESTARTTIME The node's time when it is a declared restart, else NaN.
t = NaN;
if isempty(breakNodes) || isempty(node)
    return
end
if any(breakModes(breakNodes == node) == "restart")
    t = grid.offset(node);
end
end

% -------------------------------------------------------------------------
function node = iNextBoundary(boundaries, b)
%INEXTBOUNDARY The boundary closing the segment after this one.
if b < numel(boundaries)
    node = boundaries(b + 1);
else
    node = [];
end
end

% -------------------------------------------------------------------------
function mode = iModeAt(node, breakNodes, breakModes)
%IMODEAT The reseed a boundary gets: its breakpoint's, read by node.
%   "carry" for a boundary no breakpoint is at, which is the end of the arc.
%
%   "interpolate" IS CARRIED, because this run has one grid and one step.
%   The interpolating reseed evaluates the old interpolant at the new
%   stencil's nodes; at an unchanged step those are the stored nodes, the
%   interpolant returns the stored states there, and the model returns the
%   accelerations the table already holds. Measured, it lands within 1e-8 m
%   of carrying and spends M evaluations to do it (decision D-163).
mode = "carry";
if any(breakModes(breakNodes == node) == "restart")
    mode = "restart";
elseif any(breakModes(breakNodes == node) == "kink")
    mode = "kink";
end
end

% =========================================================================
function monitor = iMonitor(monitor, span, C, opts, dropLast)
%IMONITOR Examine every node a collected span reports for an undeclared jump.
%   The rows carried from the last span are at most M-1, so every window
%   examined here ends at a node of THIS span and none is examined twice. A
%   run of consecutive flagged windows is one discontinuity, timed at the
%   node its first window ends at (decision D-193).
if isempty(monitor)
    monitor = struct('Rows', [], 'RowTimes', zeros(1, 0), 'History', ...
        zeros(1, 0), 'InRun', false, 'Flagged', 0, 'Times', zeros(1, 0));
end
if ~opts.SmoothnessMonitor || isempty(span.Nodes)
    return
end
n = size(span.A, 1);
A = reshape(span.A(:, 1, :), n, []);
T = reshape(span.T, 1, []);
if dropLast
    A = A(:, 1:end - 1);
    T = T(1:end - 1);
end
rows = [reshape(monitor.Rows, n, []), A];
times = [monitor.RowTimes, T];
M = C.M;
if ~isempty(T) && size(rows, 2) >= M
    flag = gjToolbox.internal.coreSmoothness(rows, C, monitor.History);
    suspect = flag.SuspectDiscontinuity;
    onset = suspect & ~[monitor.InRun, suspect(1:end - 1)];
    ends = times(M:end);
    monitor.Flagged = monitor.Flagged + nnz(onset);
    monitor.Times = [monitor.Times, ends(onset)];
    monitor.InRun = suspect(end);
    monitor.History = flag.History;
end
keep = max(1, size(rows, 2) - M + 2):size(rows, 2);
monitor.Rows = rows(:, keep);
monitor.RowTimes = times(keep);
end

% =========================================================================
function monitor = iMonitorRestart(monitor)
%IMONITORRESTART A declared restart: new rows, the same history.
%   A window never holds accelerations from both sides of a restart, so a
%   declared discontinuity is never a suspect; the history of values runs
%   on, because the smooth level of the highest difference does not change
%   at a declared boundary (decision D-193).
monitor.Rows = [];
monitor.RowTimes = zeros(1, 0);
monitor.InRun = false;
end

% =========================================================================
function [tail, output] = iAnswer(tail, span, output, plan, C, restarts)
%IANSWER Answer every output time whose stencil the rows now held contain.
%   A QUERY IS ANSWERED ONCE, as soon as the M nodes ending at its base node
%   have been collected - eval's rule, D-62 - and never re-answered from a
%   later window. The base node is bounded by the ARC's first node and its
%   planned last, exactly as eval bounds it by the stored ones, so a run that
%   keeps its history answers here what eval answers afterwards, to the bit.
%   A time past a terminal event never gets its rows, and is not output
%   (decision D-190).
if isempty(span.Nodes)
    return
end
n = size(span.R, 1);
rows = @(X) reshape(X(:, 1, :), n, []).';
if isempty(tail)
    tail = struct('First', span.Nodes(1), 'Nodes', zeros(0, 1), ...
        'R', zeros(0, n), 'V', zeros(0, n), 'A', zeros(0, n));
end
nodes = [tail.Nodes; reshape(span.Nodes, [], 1)];
R = [tail.R; rows(span.R)];
V = [tail.V; rows(span.V)];
A = [tail.A; rows(span.A)];
grid = plan.Grid;
M = C.M;
pending = find(~output.Done);
if ~isempty(pending)
    k = grid.indexOf(output.T(pending).');
    base = gjToolbox.Solution.baseNode(k, M, tail.First, grid.N, restarts.Node);
    ready = base <= nodes(end) & base - M + 1 >= nodes(1);
    if any(ready)
        idx = pending(ready);
        [r, v, a] = gjToolbox.Solution.interpolateRows(grid, C, nodes, R, ...
            V, A, output.T(idx).', tail.First, grid.N, restarts);
        output.R(idx, :) = r;
        output.V(idx, :) = v;
        output.A(idx, :) = a;
        output.Done(idx) = true;
    end
end
keep = max(1, numel(nodes) - M + 2):numel(nodes);
tail.Nodes = nodes(keep);
tail.R = R(keep, :);
tail.V = V(keep, :);
tail.A = A(keep, :);
end

% =========================================================================
function history = iCollect(history, out, plan)
%ICOLLECT Add one span's history, keeping only what the plan stores.
%   THE OUTPUT POLICY IS APPLIED HERE, SPAN BY SPAN (decision D-178), by
%   gjToolbox.Plan.stored - so what is carried from one span to the next is
%   the stored history and not the arc's, and the Solution is built from it
%   with no second selection. HISTORY is one element per span, joined once by
%   iJoin at the end of the run: appending to one array copied everything held
%   so far at every span, 35 per cent of a run of 60 windows. The rule is
%   asked about the new rows behind the last one held: rows already kept stay
%   kept for "all", "nodes" and an index vector; "final" keeps only the
%   newest, and then the held one goes.
%   The stepper's buffer for the span in hand is still full - that is the
%   owed peak-memory item of 5a.3m, not something this function can see.
held = zeros(1, 0);
for k = numel(history):-1:1
    if ~isempty(history(k).Nodes)
        held = history(k).Nodes(end);
        break
    end
end
[rows, columns] = plan.stored([held, reshape(out.Nodes, 1, [])]);
if ~isempty(held) && ~rows(1)
    history = history([]);
end
take = rows(numel(held) + 1:end);
if columns
    width = ':';
else
    width = 1;
end
history(end + 1) = struct('T', reshape(out.T(take), [], 1), ...
    'R', out.R(:, width, take), 'V', out.V(:, width, take), ...
    'A', out.A(:, width, take), 'Nodes', reshape(out.Nodes(take), [], 1));
end

% =========================================================================
function joined = iJoin(history)
%IJOIN The spans iCollect kept, as one history: the same rows in order.
joined = struct('T', vertcat(history.T), 'R', cat(3, history.R), ...
    'V', cat(3, history.V), 'A', cat(3, history.A), ...
    'Nodes', vertcat(history.Nodes));
end

% =========================================================================
function [evt, scan, stop] = iLocate(evt, scan, userFcn, encke, state, span, ...
    C, grid)
%ILOCATE Events over one stretch of the arc, reported in totals (D-153).
%   SPAN is read against STATE - stepped from it, or inside its stencil -
%   and SCAN carries the event values of the last node examined, so the
%   sequence runs unbroken across spans, reseeds and rectifications.
[te, ye, ie, stop, ~, scan] = gjToolbox.internal.coreEvents( ...
    gjToolbox.EnckeSource.eventHook(encke, userFcn), state, C, grid, ...
    Span = span, Scan = scan);
if ~isempty(encke) && ~isempty(te)
    [ye.R, ye.V] = encke.toTotal(ye.R, ye.V, [], te(:).');
end
evt = iAddEvents(evt, te, ye, ie);
end

% =========================================================================
function span = iStencilSpan(stencil, keep)
%ISTENCILSPAN The KEEP nodes of a startup or restart stencil, as a span.
span = struct('Nodes', stencil.Nodes(keep), ...
    'R', stencil.R(:, :, keep), ...
    'V', stencil.V(:, :, keep), ...
    'A', stencil.A(:, :, keep));
end

% =========================================================================
function restarts = iAddRestart(restarts, stencil, node, grid, encke)
%IADDRESTART Record a restart node and the acceleration on the side it opens.
%   The restart's stencil starts AT the node, evaluated on the opening side
%   (D-261), so its row there is the opening side's acceleration; the arc's
%   row at that node is the closing segment's. Encke stencils are deviations
%   and are recorded as totals, like every other reported row (D-262).
here = stencil.Nodes == node;
if ~any(here)
    return
end
span = iStencilSpan(stencil, here);
if ~isempty(encke)
    [span.R, span.V, span.A] = encke.toTotal(span.R, span.V, span.A, ...
        grid.offset(node));
end
restarts.Node(end + 1, 1) = node;
restarts.A(end + 1, :) = span.A(:, 1, 1).';
end

% =========================================================================
function evt = iAddEvents(evt, te, ye, ie)
%IADDEVENTS Append the located events to the record.
if isempty(te)
    return
end
evt.T = [evt.T, te];
evt.R = cat(3, evt.R, ye.R);
evt.V = cat(3, evt.V, ye.V);
evt.Index = [evt.Index, ie];
end

% =========================================================================
function sol = iAssemble(plan, state, history, evt, diagnostics, C, opts, ...
    dyn, n, closed, output, restarts)
%IASSEMBLE Build the Solution, storing the Plan inside it.
map = plan.ColumnMap;

% The trajectory is column 1. The stepper reports what it PRODUCED, so the
% history starts at the node after the startup rather than at node 0.
Rtraj = reshape(history.R(:, 1, :), n, []).';
Vtraj = reshape(history.V(:, 1, :), n, []).';
Atraj = reshape(history.A(:, 1, :), n, []).';
T = history.T;
nodes = history.Nodes;

% THE HISTORY IS ALREADY THE STORED ONE (decision D-178): iCollect applied the
% plan's output policy as it went, so nothing is selected a second time here.
[~, columns] = plan.stored(reshape(nodes, 1, []));
if columns
    Y = history.R;
    Yv = history.V;
else
    Y = [];
    Yv = [];
end

% THE RING BUFFER TRAVELS AS IT IS, ROTATION INCLUDED. The canonical
% oldest-first window below is what a caller reads and what the seeded
% startup validates; it is NOT enough to resume from. The stepper contracts
% the window with a matrix product whose term order follows the CURRENT
% rotation, and the last bit of a sum is order-dependent - so a resume that
% rebuilt the buffer canonically reproduced the long arc to one ulp and no
% further. Aw and Slot come across verbatim so the arithmetic is identical.
%
% AND IT SAYS WHICH FORMULATION PRODUCED IT. gjToolbox.altStormerCowell
% returns the same Solution type with a window that carries NO sums; without
% the marker, restart() would hand that window to this kernel and resume an
% arc nobody computed. Decision D-87.
window = state.Aw(:, mod(state.Slot + (0:state.M - 1), state.M) + 1);
sums = struct('Formulation', "summed", 'sHalf', state.sHalf, 'S', state.S, ...
    'A', reshape(window, state.n, state.m, state.M), 'Node', state.Node, ...
    'Aw', state.Aw, 'Slot', state.Slot, 'R', state.R, 'V', state.V);

sol = gjToolbox.Solution(struct( ...
    'Grid', plan.Grid, ...
    'T', T, ...
    'Nodes', nodes, ...
    'R', Rtraj, ...
    'V', Vtraj, ...
    'A', Atraj, ...
    'RColumns', Y, ...
    'VColumns', Yv, ...
    'ColumnMap', map, ...
    'Sums', sums, ...
    'Coefficients', struct('Order', C.order, 'M', C.M, ...
        'Nodes', C.nodes, 'Source', "gjToolbox.coeffData"), ...
    'Options', opts, ...
    'Plan', plan, ...
    'Dynamics', dyn.snapshot(), ...
    'Diagnostics', diagnostics, ...
    'ClosedWindows', closed, ...
    'Output', struct('T', output.T(output.Done), ...
        'R', output.R(output.Done, :), 'V', output.V(output.Done, :), ...
        'A', output.A(output.Done, :)), ...
    'Restarts', restarts, ...
    'Events', evt));
end
