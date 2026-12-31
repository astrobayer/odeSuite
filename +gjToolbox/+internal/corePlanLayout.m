function plan = corePlanLayout(dyn, grid, opts)
%COREPLANLAYOUT Stage 2 of planning: columns, breakpoints, output, budget.
%   Runs AFTER the force model has been prepared, because the parameter
%   count is a property of the arc and does not exist until then.
%
%   IT REFUSES AN UNPREPARED SOURCE, and that single check is what makes the
%   three-phase lifecycle unskippable rather than merely documented. A model
%   that built its interpolants lazily on the first accel() would otherwise
%   work, slowly, wrongly budgeted, and unnoticed.
%
%   WHERE 288 DECLARED PARAMETERS BECOME ABOUT THREE CARRIED ONES. A
%   sensitivity column is identically zero before its bucket opens and is
%   transported by the state transition matrix after it closes, so only the
%   OPEN ones are carried. The activation schedule records which column
%   serves which parameter and over what window, so gjToolbox.Solution can
%   reconstruct the closed ones. For a one-day arc with 15-minute buckets
%   and three components that is 1 + 6 + 3 = 10 columns instead of 295.
%
%   SYNTAX
%     plan = gjToolbox.internal.corePlanLayout(dyn, grid, opts)
%
%   INPUTS
%     dyn   gjToolbox.Dynamics [1 x 1]  PREPARED.
%     grid  gjToolbox.Grid [1 x 1]      From stage 1.
%     opts  gjToolbox.Options [1 x 1]
%
%   OUTPUTS
%     plan  gjToolbox.Plan [1 x 1]
%
%   ERRORS
%     gjToolbox:plan:sourceNotPrepared  DYN's source has not been prepared.
%     gjToolbox:plan:breakpointOffNode  A prepared source returned a
%                                       breakpoint inside the arc that is
%                                       off a node, or one that is not
%                                       finite, or a parameter window whose
%                                       edge is off a node.
%     gjToolbox:plan:windowEdge         A carried sensitivity's window edge
%                                       lies where no column can change: at
%                                       or before the startup's last node,
%                                       or within a restart's stencil of the
%                                       boundary before it (decision D-187).
%     gjToolbox:plan:restartSpacing     A restart's stencil, nodes b to
%                                       b+M-1, does not fit before the next
%                                       boundary or the arc's last node.
%                                       Raised before any force evaluation
%                                       (decision D-281).
%     gjToolbox:plan:restartInStartup   A declared restart lies after the
%                                       arc's first node and at or before
%                                       the startup's last, where the
%                                       startup steps over it (D-299).
%     gjToolbox:plan:breakpointKind     A prepared source's
%                                       BreakpointKinds do not describe
%                                       its Breakpoints: wrong length, or
%                                       a kind that is none of "restart",
%                                       "interpolate" and "kink", or "kink"
%                                       without a kinkChange().
%     gjToolbox:plan:native             DYN is bound natively and the run
%                                       asks for something the C arc cannot
%                                       honour: Variational other than
%                                       "none" from a source that declares
%                                       no NativeGradient (D-238), an
%                                       OutputFcn, CorrectorIters "auto", or
%                                       a Budget with a finite MaxEvals.
%                                       Raised before any force evaluation,
%                                       naming every one at once (decision
%                                       D-134).
%     gjToolbox:plan:gradient           Variational without a gradient.
%     gjToolbox:plan:outputTimes        An output time is outside the span,
%                                       or is not finite (decision D-283).
%     gjToolbox:plan:outputSelection    An OutputSelection index vector
%                                       names a node beyond the arc's last,
%                                       N. Raised before any force
%                                       evaluation (decision D-178).
%     gjToolbox:plan:budget             The prediction exceeds
%                                       opts.MaxForceEvals, with the
%                                       breakdown by phase.
%
%   ALGORITHM
%     The reseed mode per boundary is chosen HERE, and travels with the
%     breakpoint through de-duplication and sorting. A step-size change
%     with a continuous model gets "interpolate"; a label change gets
%     "carry"; a model-declared boundary gets whatever the source's
%     BreakpointKinds says it is, defaulting to "restart" when the source
%     says nothing. gjToolbox.internal.coreReseed must never guess, because guessing
%     means guessing whether the force model is continuous, which only the
%     model knows - and that is also why an unstated kind reads as the
%     conservative one rather than the cheap one.
%
%     A CARRIED SENSITIVITY'S WINDOW EDGE IS A RESTART. When the run carries
%     parameter columns, every ActiveFrom and ActiveTo strictly inside the
%     span becomes a breakpoint of origin "parameter": a column's forcing
%     switches there, and a reused column changes parameter there, and a
%     table carried across either is a polynomial fitted through a step. A
%     model breakpoint at the same node keeps its origin and becomes a
%     restart (decision D-187), except a "kink": its source declares that no
%     forcing jumps there, and kinkChange answers for every parameter (D-334).
%     A kink obeys the placement rules of a restart.
%
%     A SOURCE'S BREAKPOINTS OUTSIDE THE ARC ARE DROPPED, before and after
%     it alike; those at nodes 0..N are kept, the ends included, because the
%     side a segment evaluates on there is read from them. A source may
%     declare a whole day's bucket edges and be run over any arc inside the
%     day (decision D-279).
%
%     A RESTART MUST FIT ITS STENCIL. It reports nodes b to b+M-1, so the
%     next boundary and the arc's last node must lie at b+M-1 or later; a
%     run that could not honour that is refused here rather than mid-arc
%     (decision D-281).
%
%     WHERE A BREAKPOINT IS DECLARED TWICE, once by the grid and once by
%     the source, the grid's entry survives the de-duplication and the
%     boundary is an "interpolate" - as it was before kinds existed. A
%     source that needs a restart there must not place its breakpoint on a
%     segment boundary.
%
%     THE BUDGET PREDICTION IS AN ARITHMETIC IDENTITY, not a fit: startup
%     plus (1 + correctorIters) per step plus one startup per restart, and
%     nothing for an "interpolate" boundary, which the driver carries at an
%     unchanged step (decision D-163). It
%     is checked against the measured count in tPlan, where P-46 asks for
%     five per cent. It is the same identity for both engines, because the
%     native step charges exactly what the MATLAB one does.
%
%     THE ENGINE IS DECIDED HERE, PER RUN AND NEVER PER SPAN: "native"
%     exactly when DYN's resolved binding is "native", "matlab" otherwise.
%     There is no fallback. A native run whose options need something only
%     the MATLAB kernel does is refused, not quietly stepped in MATLAB,
%     because a run whose engine depended on an option nobody connected to
%     it would be the thing a Plan exists to prevent (decision D-134).
%
%   EXAMPLE
%     opts = gjToolbox.Options(Order = 8, Step = 60);
%     dyn = gjToolbox.Dynamics(gjToolbox.referenceTwoBody());
%     [grid, ctx] = gjToolbox.internal.corePlanGrid([0 86400], opts, 3);
%     dyn = dyn.prepare(ctx);                % stage 2 needs it prepared
%     plan = gjToolbox.internal.corePlanLayout(dyn, grid, opts);
%     plan.BudgetEstimate.Total              % 2958
%
%   REFERENCES
%     (none) This function implements no published algorithm.
%
%   See also GJTOOLBOX.INTERNAL.COREPLAN, GJTOOLBOX.PLAN, GJTOOLBOX.INTERNAL.CORERESEED.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-10 19:30 UTC by Claude Opus 5 (Anthropic).

arguments
    dyn (1, 1) gjToolbox.Dynamics
    grid (1, 1) gjToolbox.Grid
    opts (1, 1) gjToolbox.Options
end

if ~dyn.Source.IsPrepared
    error('gjToolbox:plan:sourceNotPrepared', ...
        ['%s has not been prepared. The parameter count is a property ' ...
         'of the ARC and does not exist until prepare() has seen the ' ...
         'grid, so the column layout cannot be decided before then. This ' ...
         'refusal is what makes the lifecycle unskippable rather than ' ...
         'merely documented.'], class(dyn.Source));
end

n = dyn.StateSize;
spec = dyn.Source.ParameterSpec;
if isempty(spec)
    spec = gjToolbox.DynamicsSource.emptySpec();
end

% ---- breakpoints, with their origins -------------------------------------
breaks = iBreakpoints(dyn, grid, opts, spec);

% ---- the engine, and what it cannot honour -------------------------------
% BEFORE the gradient check, deliberately: a native run asking for the state
% transition matrix is refused for being native, which is the defect, and
% not for lacking a gradient, which would send the caller to fix the wrong
% thing.
engine = iEngine(dyn, opts);

% ---- columns and the activation schedule ---------------------------------
if opts.Variational ~= "none" && ~dyn.HasGradient
    error('gjToolbox:plan:gradient', ...
        ['Variational = "%s" needs partial derivatives and %s has none. ' ...
         'Give the source an analytic gradient (the primary path, ' ...
         'decision Q2), or construct the dynamics with ' ...
         'FiniteDifferenceFallback = true and accept about 1e-8 relative ' ...
         'on the state transition matrix.'], opts.Variational, ...
        class(dyn.Source));
end
[map, schedule] = iColumns(n, spec, opts, grid);

% ---- output policy -------------------------------------------------------
policy = iOutputPolicy(grid, opts);

% ---- budget and memory ---------------------------------------------------
budget = iBudget(grid, opts, breaks, map);
memory = iMemory(n, map, policy, opts.Order);

if budget.Total > opts.MaxForceEvals
    error('gjToolbox:plan:budget', ...
        ['The run is predicted to need %d force evaluations against a ' ...
         'ceiling of %g. Breakdown: startup %d, predictor %d, corrector ' ...
         '%d, restarts %d. Raise MaxForceEvals, or change the step, the ' ...
         'order or the number of restarts - whichever the breakdown says ' ...
         'is eating it.'], budget.Total, opts.MaxForceEvals, ...
        budget.Startup, budget.Predictor, budget.Corrector, budget.Restart);
end

plan = gjToolbox.Plan(struct( ...
    'Grid', grid, ...
    'Segments', grid.Segments, ...
    'Breakpoints', breaks, ...
    'ColumnMap', map, ...
    'ActivationSchedule', schedule, ...
    'OutputPolicy', policy, ...
    'BudgetEstimate', budget, ...
    'MemoryEstimate', memory, ...
    'Order', opts.Order, ...
    'StartupMode', opts.Startup, ...
    'Engine', engine));
end

% =========================================================================
function engine = iEngine(dyn, opts)
%IENGINE "native" or "matlab", with every refusal the native arc owes.
%   ALL OF THEM AT ONCE. A caller who removed an OutputFcn only to be told
%   about the Budget ceiling on the next attempt would pay for the plan twice
%   to learn what one message could have said.
if dyn.Binding ~= "native"
    engine = "matlab";
    return
end
why = strings(0, 1);
if opts.Variational ~= "none" && ~dyn.Source.declaresNativeGradient()
    why(end + 1) = sprintf(['Variational = "%s": the transition columns ' ...
        'are advanced natively only from a NativeGradient, and %s ' ...
        'declares none (declaresNativeGradient, D-238)'], opts.Variational, ...
        class(dyn.Source));
end
if ~isempty(opts.OutputFcn)
    why(end + 1) = ['an OutputFcn: it is one MATLAB call per step, the ' ...
        'round trip decision D-74 measured as costing more than the port ' ...
        'saves'];
end
if (isstring(opts.CorrectorIters) || ischar(opts.CorrectorIters)) && ...
        strcmpi(string(opts.CorrectorIters), "auto")
    why(end + 1) = ['CorrectorIters = "auto": it decides inside the step ' ...
        'whether to iterate again, and the C arc takes a fixed count - ' ...
        'give 1 for PECE or 2 for PECEC'];
end
if isfinite(dyn.Budget.MaxEvals)
    why(end + 1) = sprintf(['a Budget ceiling of %g: it is enforced per ' ...
        'evaluation and a native span is charged when it returns, so it ' ...
        'would be checked after it had been spent - Options.MaxForceEvals ' ...
        'is checked by this plan before anything is spent'], ...
        dyn.Budget.MaxEvals);
end
if ~isempty(why)
    error('gjToolbox:plan:native', ...
        ['%s is bound natively, and the native stepping engine cannot ' ...
         'honour %s. The run has not started. Remove %s, or build the ' ...
         'dynamics with Binding = "auto" to step this run in MATLAB.'], ...
        class(dyn.Source), strjoin(why, "; nor "), ...
        gjToolbox.internal.ternary(isscalar(why), "it", "them"));
end
engine = "native";
end

% =========================================================================
function T = iBreakpoints(dyn, grid, opts, spec)
%IBREAKPOINTS Merge, sort, de-duplicate, and keep the ORIGIN of each.
modelBreaks = dyn.Source.Breakpoints(:).';
inArc = true(1, numel(modelBreaks));
if ~isempty(modelBreaks)
    % NODES ARE COUNTED FROM THE GRID'S ORIGIN. A source's breakpoints are
    % times on the caller's axis, like everything it was prepared with, so
    % dividing them by the step alone would count from zero instead (D-159).
    k = grid.indexOf(modelBreaks);
    % ONLY THE ARC'S OWN NODES, 0..N, ARE ITS BOUNDARIES (decision D-279). A
    % breakpoint beyond the last node became a boundary the stepper ran to,
    % so a [0 5400] arc with one declared at 9000 s integrated to 9000 s; one
    % before node 0 was dropped. Both are now dropped, by the same rule: a
    % source may declare a whole day's bucket edges and be run over any arc
    % inside the day, and an edge the arc never reaches says nothing about
    % it. The ends themselves stay, because the side a segment evaluates on
    % at node 0 or N is read from them (decision D-218). The allowance is
    % the off-node tolerance below: one test, one tolerance.
    inArc = k >= -iOffNodeTol() & k <= grid.N + iOffNodeTol();
    % NOT A TIME AT ALL. NaN compares false with everything, so it would be
    % neither inside nor off a node; it is a defect in the source.
    offNode = ~isfinite(k) | (inArc & abs(k - round(k)) > iOffNodeTol());
    if any(offNode)
        error('gjToolbox:plan:breakpointOffNode', ...
            ['%s returned a breakpoint at %.17g s, which is %.6g steps ' ...
             'and not a node. The source was GIVEN the grid in its ' ...
             'prepare context, so it can see the nodes; an off-node ' ...
             'breakpoint is a defect in the source rather than something ' ...
             'to snap.'], class(dyn.Source), ...
            modelBreaks(find(offNode, 1)), k(find(offNode, 1)));
    end
end

% AFTER the off-node check, deliberately. A source that is wrong about
% both wants to hear about the breakpoint before it hears about the label.
% And on the source's WHOLE list: the kinds are positional, so they are
% validated against every breakpoint it declared and filtered with them.
modelKinds = iKinds(dyn.Source, modelBreaks);
modelBreaks = modelBreaks(inArc);
modelKinds = modelKinds(inArc);

gridBreaks = grid.Breakpoints(:).';
time = [gridBreaks, modelBreaks];
origin = [repmat("segment", 1, numel(gridBreaks)), ...
    repmat("model", 1, numel(modelBreaks))];

% THE MODE IS CHOSEN HERE, and it travels with its breakpoint through the
% de-duplication and the sort (rule R2). Deciding it afterwards from the
% ORIGIN alone was right while every model breakpoint meant the same thing;
% it stopped being right when a source gained the vocabulary to say that a
% boundary of its own is continuous. gjToolbox.internal.coreReseed must still never
% guess: guessing means guessing whether the force model is continuous,
% which only the model knows.
mode = [repmat("interpolate", 1, numel(gridBreaks)), modelKinds];

[time, keep] = unique(time, 'stable');
origin = origin(keep);
mode = mode(keep);

% THE EDGES OF THE CARRIED SENSITIVITIES' WINDOWS, AFTER the source's own
% breakpoints so that a source's boundary keeps its origin. They are matched
% by NODE, not by time: two doubles naming one node can differ by an ulp.
[edges, edgeNodes] = iWindowEdges(dyn, grid, opts, spec);
if ~isempty(edges)
    nodes = round(grid.indexOf(time));
    shared = ismember(nodes, edgeNodes);
    % A "kink" STAYS ONE AT AN EDGE: its source declared that no sensitivity's
    % forcing jumps there, and kinkChange answers for every parameter (D-334).
    mode(shared & mode ~= "kink") = "restart";
    fresh = ~ismember(edgeNodes, nodes);
    time = [time, edges(fresh)];
    origin = [origin, repmat("parameter", 1, nnz(fresh))];
    mode = [mode, repmat("restart", 1, nnz(fresh))];
end

[time, orderIdx] = sort(time);
origin = origin(orderIdx);
mode = mode(orderIdx);

if ~isempty(edges)
    iCheckEdges(edgeNodes, round(grid.indexOf(time)), mode, grid, opts);
end

if opts.Startup == "seeded"
    mode(:) = "carry";
else
    iCheckRestarts(round(grid.indexOf(time)), mode, grid, opts);
end

T = table(time(:), origin(:), mode(:), 'VariableNames', ...
    {'Time', 'Origin', 'ReseedMode'});
end

% =========================================================================
function tol = iOffNodeTol()
%IOFFNODETOL How far from a whole node index a time may lie, in steps.
%   One tolerance for every "is this on a node" test of the planner: a
%   source's breakpoints and its parameter windows' edges.
tol = 1e-9;
end

% =========================================================================
function [edges, nodes] = iWindowEdges(dyn, grid, opts, spec)
%IWINDOWEDGES The window edges of a run that carries sensitivities.
%   STRICTLY INSIDE THE SPAN: an edge at the arc's start is where the columns
%   start from zero anyway, and one at its end switches nothing that runs.
edges = zeros(1, 0);
nodes = zeros(1, 0);
if ~contains(opts.Variational, "params") || spec.Count == 0
    return
end
ends = sort(grid.span());
stamps = [spec.ActiveFrom(:).', spec.ActiveTo(:).'];
inside = isfinite(stamps) & stamps > ends(1) & stamps < ends(2);
edges = unique(stamps(inside));
if isempty(edges)
    return
end
k = grid.indexOf(edges);
offNode = abs(k - round(k)) > iOffNodeTol();
if any(offNode)
    error('gjToolbox:plan:breakpointOffNode', ...
        ['%s declared a parameter window with an edge at %.17g s, which is ' ...
         '%.6g steps and not a node. A carried sensitivity changes there, ' ...
         'and the table can restart only at a node; the source was GIVEN ' ...
         'the grid in its prepare context, so it can see the nodes.'], ...
        class(dyn.Source), edges(find(offNode, 1)), k(find(offNode, 1)));
end
[nodes, keep] = unique(round(k));
edges = edges(keep);
end

% =========================================================================
function iCheckEdges(edgeNodes, breakNodes, modes, grid, opts)
%ICHECKEDGES Every window edge must be a node where a column CAN change.
%   The driver switches columns at a boundary it reaches by stepping. The
%   startup reports nodes up to its stencil's top before the first boundary,
%   and a restart reports nodes up to M-1 past the boundary it restarted at,
%   so an edge inside either is stepped over and its column never switches
%   (decision D-187).
C = gjToolbox.coeffTables(opts.Order);
reached = iStartupReach(C, opts);
restarts = sort(breakNodes(modes == "restart"));
for e = edgeNodes
    before = restarts(restarts < e);
    limit = reached;
    if ~isempty(before)
        limit = max(limit, before(end) + C.M - 1);
    end
    if e <= limit
        error('gjToolbox:plan:windowEdge', ...
            ['A carried sensitivity''s window edge is at node %d (%.17g s), ' ...
             'and the run cannot switch a column there: nodes up to %d ' ...
             'are reported by the startup or by the restart before it, ' ...
             'which step over the edge. Space window edges more than %d ' ...
             'steps apart and past the startup, or use a smaller step.'], ...
            e, grid.offset(e), limit, C.M - 1);
    end
end
end

% =========================================================================
function reached = iStartupReach(C, opts)
%ISTARTUPREACH The last node the startup reports before the first boundary.
%   The driver drops every boundary at or before it (decision D-163).
switch opts.Startup
    case "centred"
        reached = max(C.nodes);
    case "onesided"
        reached = C.M - 1;
    otherwise
        reached = 0;
end
end

% =========================================================================
function iCheckRestarts(breakNodes, modes, grid, opts)
%ICHECKRESTARTS Every restart's stencil must fit before the next boundary.
%   A restart at node b re-runs a one-sided startup over nodes b..b+M-1 and
%   reports them, so the next boundary - of any kind, or the arc's last node
%   - must lie at b+M-1 or later. Closer to the end the run died mid-arc in
%   gjToolbox:startup:size; closer to the next boundary in
%   gjToolbox:step:node, whose message speaks of backward arcs. Either way
%   the force evaluations before it were paid for (decision D-281). One at the
%   last node rebuilds nothing and is not checked.
%
%   A RESTART INSIDE THE STARTUP'S REACH IS REFUSED, as a window edge there
%   is. The startup reports nodes up to its reach before the first boundary,
%   so the driver used to DROP such a restart and integrate its jump as if
%   the force were smooth - silently losing the order the declaration was
%   made to keep. One AT the arc's first node is kept: it rebuilds nothing,
%   and the side binding reads it (decisions D-261, D-279, D-299).
C = gjToolbox.coeffTables(opts.Order);
reached = iStartupReach(C, opts);
rebuilt = ismember(modes, ["restart", "kink"]);        % a kink obeys the same rules
inside = breakNodes(rebuilt & breakNodes > 0 & breakNodes <= reached);
if ~isempty(inside)
    b = min(inside);
    error('gjToolbox:plan:restartInStartup', ...
        ['A restart is declared at node %d (%.17g s), and the %s startup ' ...
         'reports every node up to %d before the run reaches a boundary, ' ...
         'so it would step over the restart and integrate the jump as if ' ...
         'the force were smooth. Start the arc at the restart, or after ' ...
         'node %d, or use a smaller step.'], ...
        b, grid.offset(b), opts.Startup, reached, reached);
end
nodes = reshape(unique(breakNodes), 1, []);
live = unique(breakNodes(rebuilt & breakNodes > reached & ...
    breakNodes < grid.N));
for b = reshape(live, 1, [])
    after = [nodes(nodes > b), grid.N];
    next = after(1);
    if next - b < C.M - 1
        if next == grid.N && ~ismember(grid.N, nodes)
            what = 'the arc''s last node';
        else
            what = 'the next boundary';
        end
        error('gjToolbox:plan:restartSpacing', ...
            ['A restart at node %d (%.17g s) rebuilds the difference table ' ...
             'over nodes %d to %d, and %s is node %d (%.17g s), inside ' ...
             'that stencil. The run has not started. Space restarts at ' ...
             'least %d steps from each other, from any other breakpoint and ' ...
             'from the end of the arc, or use a smaller step.'], ...
            b, grid.offset(b), b, b + C.M - 1, what, next, ...
            grid.offset(next), C.M - 1);
    end
end
end

% =========================================================================
function kinds = iKinds(src, breaks)
%IKINDS The source's declared reseed kind per breakpoint, validated.
%   EMPTY MEANS "restart" FOR EVERY ONE. That is the reading a source got
%   before the property existed, so every existing source keeps its plan
%   bit for bit; a source that wants the cheaper reseed has to say so.
kinds = string(src.BreakpointKinds(:).');
if isempty(kinds)
    kinds = repmat("restart", 1, numel(breaks));
    return
end
allowed = ["restart", "interpolate", "kink"];
bad = ~ismember(kinds, allowed);
if numel(kinds) ~= numel(breaks) || any(bad)
    if any(bad)
        detail = sprintf('kind "%s" is none of "%s", "%s" and "%s"', ...
            kinds(find(bad, 1)), allowed);
    else
        detail = sprintf( ...
            '%d kind(s) against %d breakpoint(s)', ...
            numel(kinds), numel(breaks));
    end
    error('gjToolbox:plan:breakpointKind', ...
        ['%s declares BreakpointKinds that do not describe its ' ...
         'Breakpoints: %s. The kinds are read POSITIONALLY, one per ' ...
         'breakpoint, so a list of the wrong length would silently ' ...
         'reseed the wrong boundary the cheap way - which produces a ' ...
         'trajectory, not an error. Leave the property empty to get ' ...
         '"restart" everywhere.'], class(src), detail);
end
if any(kinds == "kink") && ~src.declaresKinkChange()
    error('gjToolbox:plan:breakpointKind', ...
        ['%s declares a "kink" and no kinkChange(): the integrator corrects ' ...
         'its table with the change of the force formula, which only the ' ...
         'source knows. Implement kinkChange() and declaresKinkChange(), or ' ...
         'declare "restart".'], class(src));
end
end

% =========================================================================
function [map, schedule] = iColumns(n, spec, opts, grid)
%ICOLUMNS The column layout and the activation schedule.
wantStm = contains(opts.Variational, "stm");
wantParams = contains(opts.Variational, "params");

map = struct();
map.StateSize = n;
map.Mode = opts.Variational;
map.Trajectory = 1;
next = 2;
if wantStm
    map.PhiR = next:(next + n - 1);
    next = next + n;
    map.PhiV = next:(next + n - 1);
    next = next + n;
else
    map.PhiR = zeros(1, 0);
    map.PhiV = zeros(1, 0);
end

schedule = table('Size', [0 4], 'VariableTypes', ...
    {'double', 'double', 'double', 'double'}, 'VariableNames', ...
    {'Column', 'Parameter', 'ActiveFrom', 'ActiveTo'});

if ~wantParams || spec.Count == 0
    map.Parameter = zeros(1, 0);
    map.ParameterId = zeros(1, 0);
    map.Columns = next - 1;
    return
end

% THE MAXIMUM NUMBER SIMULTANEOUSLY OPEN, not the total. That is the whole
% saving: 288 declared parameters over a day with 15-minute buckets are
% never more than three open at once.
span = grid.span();
edges = unique([spec.ActiveFrom, spec.ActiveTo, span]);
edges = edges(isfinite(edges));
if isempty(edges)
    edges = span;
end
probe = (edges(1:end - 1) + edges(2:end)) / 2;
if isempty(probe)
    probe = mean(span);
end
openCount = zeros(1, numel(probe));
for k = 1:numel(probe)
    openCount(k) = sum(spec.ActiveFrom <= probe(k) & ...
        spec.ActiveTo >= probe(k));
end
carried = max([openCount, 1]);

map.Parameter = next:(next + carried - 1);
map.ParameterId = 1:carried;
map.Columns = next + carried - 1;

% The schedule says which column serves which parameter and when. A column
% is reused by the next parameter whose window opens after the previous one
% closed, which is what keeps the count at the maximum simultaneously open.
column = zeros(spec.Count, 1);
freeAt = -Inf(1, carried);
for j = 1:spec.Count
    slot = find(freeAt <= spec.ActiveFrom(j), 1);
    if isempty(slot)
        [~, slot] = min(freeAt);
    end
    column(j) = map.Parameter(slot);
    freeAt(slot) = spec.ActiveTo(j);
end
schedule = table(column, (1:spec.Count).', spec.ActiveFrom(:), ...
    spec.ActiveTo(:), 'VariableNames', ...
    {'Column', 'Parameter', 'ActiveFrom', 'ActiveTo'});
end

% =========================================================================
function policy = iOutputPolicy(grid, opts)
%IOUTPUTPOLICY Which nodes are stored and which times are interpolated.
%   AN INDEX VECTOR IS A LIST OF GRID NODES (decision D-178). gjToolbox.Options
%   has checked that it is non-negative integers, strictly increasing; whether
%   its nodes exist depends on the grid, so that is checked here, before the
%   switch below, which takes only the policy names.
selection = opts.OutputSelection;
if isnumeric(selection)
    nodes = reshape(double(selection), 1, []);
    selection = "index";
    if nodes(end) > grid.N
        error('gjToolbox:plan:outputSelection', ...
            ['OutputSelection names node %d, and this arc''s nodes are ' ...
             '0..%d (%d steps of %.17g s). An index vector lists grid ' ...
             'nodes, not times.'], nodes(end), grid.N, grid.N, grid.Step);
    end
elseif selection == "final"
    nodes = grid.N;
else
    % "all" and "nodes" both name every node; they differ in the columns.
    nodes = 0:grid.N;
end

times = opts.OutputTimes(:).';
if ~isempty(times)
    ends = sort(grid.span());
    tol = 4 * eps * max(abs(times), abs(grid.Step));
    % NOT FINITE IS OUTSIDE: NaN fails every comparison and Inf makes the
    % tolerance infinite, so neither was refused, and NaN was answered with
    % a row of NaN (decision D-283).
    outside = ~isfinite(times) | times < ends(1) - tol | times > ends(2) + tol;
    if any(outside)
        error('gjToolbox:plan:outputTimes', ...
            ['Output time %.17g s lies outside the span [%.17g %.17g]. ' ...
             'The solution says nothing there and will not pretend to.'], ...
            times(find(outside, 1)), ends(1), ends(2));
    end
end

policy = struct('Selection', string(selection), 'Nodes', nodes, ...
    'InterpolationTimes', times, 'HasOutputFcn', ~isempty(opts.OutputFcn));
end

% =========================================================================
function budget = iBudget(grid, opts, breaks, map)
%IBUDGET Predicted force evaluations by phase. An identity, not a fit.
order = opts.Order;
M = order + 1;
iters = opts.correctorEstimate();

% The startup: four per RK4 node either side, one per stencil node, and one
% per stencil node per iteration. The iteration count is the measured
% typical value rather than the cap, because the cap is a refusal threshold
% and not a prediction.
rk4Nodes = M - 1;
typicalIterations = 5;
startup = 4 * rk4Nodes + M * (1 + typicalIterations);

steps = grid.N - floor(order / 2) * (opts.Startup == "centred");
predictor = steps;
corrector = steps * iters;

% AN "interpolate" BOUNDARY COSTS NOTHING, because at an unchanged step - and a
% plan has one step - gjToolbox.propagate carries the table across it: the
% interpolant through the stored nodes is the stored window. Pricing it at
% M would charge for a reseed that is never run (decision D-163).
restarts = sum(breaks.ReseedMode == "restart");
% A "kink" COSTS M-1 PER PASS AND M-1 BEFORE THEM, and nothing where the source
% changes nothing: a run without sensitivities is priced as if it did (D-334).
kinks = sum(breaks.ReseedMode == "kink");
typicalPasses = 4;
restartCost = restarts * startup + kinks * (M - 1) * (1 + typicalPasses);

budget = struct( ...
    'Startup', startup, ...
    'Predictor', predictor, ...
    'Corrector', corrector, ...
    'Restart', restartCost, ...
    'Columns', map.Columns, ...
    'Total', startup + predictor + corrector + restartCost);
end

% =========================================================================
function memory = iMemory(n, map, policy, order)
%IMEMORY Predicted peak memory, in bytes.
%   The number a user needs before committing to a thirty-day run: at
%   h = 5 s over 30 days with m = 13 and everything kept, the history alone
%   is 174 MB, and finding that out from the operating system rather than
%   from a plan is the wrong way round.
%
%   Three arrays are kept per stored node - position, velocity and
%   acceleration - and the working state is the stencil plus a handful of
%   scratch copies. A policy that keeps no column history keeps one column
%   of them, and gjToolbox.Plan.storedBy is the rule that says which
%   (decision D-178), so "nodes" is priced as one column, not as "all".
bytesPerDouble = 8;
stored = numel(policy.Nodes);
[~, keepsColumns] = gjToolbox.Plan.storedBy(policy, policy.Nodes);
columns = map.Columns;
if ~keepsColumns
    columns = 1;
end
historyBytes = 3 * stored * n * columns * bytesPerDouble;
stateBytes = (order + 5) * n * map.Columns * bytesPerDouble;
% THE OUTPUT TIMES' ANSWERS: three arrays of n per time (decision D-190).
outputBytes = 3 * numel(policy.InterpolationTimes) * n * bytesPerDouble;
memory = struct('HistoryBytes', historyBytes, 'StateBytes', stateBytes, ...
    'OutputBytes', outputBytes, ...
    'TotalBytes', historyBytes + stateBytes + outputBytes);
end
