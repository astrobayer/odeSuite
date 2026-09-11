function sol = propagate(dyn, tspan, r0, v0, varargin)
%PROPAGATE THE entry point. Everything else is called by it or returned by it.
%   Precise orbit propagation by the doubly summed Gauss-Jackson method, for
%   GRACE-class precise orbit determination. Fixed step, exact constant
%   coefficients, two-part time, and a state transition matrix integrated by
%   the same kernel on the same grid.
%
%   FIVE RESPONSIBILITIES, because planning is a level of its own:
%     1 normalise the inputs - wrap a bare handle, build the options, coerce
%       r0 and v0 to columns;
%     2 call gjToolbox.corePlan, which builds the grid, PREPARES the force
%       model and returns the Plan; register release() with onCleanup at
%       once, so a throw mid-arc still tears the model down;
%     3 assemble the initial n-by-m state from the plan's column map,
%       wrapping the dynamics in gjToolbox.modelVariational when the plan
%       says so;
%     4 execute - startup or reseed as the plan dictates, step, locate
%       evt, collect;
%     5 assemble and return a gjToolbox.Solution, storing the Plan inside it.
%
%   IT DOES NO ARITHMETIC OF ITS OWN. No coefficients, no summation
%   recurrences, no interpolation formulae, no force evaluations. If this
%   file grows past about 250 lines excluding help, something in it belongs
%   in a kernel or in the planner.
%
%   WHAT IT GETS RIGHT THAT v1.8 DID NOT
%     An incommensurate span ERRORS at planning time, before any force
%     evaluation. v1.8 silently truncated the arc and then threw from the
%     dense-output routine after the whole integration had been paid for.
%     The first segment's startup mode is opts.Startup and every LATER
%     segment uses gjToolbox.coreReseed, never a fresh startup - v1.8 ran a
%     full ode113 startup at every boundary, 400 uncounted evaluations each.
%     opts.Startup is honoured for every formulation; v1.8 ignored it in the
%     summed path.
%     Backward propagation works throughout, as a NEGATIVE STEP.
%     Warnings are collected into Diagnostics.Warnings AND issued, so a
%     non-interactive run leaves a record.
%
%   SYNTAX
%     sol = gjToolbox.propagate(dyn, tspan, r0, v0)
%     sol = gjToolbox.propagate(dyn, tspan, r0, v0, h)
%     sol = gjToolbox.propagate(dyn, tspan, r0, v0, opts)
%     sol = gjToolbox.propagate(accelFcn, tspan, r0, v0, ...)
%
%   INPUTS
%     dyn    gjToolbox.Dynamics | gjToolbox.DynamicsSource | function_handle
%            The model. A bare @(t, r, v) is wrapped with no ceremony.
%     tspan  double [1 x 2]  Offsets in seconds from opts.Epoch.
%     r0     double [n x 1]  Initial position, m.
%     v0     double [n x 1]  Initial velocity, m/s.
%     h      double [1 x 1]  Step size, s. A shorthand for
%                            gjToolbox.Options(Step = h).
%     opts   gjToolbox.Options [1 x 1]  The full option set.
%     Resume struct [1 x 1]  Stored sums from a previous solution, for an
%                            exact continuation. Set by
%                            gjToolbox.Solution.restart; not for direct use.
%
%   OUTPUTS
%     sol  gjToolbox.Solution [1 x 1]
%
%   ERRORS
%     gjToolbox:propagate:state         r0 and v0 disagree in size.
%     gjToolbox:grid:incommensurate     Raised by the planner, before any
%                                       force evaluation.
%     gjToolbox:plan:budget             The predicted cost exceeds
%                                       opts.MaxForceEvals.
%     gjToolbox:startup:noConvergence   The step is outside the method's
%                                       contraction region.
%     Every identifier gjToolbox.corePlan, gjToolbox.coreStartup,
%     gjToolbox.coreStep, gjToolbox.coreEvents and gjToolbox.coreReseed
%     document is reachable through this function and is not restated here.
%
%   WARNINGS
%     gjToolbox:propagate:discontinuity  The smoothness monitor flagged an
%                                        UNDECLARED discontinuity. The force
%                                        model should have declared it as a
%                                        breakpoint; a multistep method
%                                        silently loses its order across one
%                                        that it did not know about.
%
%   ALGORITHM
%     The arc is walked segment by segment. The first segment starts with
%     gjToolbox.coreStartup in opts.Startup mode; every later one reseeds in
%     the mode the plan chose from the breakpoint's origin. Within a segment
%     gjToolbox.coreStep runs to the next boundary, gjToolbox.coreEvents
%     looks inside the last step when evt are asked for, and the history
%     is collected according to the plan's output policy.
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
%   See also GJTOOLBOX.OPTIONS, GJTOOLBOX.SOLUTION, GJTOOLBOX.COREPLAN,
%   GJTOOLBOX.SELECTSTEP.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-10 19:30 UTC by Claude Opus 5 (Anthropic).

wall = tic;
[opts, resume] = iOptionsFrom(varargin);
[r0, v0, n] = iState(r0, v0);
dyn = iDynamicsFrom(dyn);

% ---- 2. plan, and register the teardown at once -------------------------
[plan, dyn] = gjToolbox.corePlan(dyn, tspan, opts);
closer = onCleanup(@() dyn.release());                            %#ok<NASGU>

% ---- 3. the initial n-by-m state ----------------------------------------
map = plan.ColumnMap;
if opts.Variational ~= "none"
    dyn = gjToolbox.modelVariational(dyn, opts.Variational, ...
        ActiveParameters = map.ParameterId, ...
        Windows = iWindows(plan, map));
    dyn = dyn.prepare(struct('Span', tspan, 'StencilSpan', tspan));
end
[R0, V0] = gjToolbox.VariationalSource.initialState(map, r0, v0);
C = gjToolbox.coeffTables(opts.Order);

% ---- 4. execute ---------------------------------------------------------
[state, history, evt, diag] = iRun(dyn, plan, R0, V0, C, opts, resume);

% ---- 5. assemble --------------------------------------------------------
diag.WallTime = toc(wall);
sol = iAssemble(plan, state, history, evt, diag, C, opts, dyn, n);
end

% =========================================================================
function [opts, resume] = iOptionsFrom(args)
%IOPTIONSFROM The four documented trailing forms, resolved once.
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
function [r0, v0, n] = iState(r0, v0)
%ISTATE Coerce to columns, and refuse a mismatch.
r0 = r0(:);
v0 = v0(:);
if numel(r0) ~= numel(v0)
    error('gjToolbox:propagate:state', ...
        'r0 has %d elements and v0 has %d; they must match.', ...
        numel(r0), numel(v0));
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
function [state, history, evt, diag] = iRun(dyn, plan, R0, V0, C, ...
    opts, resume)
%IRUN Walk the arc segment by segment. The only loop in this file.
grid = plan.Grid;
startEvals = dyn.Budget.total;
warnings = strings(0, 1);

startupOpts = {};
if ~isempty(resume)
    startupOpts = {'Mode', "seeded", 'Seed', resume};
elseif opts.Startup ~= "centred"
    startupOpts = {'Mode', opts.Startup};
end
[state, startupReport] = gjToolbox.coreStartup(dyn, grid, R0, V0, C, ...
    startupOpts{:});

history = struct('T', [], 'R', [], 'V', [], 'A', [], 'Y', [], 'Yv', []);

% THE STARTUP'S OWN NODES ARE PART OF THE ARC (decision D-56). The stepper
% reports what IT produced, which begins one node past the top of the
% stencil; without this the solution for [t0 t1] would start at t0 + 4h at
% order 8, eval() would refuse everywhere inside the startup, and the arc
% would report its own span wrongly. They are converged states, not a
% guess, so they are kept.
%
% NOT ON A RESUME. A seeded startup reproduces nodes the previous arc
% already reported; prepending them would duplicate the join, which is
% exactly what restart() exists to avoid.
startupNodes = 0;
if isempty(resume)
    stencil = startupReport.Stencil;
    startupNodes = numel(stencil.Offsets);
    history.T = arrayfun(@(k) grid.offset(k), stencil.Offsets(:));
    history.R = stencil.R;
    history.V = stencil.V;
    history.A = stencil.A;
end

evt = struct('T', zeros(1, 0), 'R', [], 'V', [], 'Index', zeros(1, 0));
worstTheta = 0;
lteMax = 0;
lteSum = 0;
lteCount = 0;
flagged = 0;

boundaries = [round(plan.Breakpoints.Time(:).' ./ grid.Step), grid.N];
boundaries = unique(boundaries(boundaries > state.Node));
modes = [plan.Breakpoints.ReseedMode(:).', "carry"];

for b = 1:numel(boundaries)
    [state, out] = gjToolbox.coreStep(dyn, grid, state, C, ...
        LastNode = boundaries(b), ...
        CorrectorIters = opts.CorrectorIters, ...
        MaxCorrectorIters = opts.MaxCorrectorIters, ...
        CorrectorTol = opts.CorrectorTol, ...
        EstimateError = opts.EstimateError, ...
        OutputFcn = opts.OutputFcn);
    history = iCollect(history, out, grid);
    worstTheta = max(worstTheta, out.Theta);
    lteMax = max(lteMax, out.LteMax);
    lteSum = lteSum + out.LteMean * max(out.Steps, 1);
    lteCount = lteCount + max(out.Steps, 1);

    if ~isempty(opts.Events)
        [te, ye, ie, stop] = gjToolbox.coreEvents(opts.Events, state, ...
            C, grid);
        evt = iAddEvents(evt, te, ye, ie);
        if stop
            break
        end
    end
    if out.Stopped
        break
    end

    if opts.SmoothnessMonitor
        flag = gjToolbox.coreSmoothness(state.Aw, C);
        if flag.SuspectDiscontinuity
            flagged = flagged + 1;
        end
    end

    if b < numel(boundaries)
        mode = modes(min(b, numel(modes)));
        before = state.Node;
        [state, reseedReport] = gjToolbox.coreReseed(dyn, grid, ...
            state, C, mode);
        % A RESTART ADVANCES THE NODE, and its stencil nodes are converged
        % states rather than scaffolding (decisions D-56, D-57). Without
        % this the arc would be missing M-1 nodes after every breakpoint
        % that rebuilt its table, and the gap would be invisible: the
        % times either side are both on the grid.
        keep = reseedReport.Stencil.Offsets > before;
        if any(keep)
            out2 = struct('T', arrayfun(@(k) grid.offset(k), ...
                    reseedReport.Stencil.Offsets(keep)), ...
                'R', reseedReport.Stencil.R(:, :, keep), ...
                'V', reseedReport.Stencil.V(:, :, keep), ...
                'A', reseedReport.Stencil.A(:, :, keep));
            history = iCollect(history, out2, grid);
        end
    end
end

if flagged > 0
    msg = sprintf(['%d undeclared discontinuity flag(s). A force model ' ...
        'that knows where its own discontinuities are should declare ' ...
        'them as breakpoints; a multistep method silently loses its ' ...
        'order across one it did not know about.'], flagged);
    warning('gjToolbox:propagate:discontinuity', '%s', msg);
    warnings(end + 1) = string(msg);
end

diag = struct( ...
    'ForceEvals', struct('total', dyn.Budget.total - startEvals, ...
        'byPhase', dyn.Budget.byPhase), ...
    'LteMax', lteMax, ...
    'LteMean', lteSum / max(lteCount, 1), ...
    'Contraction', worstTheta, ...
    'StartupIterations', startupReport.Iterations, ...
    'StartupNodes', startupNodes, ...
    'WallTime', 0, ...
    'DiscontinuitiesFlagged', flagged, ...
    'Warnings', warnings);
end

% =========================================================================
function history = iCollect(history, out, grid)                   %#ok<INUSD>
%ICOLLECT Append one segment's history.
history.T = [history.T; out.T(:)];
history.R = cat(3, history.R, out.R);
history.V = cat(3, history.V, out.V);
history.A = cat(3, history.A, out.A);
end

% =========================================================================
function evt = iAddEvents(evt, te, ye, ie)
%IADDEVENTS Append located evt.
if isempty(te)
    return
end
evt.T = [evt.T, te];
evt.R = cat(3, evt.R, ye.R);
evt.V = cat(3, evt.V, ye.V);
evt.Index = [evt.Index, ie];
end

% =========================================================================
function sol = iAssemble(plan, state, history, evt, diag, C, opts, ...
    dyn, n)
%IASSEMBLE Build the Solution, storing the Plan inside it.
map = plan.ColumnMap;

% The trajectory is column 1. The stepper reports what it PRODUCED, so the
% history starts at the node after the startup rather than at node 0.
Rtraj = reshape(history.R(:, 1, :), n, []).';
Vtraj = reshape(history.V(:, 1, :), n, []).';
Atraj = reshape(history.A(:, 1, :), n, []).';
T = history.T;

if plan.OutputPolicy.Selection == "final"
    Rtraj = Rtraj(end, :);
    Vtraj = Vtraj(end, :);
    Atraj = Atraj(end, :);
    T = T(end);
    Y = [];
    Yv = [];
else
    Y = history.R;
    Yv = history.V;
end

% THE RING BUFFER TRAVELS AS IT IS, ROTATION INCLUDED. The canonical
% oldest-first window below is what a caller reads and what the seeded
% startup validates; it is NOT enough to resume from. The stepper contracts
% the window with a matrix product whose term order follows the CURRENT
% rotation, and the last bit of a sum is order-dependent - so a resume that
% rebuilt the buffer canonically reproduced the long arc to one ulp and no
% further. Aw and Slot come across verbatim so the arithmetic is identical.
window = state.Aw(:, mod(state.Slot + (0:state.M - 1), state.M) + 1);
sums = struct('sHalf', state.sHalf, 'S', state.S, ...
    'A', reshape(window, state.n, state.m, state.M), 'Node', state.Node, ...
    'Aw', state.Aw, 'Slot', state.Slot);

sol = gjToolbox.Solution(struct( ...
    'Grid', plan.Grid, ...
    'T', T, ...
    'R', Rtraj, ...
    'V', Vtraj, ...
    'A', Atraj, ...
    'Y', Y, ...
    'Yv', Yv, ...
    'Columns', map, ...
    'Sums', sums, ...
    'Coefficients', struct('Order', C.order, 'M', C.M, ...
        'Nodes', C.nodes, 'Source', "gjToolbox.coeffData"), ...
    'Options', opts, ...
    'Plan', plan, ...
    'Dynamics', dyn.snapshot(), ...
    'Diagnostics', diag, ...
    'Events', evt));
end
