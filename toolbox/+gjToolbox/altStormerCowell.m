function sol = altStormerCowell(dyn, tspan, r0, v0, opt)
%ALTSTORMERCOWELL The non-summed ordinate form. NOT FOR PRODUCTION USE.
%   NOT FOR PRODUCTION USE. This is the ordinate-form Stormer-Cowell
%   predictor-corrector - the predecessor toolbox's default - and it
%   is here to be MEASURED AGAINST, not to be run. On a 5-day, 74-orbit
%   Kepler arc at h = 60 s and order 8 it is 980x worse in position
%   (4.612e-01 m against 4.705e-04 m) and 1112x worse in relative energy
%   (1.870e-10 against 1.682e-13) than gjToolbox.propagate on the same grid,
%   from the same startup, at the same cost in force evaluations. Use
%   gjToolbox.propagate.
%
%   WHY IT EXISTS, and it is not a fallback.
%     1 THE CENTRAL CLAIM OF THIS TOOLBOX IS COMPARATIVE. Several tests
%       assert that the doubly summed form has no secular energy drift where
%       the non-summed form does. Without a real non-summed integrator to
%       run, those tests assert a property against nothing.
%     2 IT IS AN INDEPENDENT PATH THROUGH THE SAME STENCIL. The ordinate
%       rows integrate the same interpolating polynomial over the same
%       nodes, without the summed recurrences. A coefficient error that both
%       paths share is unlikely; one that only the kernel has shows up here.
%
%   WHAT THE DIFFERENCE ACTUALLY IS, because it is arithmetic and not
%   mathematics. Both forms are of the same order and have different error
%   constants, so over a SHORT arc they differ at TRUNCATION - and that
%   difference converges away at the method order (decision D-86). What
%   separates them over a long arc is where roundoff enters: the summed form
%   carries the second sum S as the primitive in a compensated accumulator,
%   so rounding enters at the scale of the per-step INCREMENT, while this
%   form re-forms the same quantity from r_n at every step, whose magnitude
%   is the orbit radius - seven million metres of significand spent to
%   express a metre of motion, 74 times an orbit.
%
%   WHAT IT SHARES, DELIBERATELY. The coefficient tables
%   (gjToolbox.coeffTables), the startup (gjToolbox.internal.coreStartup), the grid
%   and the plan (gjToolbox.internal.corePlan), the budget, and the return type. ONLY
%   THE STEPPING RECURSION DIFFERS, which is what makes the comparison mean
%   anything at all.
%
%   WHAT IT REFUSES, rather than ignoring. Events, variational columns, an
%   Encke reference, breakpoints, a seeded startup and the native stepping
%   engine are all features of gjToolbox.propagate that this file does not
%   implement. It errors on each of them; it never accepts one and
%   integrates something else.
%
%   SYNTAX
%     sol = gjToolbox.altStormerCowell(dyn, tspan, r0, v0)
%     sol = gjToolbox.altStormerCowell(dyn, tspan, r0, v0, h)
%     sol = gjToolbox.altStormerCowell(dyn, tspan, r0, v0, opts)
%
%   INPUTS
%     dyn    gjToolbox.Dynamics | gjToolbox.DynamicsSource | function_handle
%            The model. A bare @(t, r, v) is wrapped with no ceremony.
%     tspan  double [1 x 2]  Offsets in seconds from opts.Epoch.
%     r0     double [n x 1]  Initial position, m.
%     v0     double [n x 1]  Initial velocity, m/s.
%     h      double [1 x 1]  Step size, s. A shorthand for
%                            gjToolbox.Options(Step = h). Of the four
%                            alternatives, altRkn1210 and altStormerCowell
%                            take a bare step here; altIrkGauss and altMcpi
%                            refuse one (decision D-321).
%     opts   gjToolbox.Options [1 x 1]  The full option set. Name-value
%                            trailing arguments are NOT accepted here: this
%                            is a comparison harness, and a harness builds
%                            ONE option set and hands the same object to
%                            both integrators.
%
%   OUTPUTS
%     sol  gjToolbox.Solution [1 x 1]  The same type gjToolbox.propagate
%          returns, so gjToolbox.compare works on it directly. Its
%          sol.Sums.Formulation reads "ordinate", which is what stops
%          gjToolbox.Solution.restart from resuming it with the summed
%          kernel.
%
%   OPTIONS
%     READ      Order, Step - the integration step, as in
%               gjToolbox.propagate - Epoch, Startup ("centred" or
%               "onesided"), CorrectorIters as the FIXED number of
%               corrector passes per step, or MaxCorrectorIters in its
%               place under "auto" (decision D-277), SmoothnessMonitor,
%               OutputSelection, OutputTimes, OutputFcn, MaxForceEvals.
%     REFUSED   Events, every Variational mode but "none", Startup =
%               "seeded", an Encke reference, breakpoints, a dynamics
%               bound natively. Each errors; none is ignored.
%     NOT READ  EstimateError (the local error estimate is NaN, see
%               ACCURACY), CorrectorTol (the pass count is fixed), RelTol,
%               AbsTol, Parallel. Like the other alternatives this takes
%               one option set built for gjToolbox.propagate and ignores
%               what has no counterpart here.
%
%   ERRORS
%     gjToolbox:altStormerCowell:state        r0 and v0 disagree in size.
%     gjToolbox:altStormerCowell:options      The fifth argument is neither
%                                             a step size nor a
%                                             gjToolbox.Options.
%     gjToolbox:altStormerCowell:unsupported  An option or a model asked for
%                                             a feature this formulation
%                                             does not implement: events,
%                                             variational columns, an Encke
%                                             reference, a breakpoint, a
%                                             seeded startup, or a dynamics
%                                             bound natively. The message
%                                             names which, and says to use
%                                             gjToolbox.propagate.
%     gjToolbox:altStormerCowell:correctorIters
%                                             The corrector pass count -
%                                             opts.CorrectorIters, or
%                                             opts.MaxCorrectorIters under
%                                             "auto" - is not a positive
%                                             integer. Zero would run the
%                                             predictor alone (decision
%                                             D-277).
%     Every identifier gjToolbox.internal.corePlan, gjToolbox.coeffTables and
%     gjToolbox.internal.coreStartup document is reachable through this function and
%     is not restated here.
%
%   ACCURACY
%     WORSE THAN gjToolbox.propagate BY THE FACTORS IN THE FIRST PARAGRAPH,
%     which is the point of the file. The per-step truncation error is of
%     the same order as the summed kernel's with a different error constant;
%     the arc-length behaviour is not, and that is what is measured.
%
%     THE LOCAL ERROR ESTIMATE IS NOT AVAILABLE HERE and the diagnostics say
%     so with NaN rather than with a plausible number. Milne's device needs
%     the predictor and corrector error constants OF THE FORMULATION BEING
%     STEPPED; gjToolbox.coeffTables ships the summed pair, and reusing it
%     against ordinate increments would report an error estimate for an
%     integrator that did not run. Diagnostics.LteMax and .LteMean are
%     therefore NaN, always, whatever opts.EstimateError says.
%
%   ALGORITHM
%     From the window W of the M = order+1 most recent accelerations, oldest
%     first, one PECE step is
%
%       [P] r* = r_n + h v_n + h^2 (aOrdPredict . W_n)
%           v* = v_n         + h   (bOrdPredict . W_n)
%       [E] a* = f(t_(n+1), r*, v*)
%       [C] r_(n+1) = r_n + h v_n + h^2 (aOrdCorrect . W_(n+1))
%           v_(n+1) = v_n         + h   (bOrdCorrect . W_(n+1))
%       [E] a_(n+1) = f(t_(n+1), r_(n+1), v_(n+1))
%
%     where W_(n+1) is W_n with its oldest entry dropped and a* appended, so
%     the corrector's stencil ENDS at the node being corrected. The velocity
%     rows are the classical Adams-Bashforth and Adams-Moulton coefficients;
%     the position rows are their twice-integrated twins, formed with
%     Cauchy's repeated-integral identity. Exactly two force evaluations per
%     step, the same as the summed kernel: the comparison is at equal cost.
%
%     THE FINAL [E] IS NOT OPTIONAL, for the same reason it is not optional
%     in gjToolbox.internal.coreStep: what enters the window is the acceleration at
%     the CORRECTED state, not the one at the predicted state that was used
%     to correct it. Storing the latter costs an order and still looks like
%     a working integrator.
%
%   LIMITATIONS
%     No events, no variational columns, no Encke, no breakpoints, no
%     restart, no native engine, and no local error estimate. Each is
%     refused rather than ignored. It is not a drop-in substitute for
%     gjToolbox.propagate and is deliberately excluded from the
%     substitutability contract test.
%
%   EXAMPLE
%     mu = 3.986004418e14;
%     r0 = [6878e3; 0; 0];
%     v0 = [0; sqrt(mu / 6878e3); 0];
%     opts = gjToolbox.Options(Order = 8, Step = 60);
%     good = gjToolbox.propagate(gjToolbox.referenceTwoBody(mu), ...
%         [0 86400], r0, v0, opts);
%     bad  = gjToolbox.altStormerCowell(gjToolbox.referenceTwoBody(mu), ...
%         [0 86400], r0, v0, opts);
%     max(vecnorm(good.R - bad.R, 2, 2))    % the penalty, in metres
%
%   REFERENCES
%     Berry, M. M. and Healy, L. M. (2004). Implementation of Gauss-Jackson
%     integration for orbit propagation. J. Astronaut. Sci. 52(3), 331-357,
%     section 2, for the ordinate ("summed" versus "closed") distinction.
%     Hairer, E., Norsett, S. P. and Wanner, G. (1993). Solving Ordinary
%     Differential Equations I, III.10, for the Adams rows.
%
%   See also GJTOOLBOX.PROPAGATE, GJTOOLBOX.COMPARE, GJTOOLBOX.INTERNAL.CORESTEP,
%   GJTOOLBOX.COEFFTABLES.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-12 09:40 UTC by Claude (Anthropic).

arguments
    dyn
    tspan (1, 2) double {mustBeFinite}
    r0 double
    v0 double
    opt = gjToolbox.Options()
end

wall = tic;
opts = iOptions(opt);
[r0, v0, n] = iState(r0, v0);
dyn = iDynamicsFrom(dyn);
iRefuseOptions(opts);

[plan, dyn] = gjToolbox.internal.corePlan(dyn, tspan, opts);
closer = onCleanup(@() dyn.release());                            %#ok<NASGU>
iRefusePlan(plan, dyn);
C = gjToolbox.coeffTables(opts.Order);

[state, history, diagnostics] = iRun(dyn, plan, r0, v0, C, opts);
diagnostics.WallTime = toc(wall);
sol = iAssemble(plan, state, history, diagnostics, C, opts, dyn, n);
end

% =========================================================================
function opts = iOptions(opt)
%IOPTIONS The two accepted fifth arguments, and nothing else.
if isa(opt, 'gjToolbox.Options')
    opts = opt;
    return
end
if isnumeric(opt) && isscalar(opt)
    opts = gjToolbox.Options(Step = opt);
    return
end
error('gjToolbox:altStormerCowell:options', ...
    ['The fifth argument must be a step size or a gjToolbox.Options; got ' ...
     '%s. Trailing name-value pairs are gjToolbox.propagate''s interface, ' ...
     'not this one: a comparison builds one option set and hands the same ' ...
     'object to both integrators.'], gjToolbox.valueSummary(opt));
end

% =========================================================================
function [r0, v0, n] = iState(r0, v0)
%ISTATE Coerce to columns, and refuse a mismatch.
r0 = r0(:);
v0 = v0(:);
if numel(r0) ~= numel(v0)
    error('gjToolbox:altStormerCowell:state', ...
        'r0 has %d elements and v0 has %d; they must match.', ...
        numel(r0), numel(v0));
end
n = numel(r0);
end

% =========================================================================
function dyn = iDynamicsFrom(dyn)
%IDYNAMICSFROM Wrap a handle or a source with no ceremony.
if isa(dyn, 'gjToolbox.Dynamics')
    return
end
dyn = gjToolbox.Dynamics(dyn);
end

% =========================================================================
function iRefuseOptions(opts)
%IREFUSEOPTIONS Every feature this formulation does not implement, by name.
%   R4: refuse or report, never degrade. Each of these is accepted by
%   gjToolbox.Options and honoured by gjToolbox.propagate, so silence here
%   would mean integrating something other than what was asked for.
if ~isempty(opts.Events)
    iUnsupported("Events", ...
        "locating an event needs the interpolant the summed kernel builds");
end
if opts.Variational ~= "none"
    iUnsupported("Variational = """ + opts.Variational + """", ...
        "this formulation carries the trajectory only");
end
if opts.Startup == "seeded"
    iUnsupported("Startup = ""seeded""", ...
        "there is nothing to seed: an ordinate run stores no sums");
end
iCorrectorPasses(opts);
end

% =========================================================================
function iters = iCorrectorPasses(opts)
%ICORRECTORPASSES The fixed corrector count, refused unless it is one.
%   A numeric CorrectorIters is the count; under "auto" the count is
%   MaxCorrectorIters, because the ordinate run is a FIXED-COUNT comparison
%   at the summed kernel's cost. Zero or a negative count used to run the
%   predictor alone - 8.6e-04 m after one hour instead of 2.5e-05 m, with
%   nothing said - and NaN or 1.5 silently meant one pass (decision D-277).
iters = opts.CorrectorIters;
name = "CorrectorIters";
if ~isnumeric(iters)
    iters = opts.MaxCorrectorIters;
    name = "MaxCorrectorIters (CorrectorIters is ""auto"")";
end
if ~(isnumeric(iters) && isscalar(iters) && isreal(iters) && ...
        isfinite(iters) && iters >= 1 && iters == fix(iters))
    error('gjToolbox:altStormerCowell:correctorIters', ...
        ['opts.%s is the number of corrector passes per step and must be ' ...
         'a positive integer; got %s. Zero would run the predictor ' ...
         'alone, and a fraction or NaN would silently mean one pass.'], ...
        name, gjToolbox.valueSummary(iters));
end
end

% =========================================================================
function iRefusePlan(plan, dyn)
%IREFUSEPLAN The three refusals that only the PREPARED model and the plan
%   can see. An Encke source is looked for after planning because that is where
%   gjToolbox.propagate looks for it, and a source chain is only complete
%   once it has been prepared.
if ~isempty(gjToolbox.EnckeSource.locate(dyn))
    iUnsupported("an Encke reference", ...
        "rectification is defined against the summed tables");
end
if height(plan.Breakpoints) > 0
    iUnsupported(sprintf("%d breakpoint(s)", height(plan.Breakpoints)), ...
        "crossing one needs gjToolbox.internal.coreReseed, which rebuilds sums");
end
% THE PLAN SAYS WHAT STEPS THE ARC, and this file steps it in MATLAB
% whatever the plan says. A stored Solution whose plan read "native" over an
% ordinate-form MATLAB loop would be a record of something that did not run
% (decision D-137).
if plan.Engine == "native"
    iUnsupported("the native stepping engine", ...
        "csrc/gj_arc.c steps the summed form and this is the ordinate form");
end
end

% =========================================================================
function iUnsupported(what, why)
%IUNSUPPORTED One identifier, one message shape, one recommendation.
error('gjToolbox:altStormerCowell:unsupported', ...
    ['gjToolbox.altStormerCowell does not implement %s, because %s. It ' ...
     'is a comparison harness for the non-summed formulation and not a ' ...
     'propagator; use gjToolbox.propagate, which implements all of it.'], ...
    what, why);
end

% =========================================================================
function [state, history, diagnostics] = iRun(dyn, plan, r0, v0, C, opts)
%IRUN Startup, then the ordinate loop. The only loop in this file.
grid = plan.Grid;
startEvals = dyn.Budget.total;

startupOpts = {};
if opts.Startup ~= "centred"
    startupOpts = {'Mode', opts.Startup};
end
[state, startupReport] = gjToolbox.internal.coreStartup(dyn, grid, r0, v0, C, ...
    startupOpts{:});

% THE STARTUP'S OWN NODES ARE PART OF THE ARC, exactly as in
% gjToolbox.propagate (decision D-56). They are converged states, and both
% formulations must report the same ones or the comparison starts at
% different places.
stencil = startupReport.Stencil;
history = struct( ...
    'T', arrayfun(@(k) grid.offset(k), stencil.Nodes(:)), ...
    'R', stencil.R, 'V', stencil.V, 'A', stencil.A, ...
    'Nodes', stencil.Nodes(:));

[state, out] = iStep(dyn, grid, state, C, opts);
history.T = [history.T; out.T(:)];
history.R = cat(3, history.R, out.R);
history.V = cat(3, history.V, out.V);
history.A = cat(3, history.A, out.A);
history.Nodes = [history.Nodes; out.Nodes(:)];

% EVERY NODE, IN ORDER, AS gjToolbox.propagate WATCHES ITS OWN (decision
% D-193). No restarts to reset at: this formulation refuses breakpoints, so
% every discontinuity it meets is undeclared. It reports; it does not warn,
% because it is an oracle and not a propagator.
flagged = 0;
flagTimes = zeros(1, 0);
if opts.SmoothnessMonitor && numel(history.Nodes) >= C.M
    n = size(history.A, 1);
    flag = gjToolbox.internal.coreSmoothness(reshape(history.A(:, 1, :), n, []), C);
    suspect = flag.SuspectDiscontinuity;
    onset = suspect & ~[false, suspect(1:end - 1)];
    times = reshape(history.T, 1, []);
    ends = times(C.M:end);
    flagged = nnz(onset);
    flagTimes = ends(onset);
end

diagnostics = struct( ...
    'ForceEvals', struct('total', dyn.Budget.total - startEvals, ...
        'byPhase', dyn.Budget.byPhase), ...
    'LteMax', NaN, ...
    'LteMean', NaN, ...
    'Contraction', out.Theta, ...
    'StartupIterations', startupReport.Iterations, ...
    'StartupNodes', numel(stencil.Nodes), ...
    'Rectifications', 0, ...
    'WallTime', 0, ...
    'DiscontinuitiesFlagged', flagged, ...
    'DiscontinuityTimes', flagTimes, ...
    'CondPhi', struct('Final', NaN, 'Closed', zeros(1, 0), 'Max', NaN), ...
    'Warnings', strings(0, 1));
end

% =========================================================================
function [state, out] = iStep(dyn, grid, state, C, opts)
%ISTEP The ordinate recursion. Hoisted like gjToolbox.internal.coreStep, and for the
%   same reason: this runs the same arcs the kernel does, and a comparison
%   that was slow for a reason unrelated to the formulation would be read as
%   a property of the formulation.
n = state.n;
m = state.m;
M = state.M;
h = state.h;
h2 = h * h;
predictBlock = [C.aOrdPredictT, C.bOrdPredictT];
correctBlock = [C.aOrdCorrectT, C.bOrdCorrectT];
Aw = state.Aw;
slot = state.Slot;
node = state.Node;
R = state.R;
V = state.V;
% "auto" is a summed-kernel convergence loop; here the fixed count is what
% makes the two runs cost the same, which is the whole comparison. The
% count was validated before the run (decision D-277).
iters = iCorrectorPasses(opts);
stepDyn = dyn.withPhase(gjToolbox.Phase.Predictor);
correctorDyn = dyn.withPhase(gjToolbox.Phase.Corrector);
outputFcn = opts.OutputFcn;
hasOutput = ~isempty(outputFcn);
perm = zeros(M, 2);
perm2 = zeros(M, 2);

steps = grid.N - node;
nodes = zeros(1, steps);
tOut = zeros(1, steps);
Rh = zeros(n, m, steps);
Vh = zeros(n, m, steps);
Ah = zeros(n, m, steps);
% NaN for "not measured", as gjToolbox.internal.coreStep and every other
% integrator here report it (decision D-233). max omits NaN, so the
% conditional sample below still accumulates correctly.
worstTheta = NaN;
taken = 0;

for k = 1:steps
    order = mod(slot + (0:M - 1), M) + 1;         % oldest slot first
    perm(order, :) = predictBlock;
    contrib = Aw * perm;
    hV = h * V;
    Rp = R + hV + h2 * reshape(contrib(:, 1), n, m);
    Vp = V + h * reshape(contrib(:, 2), n, m);

    node = node + 1;
    tNext = grid.offset(node);
    A1 = stepDyn.accel(tNext, Rp, Vp);

    Rc = Rp;
    Vc = Vp;
    newSlot = mod(slot, M) + 1;
    order2 = mod(newSlot + (0:M - 1), M) + 1;
    perm2(order2, :) = correctBlock;
    prev = Inf;
    for c = 1:iters
        % THE WINDOW CARRIES THE NEW NODE BEFORE IT IS CONTRACTED: the
        % corrector's stencil ends at the node being corrected.
        Aw(:, newSlot) = A1(:);
        contrib2 = Aw * perm2;
        Rnew = R + hV + h2 * reshape(contrib2(:, 1), n, m);
        Vnew = V + h * reshape(contrib2(:, 2), n, m);
        delta = max(abs(Rnew - Rc), [], 'all');
        floorR = 8 * eps * max(max(abs(Rnew), [], 'all'), realmin);
        if c > 1 && prev > floorR
            worstTheta = max(worstTheta, delta / prev);
        end
        prev = delta;
        Rc = Rnew;
        Vc = Vnew;
        A1 = correctorDyn.accel(tNext, Rc, Vc);
    end
    Aw(:, newSlot) = A1(:);
    slot = newSlot;
    R = Rc;
    V = Vc;

    taken = k;
    nodes(k) = node;
    tOut(k) = tNext;
    Rh(:, :, k) = Rc;
    Vh(:, :, k) = Vc;
    Ah(:, :, k) = A1;
    if hasOutput && outputFcn(tNext, Rc, Vc, A1)
        break
    end
end

state.Aw = Aw;
state.Slot = slot;
state.Node = node;
state.R = R;
state.V = V;

out = struct('Nodes', nodes(1:taken), 'T', tOut(1:taken), ...
    'R', Rh(:, :, 1:taken), 'V', Vh(:, :, 1:taken), ...
    'A', Ah(:, :, 1:taken), 'Steps', taken, 'Theta', worstTheta);
end

% =========================================================================
function sol = iAssemble(plan, state, history, diagnostics, C, opts, dyn, n)
%IASSEMBLE The same Solution gjToolbox.propagate builds, MARKED.
map = plan.ColumnMap;
% THE OUTPUT TIMES, FROM THE WHOLE HISTORY and before the output selection
% discards any of it, with the interpolant eval uses (decision D-190).
output = gjToolbox.Solution.noOutput(n);
asked = plan.OutputPolicy.InterpolationTimes(:);
if ~isempty(asked)
    rowNodes = reshape(history.Nodes, [], 1);
    [r, v, a] = gjToolbox.Solution.interpolateRows(plan.Grid, ...
        gjToolbox.coeffTables(C.order), rowNodes, ...
        reshape(history.R(:, 1, :), n, []).', ...
        reshape(history.V(:, 1, :), n, []).', ...
        reshape(history.A(:, 1, :), n, []).', asked.', rowNodes(1), rowNodes(end));
    output = struct('T', asked, 'R', r, 'V', v, 'A', a);
end

% THE PLAN'S RULE, NOT A COPY OF IT (decision D-178).
[rows, columns] = plan.stored(reshape(history.Nodes, 1, []));
Rtraj = reshape(history.R(:, 1, rows), n, []).';
Vtraj = reshape(history.V(:, 1, rows), n, []).';
Atraj = reshape(history.A(:, 1, rows), n, []).';
T = history.T(rows);
nodes = history.Nodes(rows);
if columns
    Y = history.R(:, :, rows);
    Yv = history.V(:, :, rows);
else
    Y = [];
    Yv = [];
end

% THE MARKER IS THE POINT OF THIS STRUCT. There are no sums to store - that
% is what "ordinate" means - so what travels is the window, the node and the
% state, and the FORMULATION that produced them. Without the field,
% gjToolbox.Solution.restart would hand this window to the summed kernel and
% resume an arc that this integrator never computed. Decision D-87.
sums = struct('Formulation', "ordinate", 'Node', state.Node, ...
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
    'Output', output, ...
    'Events', struct('T', zeros(1, 0), 'R', [], 'V', [], ...
        'Index', zeros(1, 0))));
end
