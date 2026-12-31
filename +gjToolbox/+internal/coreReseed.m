function [state, report] = coreReseed(dyn, grid, state, C, mode, opt)
%CORERESEED Restart the difference table at a boundary, cheaply and correctly.
%   Replaces v1.8's full ode113 startup at every segment boundary, which
%   cost about 400 UNCOUNTED force evaluations each and injected a foreign
%   solver's error into a Gauss-Jackson table.
%
%   THIS IS THE WORKHORSE, NOT A SPECIAL CASE (project decision Q3).
%   Reduced-dynamic precise orbit determination re-estimates empirical
%   accelerations every six to fifteen minutes, and every bucket boundary is
%   a genuine discontinuity in the acceleration. At h = 5 s with 15-minute
%   buckets that is 96 restarts a day against 34 560 base force evaluations,
%   so the reseed cost IS the reduced-dynamic overhead and it is budgeted
%   explicitly rather than discovered.
%
%   FOUR MODES, AND THE DRIVER CHOOSES - never this function.
%     "carry"        A segment label changed and nothing else did. No work
%                    at all, and no evaluations.
%     "interpolate"  The STEP SIZE changed and the force model is
%                    continuous. Rebuild the stencil for the new h by
%                    evaluating the OLD solution's interpolant at the new
%                    stencil nodes and re-seeding the sums there. Cost:
%                    order+1 force evaluations, against a full startup's
%                    ten times that. Accuracy: limited by the interpolant,
%                    which is the same order as the integration - so it is
%                    essentially free. IT REFINES; IT DOES NOT COARSEN
%                    (decision D-294): the new stencil reaches (M-1)*hNew
%                    back from the boundary, which for hNew > hOld lies
%                    beyond the old window, and the interpolant refuses a
%                    query more than one old step outside it. Measured at
%                    orders 8 and 12: hNew/hOld = 0.5 and 1 reseed, 1.05
%                    extrapolates inside that one step, 1.5 and 2 raise
%                    gjToolbox:interpolant:range. A coarsening is a
%                    "restart". AT AN UNCHANGED STEP IT BUYS NOTHING:
%                    the new nodes are the stored ones and the result lands
%                    within 1e-8 m of "carry", so gjToolbox.propagate carries
%                    a same-step "interpolate" boundary instead of calling
%                    this (decision D-163).
%     "restart"      A GENUINE DISCONTINUITY. The old accelerations are on
%                    the wrong side of it and must not enter the new table
%                    at any weight, so a one-sided startup runs forward from
%                    the boundary state. This is the correct and only safe
%                    handling; interpolating across a discontinuity loses
%                    the order and does not say so.
%     "kink"         THE FORCE IS CONTINUOUS AND ITS SLOPE IS NOT, and the
%                    source can evaluate the new side's formula before the
%                    boundary (kinkChange). The table is carried and its past
%                    is corrected to what the new side's formula would have
%                    left there, so it is smooth on the new side. Where the
%                    formula does not change - an empirical acceleration of
%                    zero - nothing is corrected and the orbit is the one of
%                    a run without the boundary, to the bit. A restart there
%                    costs the truncation of a one-sided stencil every time:
%                    1.7e-7 m over 6 h with knots every 30 min, h = 5 s and a
%                    field to degree 120 (decision D-334).
%
%   THE VARIATIONAL COLUMNS RESTART TOO, AND PHI DOES NOT RESET. Phi is
%   CONTINUOUS across a force discontinuity - the trajectory's sensitivity
%   to its initial state does not jump when the forcing does - but the
%   difference table backing it is not. Getting this wrong resets Phi to the
%   identity at every bucket boundary and silently corrupts every subsequent
%   partial derivative, with a plausible-looking state transition matrix as
%   the only symptom. The state at the boundary is carried through
%   unchanged; only the table is rebuilt.
%
%   SYNTAX
%     [state, report] = gjToolbox.internal.coreReseed(dyn, grid, state, C, mode)
%     [state, report] = gjToolbox.internal.coreReseed(..., NewGrid = g2, ...
%         MaxIter = 12, Floor = 0)
%
%   INPUTS
%     dyn    gjToolbox.Dynamics [1 x 1]  Prepared dynamics.
%     grid   gjToolbox.Grid     [1 x 1]  The grid the state is currently on.
%     state  struct [1 x 1]  The kernel state at the boundary.
%     C      struct [1 x 1]  Coefficient tables.
%     mode   string [1 x 1]  "carry" | "interpolate" | "restart" |
%                            "kink".
%     Name-value options, all optional:
%     NewGrid gjToolbox.Grid [1 x 1]  The grid to continue on. Required for
%                            "interpolate", and its node 0 must be the
%                            boundary on the same axis (same epoch, Origin
%                            at the boundary time); defaults to GRID
%                            otherwise.
%     MaxIter double [1 x 1]  Passed to the startup for "restart", and
%                             the cap of the iteration of "kink".
%                             Default 12.
%     Floor   double [1 x 1]  Passed to the startup for "restart" as its
%                             convergence FLOOR, and used so by "kink".
%                             Default 0, which is what
%                             every formulation but Encke wants: a
%                             right-hand side that is a DIFFERENCE cannot
%                             resolve a residual below the roundoff of the
%                             terms it was differenced from, and a
%                             tolerance relative to the small result asks
%                             for digits that were already spent. See
%                             gjToolbox.EnckeSource.scaleFloor.
%     Tol     double [1 x 1]  Relative convergence tolerance of "kink", as
%                             coreStartup's. Default 8*eps.
%
%   OUTPUTS
%     state   struct [1 x 1]  Reseeded, on the new grid.
%     report  struct [1 x 1]  Fields .Mode, .ForceEvals, .Iterations,
%                             .SumsPreserved (logical - whether the
%                             compensated state carried through or had to
%                             be recomputed, which the diagnostics report
%                             because it is the difference between an exact
%                             continuation and a merely accurate one), and
%                             .Stencil: for "restart" the startup's
%                             converged nodes from the boundary on, as
%                             gjToolbox.internal.coreStartup reports them
%                             (.Nodes [1 x K], .R .V .A [n x m x K]), which
%                             the driver keeps (D-56); for "kink" the
%                             boundary node alone; for the other two modes
%                             the same fields, empty.
%
%   ERRORS
%     gjToolbox:reseed:modeRequired  MODE is not one of the four. The
%                                    driver picks it from the breakpoint's
%                                    metadata; guessing here would mean
%                                    guessing whether the force model is
%                                    continuous, which this function cannot
%                                    know.
%     gjToolbox:reseed:grid          "interpolate" was asked for without a
%                                    NewGrid, or with one whose epoch
%                                    differs from GRID's or whose node 0 is
%                                    not at the boundary time.
%     gjToolbox:reseed:kink          "kink" was asked for and the source's
%                                    kinkChange is not zero at the boundary:
%                                    the force jumps there, which needs
%                                    "restart".
%     gjToolbox:startup:noConvergence  The correction of "kink" did not
%                                    converge within MaxIter.
%     kinkChange's own pass through (gjToolbox:dynamics:noKinkChange).
%
%   ALGORITHM
%     "interpolate" evaluates the current interpolant at the new stencil's
%     node times - which lie inside the old window when the new step is a
%     refinement, hNew <= hOld, and outside it for a coarsening, which the
%     interpolant therefore refuses (see the modes above) - then calls the
%     acceleration once per node and seeds s and S from the exact relations
%     at the boundary node. The compensated state cannot carry across a step
%     change, because s and S are defined in units of h and h^2; it is
%     recomputed, and the report says so.
%
%     "restart" carries the boundary r and v through unchanged and runs
%     gjToolbox.internal.coreStartup in "onesided" mode from them, based at
%     the boundary node. The measured cost is about ten times the stencil
%     size: 95 force evaluations at order 8 and h = 60 s in the EXAMPLE. At
%     that cost 96 restarts a day at h = 5 s would be 9120 evaluations
%     against a base of 34 560, an overhead of about 26 per cent. The
%     design target (P-18) at 15-minute buckets is 15 per cent; this
%     implementation does not meet it with a one-sided startup and the
%     number is reported rather than hidden. Reducing it means a cheaper
%     starter, not a tolerance to loosen.
%
%     "kink" solves for the correction dA of the M-1 past nodes, zero at the
%     boundary, whose state stays:
%          dA = D + a(t, R + dR, V + dV) - a(t, R, V)
%     with D the source's kinkChange (the formula after the boundary minus the
%     one before it), R and V the states the table reconstructs, and dR, dV
%     what dA alone sums to. The second term is small, (h M omega)^2/6 of the
%     first, so few passes suffice: M-1 evaluations each and once more for
%     a(t, R, V). Sums are linear, so theirs are corrected by those of dA.
%     What D leaves out of the columns is the change of the GRADIENT's formula,
%     second order in an empirical acceleration.
%
%   EXAMPLE
%     C = gjToolbox.coeffTables(8);
%     grid = gjToolbox.Grid.fromSeconds(60, 100);
%     dyn = gjToolbox.Dynamics(gjToolbox.referenceTwoBody());
%     dyn = dyn.prepare(struct());
%     s0 = gjToolbox.internal.coreStartup(dyn, grid, [6878e3; 0; 0], ...
%         [0; 7613; 0], C);
%     state = gjToolbox.internal.coreStep(dyn, grid, s0, C, LastNode = 50);
%     [state, report] = gjToolbox.internal.coreReseed(dyn, grid, state, C, ...
%         "restart");
%     fprintf('restart cost %d evaluations\n', report.ForceEvals);
%     state.Node                        % 58: the boundary, 50, plus M - 1
%
%   REFERENCES
%     Berry, M. M. and Healy, L. M. (2004). Implementation of Gauss-Jackson
%     integration for orbit propagation. J. Astronaut. Sci. 52(3), 331-357.
%
%   See also GJTOOLBOX.INTERNAL.CORESTARTUP, GJTOOLBOX.INTERNAL.COREINTERPOLANT,
%   GJTOOLBOX.INTERNAL.COREPLAN.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-10 17:20 UTC by Claude Opus 5 (Anthropic).

arguments
    dyn (1, 1) gjToolbox.Dynamics
    grid (1, 1) gjToolbox.Grid
    state (1, 1) struct
    C (1, 1) struct
    mode (1, 1) string
    opt.NewGrid = []
    opt.MaxIter (1, 1) double {mustBePositive} = 12
    opt.Floor (1, 1) double {mustBeNonnegative} = 0
    opt.Tol (1, 1) double {mustBePositive} = 8 * eps
end

valid = ["carry", "interpolate", "restart", "kink"];
if ~ismember(mode, valid)
    error('gjToolbox:reseed:modeRequired', ...
        ['The reseed mode must be one of %s; got "%s". The DRIVER picks ' ...
         'it from the breakpoint''s metadata - whether the step changed ' ...
         'and whether the force model is continuous there - and this ' ...
         'function cannot know either.'], strjoin(valid, ", "), mode);
end

startEvals = dyn.Budget.total;

switch mode
    case "carry"
        report = struct('Mode', mode, 'ForceEvals', 0, 'Iterations', 0, ...
            'SumsPreserved', true, 'Stencil', iNoStencil());
        return

    case "interpolate"
        newGrid = opt.NewGrid;
        if isempty(newGrid) || ~isa(newGrid, 'gjToolbox.Grid')
            error('gjToolbox:reseed:grid', ...
                ['Mode "interpolate" needs NewGrid: the whole point is ' ...
                 'to rebuild the stencil for a DIFFERENT step size, and ' ...
                 'there is no way to infer the new one.']);
        end
        % NODE 0 OF NewGrid IS THE BOUNDARY, on the same axis - the
        % reseeded state comes back at node 0, which is right exactly then.
        % Documented here from the start and never checked, so a new grid
        % built from zero reseeded the table at the wrong time and said
        % nothing (decisions D-159, D-163).
        boundary = grid.offset(state.Node);
        sameEpoch = (isnat(grid.Epoch) && isnat(newGrid.Epoch)) || ...
            (~isnat(grid.Epoch) && ~isnat(newGrid.Epoch) && ...
            grid.Epoch == newGrid.Epoch);
        if ~sameEpoch || abs(newGrid.offset(0) - boundary) > ...
                4 * eps * max(abs(boundary), abs(newGrid.Step))
            error('gjToolbox:reseed:grid', ...
                ['NewGrid must start at the boundary, on the same axis: its ' ...
                 'node 0 is at %.17g s and the boundary, node %d, is at ' ...
                 '%.17g s%s. Build it with Origin set to the boundary time.'], ...
                newGrid.offset(0), state.Node, boundary, ...
                gjToolbox.internal.ternary(sameEpoch, "", ", and the epochs differ"));
        end
        state = iInterpolateReseed(dyn, state, C, newGrid);
        report = struct('Mode', mode, ...
            'ForceEvals', dyn.Budget.total - startEvals, ...
            'Iterations', 0, 'SumsPreserved', false, ...
            'Stencil', iNoStencil());

    case "kink"
        [state, iterations] = iKinkReseed(dyn, grid, state, C, opt);
        here = struct('Nodes', state.Node, 'R', state.R, 'V', state.V, ...
            'A', reshape(state.Aw(:, state.Slot), state.n, state.m));
        report = struct('Mode', mode, ...
            'ForceEvals', dyn.Budget.total - startEvals, ...
            'Iterations', iterations, 'SumsPreserved', iterations == 0, ...
            'Stencil', here);

    otherwise
        newGrid = opt.NewGrid;
        if isempty(newGrid)
            newGrid = grid;
        end
        R0 = state.R;
        V0 = state.V;
        % FORWARD FROM THE BOUNDARY, AND HUNG FROM THE BOUNDARY NODE.
        %
        % FORWARD IS THE WHOLE POINT, and a backward stencil quietly is
        % not a restart at all. "restart" exists for a GENUINE
        % DISCONTINUITY: the difference table must be rebuilt out of
        % accelerations from the NEW side of it, because a table spanning
        % the jump is a polynomial fitted through a step. A stencil
        % running backwards from the boundary samples only the OLD side -
        % which is exactly what "interpolate" produces, and measured
        % against a 1e-6 m/s^2 step it was indistinguishable from it
        % (1.7e-8 against 7.4e-9, the restart marginally WORSE). Forward,
        % every node is under the new forcing and the table is smooth.
        %
        % BASED AT THE BOUNDARY, which is the half the original got wrong:
        % it asked for a forward stencil at node 0, so the accelerations
        % were evaluated at the start of the arc rather than at the
        % breakpoint, and the state came back from a stencil hung
        % somewhere else entirely. Decision D-57.
        %
        % THE STATE THEREFORE ADVANCES BY M-1 NODES, by construction: the
        % newest node of a forward stencil is the last one. Those nodes
        % are converged states, not scaffolding, so the stencil comes back
        % in the report and the driver keeps them (decision D-56 again).
        boundary = state.Node;
        [state, startupReport] = gjToolbox.internal.coreStartup(dyn, newGrid, ...
            R0, V0, C, Mode = "onesided", MaxIter = opt.MaxIter, ...
            Floor = opt.Floor, BaseNode = boundary);
        report = struct('Mode', mode, ...
            'ForceEvals', dyn.Budget.total - startEvals, ...
            'Iterations', startupReport.Iterations, ...
            'SumsPreserved', false, 'Stencil', startupReport.Stencil);
end
end

% =========================================================================
function state = iInterpolateReseed(dyn, state, C, newGrid)
%IINTERPOLATERESEED Rebuild the stencil at the new step, from the old
%   solution's own interpolant.
M = C.M;
n = state.n;
m = state.m;
hNew = newGrid.Step;
hOld = state.h;

% The new stencil, one-sided BACKWARD from the boundary, expressed as
% fractions of the OLD step so the old interpolant can serve them.
offsetsNew = -(M - 1):0;
sigma = offsetsNew * (hNew / hOld);

reseedDyn = dyn.withPhase(gjToolbox.Phase.Startup);
[Rq, Vq] = gjToolbox.internal.coreInterpolant(state, C, sigma);

A = zeros(n, m, M);
for j = 1:M
    tj = newGrid.offset(offsetsNew(j));
    A(:, :, j) = reseedDyn.accel(tj, Rq(:, :, j), Vq(:, :, j));
end

% Seed the sums at the BOUNDARY node, which is the last of the new stencil.
Aw = reshape(A, n * m, M);
sTop = state.V / hNew - iContract(Aw, C.bSummed(end, :).', n, m);
STop = state.R / hNew ^ 2 - iContract(Aw, C.aSummed(end, :).', n, m);

state.Aw = Aw;
state.Slot = M;
state.h = hNew;
state.sHalf = gjToolbox.compensated.init(sTop - A(:, :, end) / 2);
state.S = gjToolbox.compensated.init(STop);
state.Node = 0;
end

% =========================================================================
function [state, iterations] = iKinkReseed(dyn, grid, state, C, opt)
%IKINKRESEED Correct the table's past for a change of the force's formula.
%   Everything is a DIFFERENCE added to what the table holds, never a value
%   put in its place: re-evaluating the past reproduces the stored numbers to
%   1e-8 m and not to the bit (D-163), and where nothing changes nothing may
%   move.
M = C.M;
n = state.n;
m = state.m;
h = grid.Step;
offsets = -(M - 1):0;
tk = grid.offset(state.Node);
t = arrayfun(@(k) grid.offset(state.Node + k), offsets);
[R, V] = gjToolbox.internal.coreInterpolant(state, C, offsets);

% kinkChange is the later formula minus the earlier one; the table goes along
% the step, which a backward arc takes against time (D-261).
D = zeros(n, m, M);
for j = 1:M
    D(:, :, j) = sign(h) * ...
        dyn.Source.kinkChange(t(j), R(:, :, j), V(:, :, j), tk);
end
atKink = max(abs(D(:, :, M)), [], 'all');
if atKink > 1e-6 * max(abs(D), [], 'all')
    error('gjToolbox:reseed:kink', ...
        ['%s declares a "kink" at %.17g s and its force changes there by up ' ...
         'to %.3g, so it jumps. Declare the breakpoint "restart".'], ...
        class(dyn.Source), tk, atKink);
end
D(:, :, M) = 0;
iterations = 0;
if ~any(D, 'all')
    return
end

startupDyn = dyn.withPhase(gjToolbox.Phase.Startup);
readOrder = mod(state.Slot + (0:M - 1), M) + 1;            % oldest first
A = reshape(state.Aw(:, readOrder), n, m, M);
before = zeros(n, m, M);
for j = 1:M - 1
    before(:, :, j) = startupDyn.accel(t(j), R(:, :, j), V(:, :, j));
end

dA = D;
trajectoryDone = false;                                    % as coreStartup, D-326
for iterations = 1:opt.MaxIter
    [ds, dS] = gjToolbox.internal.stencilSums(dA, zeros(n, m), zeros(n, m), ...
        C, offsets, M, h);
    new = zeros(n, m, M);
    for j = 1:M - 1
        dr = h ^ 2 * (dS(:, :, j) + ...
            gjToolbox.internal.stencilContract(dA, C.aSummed(j, :)));
        dv = h * (ds(:, :, j) + ...
            gjToolbox.internal.stencilContract(dA, C.bSummed(j, :)));
        new(:, :, j) = D(:, :, j) + (startupDyn.accel(t(j), ...
            R(:, :, j) + dr, V(:, :, j) + dv) - before(:, :, j));
    end
    if trajectoryDone
        new(:, 1, :) = dA(:, 1, :);
    end
    change = abs(new - dA);
    size1 = max(abs(A(:, 1, :) + new(:, 1, :)), [], 'all');
    trajectoryDone = trajectoryDone || ...
        max(change(:, 1, :), [], 'all') <= opt.Tol * max(size1, opt.Floor);
    residual = max(change, [], 'all');
    scale = max(max(abs(A + new), [], 'all'), opt.Floor);
    dA = new;
    if residual <= opt.Tol * scale
        break
    end
end
if residual > opt.Tol * scale
    error('gjToolbox:startup:noConvergence', ...
        ['The correction of the table at the kink at %.17g s did not converge: ' ...
         'residual %.3g against a tolerance of %.3g after %d iterations. The ' ...
         'step is too large for order %d; halve it, or lower the order.'], ...
        tk, residual, opt.Tol * scale, opt.MaxIter, C.order);
end

[ds, dS] = gjToolbox.internal.stencilSums(dA, zeros(n, m), zeros(n, m), ...
    C, offsets, M, h);
% dA is 0 at the knot, so sHalf, the first sum less a/2 there, takes ds alone.
state.Aw(:, readOrder) = reshape(A + dA, n * m, M);
state.sHalf = gjToolbox.compensated.add(state.sHalf, ds(:, :, M));
state.S = gjToolbox.compensated.add(state.S, dS(:, :, M));
end

% =========================================================================
function out = iContract(Aw, w, n, m)
%ICONTRACT Aw * w as an n-by-m page, the trajectory's rows on their own.
%   The same n-row product a single-column run makes, so the BLAS kernel
%   chosen for n*m rows cannot round column 1 differently (decision D-326,
%   as coreStep's iContractWindow). At m = 1 it is the one product.
out = Aw * w;
if m > 1
    out(1:n) = Aw(1:n, :) * w;
end
out = reshape(out, n, m);
end

% =========================================================================
function stencil = iNoStencil()
%INOSTENCIL The empty stencil the two non-restart modes report.
%   EVERY MODE REPORTS THE SAME FIELDS. A struct whose shape depends on
%   which branch produced it makes the caller test the mode again in order
%   to know what it is holding, which is the mode being decided twice.
stencil = struct('Nodes', zeros(1, 0), 'R', [], 'V', [], 'A', []);
end
