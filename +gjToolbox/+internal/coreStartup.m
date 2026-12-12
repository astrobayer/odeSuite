function [state, report] = coreStartup(dyn, grid, R0, V0, C, opt)
%CORESTARTUP Seed the difference table and the running sums, self-consistently.
%   Gauss-Jackson is not self-starting, and this is where the accuracy of a
%   whole arc is won or lost: the startup error is a hard floor on every
%   later step, and no amount of subsequent care removes it.
%
%   WHAT IS ACTUALLY BEING SOLVED. The stencil values are a FIXED POINT: the
%   accelerations at the stencil nodes must be the accelerations of the
%   states the coefficient tables reconstruct from those same accelerations.
%   A fixed-step RK4 supplies a first guess and is then thrown away - at
%   order 8 its own error is O(h^5) against the tables' O(h^11), so what
%   makes the stencil accurate is the ITERATION, not the starter. That is
%   also why a foreign adaptive solver is the wrong tool here and why P-13
%   forbids ode113: its error is not compatible with the interpolant, and
%   its cost is unbounded and uncounted.
%
%   MEASURED COST, on the Python mirror, centred, two-body at h = 60 s:
%     order  4   41 evaluations,  8.2x the stencil,  4 iterations
%     order  8   86 evaluations,  9.6x the stencil,  5 iterations
%     order 12  126 evaluations,  9.7x the stencil,  5 iterations
%     order 14  161 evaluations, 10.7x the stencil,  6 iterations
%   All four of the RK4 evaluations per seeded node are counted (rule R6).
%   The first version of the mirror counted only the iteration and reported
%   54 where the truth is 86, which is exactly the accounting error that
%   makes a performance claim quietly wrong.
%
%   SYNTAX
%     [state, report] = gjToolbox.internal.coreStartup(dyn, grid, R0, V0, C)
%     [state, report] = gjToolbox.internal.coreStartup(..., Mode = "onesided", ...
%         BaseNode = b)
%
%   INPUTS
%     dyn   gjToolbox.Dynamics [1 x 1]  Prepared dynamics.
%     grid  gjToolbox.Grid     [1 x 1]  The time base. Only its Step and its
%                                       node indexing are used; absolute
%                                       time never enters an expression with
%                                       a step (rule R3).
%     R0    double [n x m]  Position at the BASE NODE (node 0 unless
%                           BaseNode says otherwise), m. Column 1 is the
%                           trajectory; further columns are variational.
%     V0    double [n x m]  Velocity at the base node, m/s.
%     C     struct [1 x 1]  Coefficient tables from gjToolbox.coeffTables.
%     Name-value options, all optional:
%     Mode      string [1 x 1]  One of four: "centred" (the default),
%                               "onesided" (nodes 0..M-1 after the base,
%                               never before it), "onesidedBack" (nodes
%                               -(M-1)..0, the base the NEWEST node, its
%                               state returned unchanged; no toolbox caller
%                               uses it, since a restart hangs a FORWARD
%                               stencil, decision D-57) and "seeded" (the
%                               caller's own stencil in Seed, on the same
%                               nodes as "onesidedBack", no force call).
%     BaseNode  double [1 x 1]  The absolute grid node the stencil is hung
%                               from, and the node R0 and V0 belong to.
%                               Default 0. state.Node comes back as
%                               BaseNode + max(offset), so a mid-arc
%                               restart keeps its place on the grid.
%     MaxIter   double [1 x 1]  Iteration cap. Default 12.
%     Tol       double [1 x 1]  Relative convergence tolerance. Default
%                               8*eps.
%     Floor     double [1 x 1]  Absolute floor on the acceleration scale,
%                               m/s^2. Default 0, meaning "use the measured
%                               scale". A nonzero floor is for a model that
%                               is legitimately zero somewhere.
%     Seed      struct [1 x 1]  For "seeded". Required: .A double
%                               [n x m x M], the stencil accelerations,
%                               oldest first, the newest at the base node.
%                               Optional, for a bitwise resume (D-56): .sHalf
%                               and .S, the compensated sums at the base
%                               node (gjToolbox.compensated), used only when
%                               both are present, and with them .Aw and
%                               .Slot, the ring buffer verbatim. R0 and V0
%                               are then the state returned as is.
%
%   OUTPUTS
%     state   struct [1 x 1]  The kernel's working state. Fields:
%       .Aw      double [n*m x M]  the acceleration ring buffer
%       .Slot    double [1 x 1]    column of Aw holding the NEWEST node
%       .Node    double [1 x 1]    absolute index of the newest node
%       .sHalf   struct [1 x 1]    compensated accumulator, s_n - a_n/2
%       .S       struct [1 x 1]    compensated accumulator, the second sum
%       .n .m .h .Order .M         sizes and the step
%       .Epoch .Origin             the grid's epoch and the time of its
%                                  node 0 on the axis (D-159)
%       .R .V                      state at the newest node
%     report  struct [1 x 1]  Diagnostics. Fields .Iterations, .Residual,
%                             .ForceEvals, .Mode, .Converged, and .Stencil.
%       .Stencil struct [1 x 1]  The converged stencil AS A TRAJECTORY, for
%                             the nodes at or after t0. Fields .Nodes
%                             [1 x K], .R .V .A [n x m x K]. The caller
%                             prepends these to its history, or the arc
%                             starts at the top of the stencil instead of
%                             at t0 and dense output cannot answer inside
%                             the startup at all (decision D-56).
%
%   ERRORS
%     gjToolbox:startup:mode           MODE is not one of the four.
%     gjToolbox:startup:noConvergence  The iteration did not reach Tol
%                                      within MaxIter. Reports the achieved
%                                      residual, the iteration count and the
%                                      force-evaluation cost, and suggests a
%                                      smaller step - because failing here
%                                      means the step is too large for the
%                                      order, not that the cap is too low.
%     gjToolbox:startup:unresolved     The step cannot resolve the dominant
%                                      motion: h*omega >= pi, fewer than two
%                                      steps per cycle. Beyond that the
%                                      iteration can converge to a SPURIOUS
%                                      solution, so its own convergence
%                                      stops being evidence of correctness
%                                      and a measured contraction factor
%                                      reads healthy while the answer is
%                                      wrong by tens of orbit radii.
%     gjToolbox:startup:seed           MODE is "seeded" and the supplied
%                                      stencil is missing or the wrong size.
%     gjToolbox:startup:size           R0 and V0 disagree or are empty,
%                                      the grid is too short for the
%                                      stencil, or (an internal assertion)
%                                      the stencil is not contiguous.
%
%   ALGORITHM
%     1. Guess the stencil states with a fixed-step RK4, outward from the
%        base node in both directions for "centred", forward only for
%        "onesided" and backward only for "onesidedBack". "seeded" makes
%        no force call: it takes Seed.A as the converged stencil.
%     2. Seed the sums from the EXACT relations at the base node,
%          s_0 = v_0/h   - b(0).A,      S_0 = r_0/h^2 - a(0).A
%        and propagate them to the other stencil nodes with the trapezoidal
%        recurrences.
%     3. Reconstruct r and v at every stencil node from the tables,
%        re-evaluate the accelerations there, and repeat.
%
%     THE CONVERGENCE TEST IS RELATIVE AND DIMENSIONLESS:
%          max|a_new - a_old| <= Tol * max(|a|, Floor)
%     An absolute test would mean something different for an acceleration
%     in m/s^2 and the same acceleration in km/s^2. NOT converging is an
%     ERROR, never a silent exit from the loop.
%
%     WHY MaxIter = 12 AND NOT MORE, AND THE MARGIN IS SMALL. The residual
%     falls by a factor of about 50 per iteration and reaches roundoff in
%     four to six AT h = 60 s; at larger steps it needs more. Measured on
%     fixtures.leoState, iterations to convergence:
%
%         order        h=360   h=240   h=120    h=60
%         4                9       7       5       4
%         8               12       8       6       5
%         12         refused      10       7       5
%         14         refused      11       8       5
%
%     So the cost climbs with order and with step, and at h = 360 - a usable
%     step, 15.8 per period, giving 1.4e-7 relative accuracy - ORDER 8 USES
%     THE WHOLE BUDGET. Twelve is adequate rather than generous, and
%     tContracts.tStartupConvergesAtEveryOrderItSupports asserts the
%     remaining margin so that it cannot quietly reach zero.
%
%     RAISING IT WOULD NOT BE FREE, which is why it stays at twelve: a larger
%     cap lets a step that should be refused iterate its way to a converged
%     answer, and decision D-213 records what converging to the wrong
%     solution looks like. A case that needs twenty is a case whose step is
%     wrong, which is what the error says.
%
%   EXAMPLE
%     C = gjToolbox.coeffTables(8);
%     g = gjToolbox.Grid.fromSeconds(60, 100);
%     dyn = gjToolbox.Dynamics(gjToolbox.referenceTwoBody());
%     dyn = dyn.prepare(struct());
%     [state, report] = gjToolbox.internal.coreStartup(dyn, g, ...
%         [6878e3; 0; 0], [0; 7613; 0], C);
%     report.ForceEvals
%
%   REFERENCES
%     Berry, M. M. and Healy, L. M. (2004). Implementation of Gauss-Jackson
%     integration for orbit propagation. J. Astronaut. Sci. 52(3), 331-357,
%     section 3, for the startup iteration.
%
%   See also GJTOOLBOX.INTERNAL.CORESTEP, GJTOOLBOX.INTERNAL.CORERESEED,
%   GJTOOLBOX.COEFFTABLES.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-10 17:20 UTC by Claude Opus 5 (Anthropic).

arguments
    dyn (1, 1) gjToolbox.Dynamics
    grid (1, 1) gjToolbox.Grid
    R0 double
    V0 double
    C (1, 1) struct
    opt.Mode (1, 1) string = "centred"
    opt.MaxIter (1, 1) double {mustBePositive} = 12
    opt.Tol (1, 1) double {mustBePositive} = 8 * eps
    opt.Floor (1, 1) double {mustBeNonnegative} = 0
    opt.Seed struct = struct.empty(1, 0)
    opt.BaseNode (1, 1) double {mustBeInteger} = 0
end

if ~isequal(size(R0), size(V0))
    error('gjToolbox:startup:size', ...
        'R0 is %s and V0 is %s; they must match.', ...
        mat2str(size(R0)), mat2str(size(V0)));
end
% AN EMPTY STATE HAS NOTHING TO CONVERGE. It ran the iteration on no numbers
% and reported noConvergence with a blank residual and advice to halve the
% step (decision D-285).
if isempty(R0)
    error('gjToolbox:startup:size', ...
        ['R0 and V0 are %s; the startup needs at least one state ' ...
         'component and one column.'], mat2str(size(R0)));
end
[n, m] = size(R0);
M = C.M;
h = grid.Step;

offsets = iOffsets(opt.Mode, C);
base = opt.BaseNode;
nodes = base + offsets;
% ONLY THE UPPER END IS A GRID CONSTRAINT, and adding a lower one was a
% regression: a CENTRED startup evaluates at t0 - (order/2)h BY DESIGN -
% that is what the planner's StencilSpan declares to the force model - so
% "node index below zero" is not an error, it is the documented behaviour.
% A lower bound here refused every centred startup in the toolbox.
%
% "seeded" is exempt from the check entirely: its stencil arrives from the
% caller and the model is never called on it, so a resume legitimately
% names the M-1 nodes before the new arc's node 0, which belong to the arc
% it is continuing.
if opt.Mode ~= "seeded" && max(nodes) > grid.N
    error('gjToolbox:startup:size', ...
        ['The grid has %d steps and a %s startup at order %d based at ' ...
         'node %d needs nodes %d to %d. A stencil that does not fit the ' ...
         'arc is a planning error, not something to shrink.'], ...
        grid.N, opt.Mode, C.order, base, min(nodes), max(nodes));
end

startEvals = dyn.Budget.total;
startupDyn = dyn.withPhase(gjToolbox.Phase.Startup);

if opt.Mode == "seeded"
    A = iSeededStencil(opt.Seed, n, m, M);
    iterations = 0;
    residual = 0;
else
    [A, iterations, residual] = iIterate(startupDyn, grid, R0, V0, C, ...
        offsets, base, opt);
end

% THE STEP MUST BE ABLE TO REPRESENT THE MOTION, and the corrector cannot
% establish that. Placed here, after the stencil exists, so the check reads
% accelerations that are already computed and costs no force evaluation
% (decision D-213).
iRefuseIfUnresolved(A, R0, offsets, h, C);
[state, stencil] = iAssemble(A, R0, V0, C, offsets, n, m, h, grid, ...
    base, opt.Seed);
report = struct('Iterations', iterations, 'Residual', residual, ...
    'ForceEvals', dyn.Budget.total - startEvals, 'Mode', opt.Mode, ...
    'Converged', true, 'Stencil', stencil);
end

% =========================================================================
function iRefuseIfUnresolved(A, R0, offsets, h, C)
%IREFUSEIFUNRESOLVED Refuse a step too coarse to represent the motion.
%   THE GUARD THE CONVERGENCE TEST CANNOT BE. Sweeping the step on a LEO
%   state at order 8, the band from 11.8 down to 2.4 steps per period refuses
%   with noConvergence, and then - BELOW that band - the iteration converges
%   again, to a spurious fixed point, and the run returns a position 30 to
%   117 orbit radii from the truth with nothing warning. The corrector is not
%   at fault: at under two steps per orbit it reports a contraction of
%   6.19e-05, which is true and irrelevant. It converges; it converges to the
%   wrong thing (decision D-213).
%
%   THE BOUND IS NYQUIST AND SO IT IS NOT A TOLERANCE. Fewer than two samples
%   per cycle cannot represent a cycle, whatever any residual does, so there
%   is no band here to widen and nothing to re-tune when a fixture changes.
%   Everything the suite actually runs sits at h*omega <= 0.40 against a
%   bound of pi.
%
%   OMEGA IS A CENTRAL-FORCE ESTIMATE AND THE ASSUMPTION IS NAMED RATHER THAN
%   BURIED: omega = sqrt(|a| / |r|), which is exact for a central force - at
%   the LEO fixture it gives 1.1070e-3 against the true 2*pi/T = 1.1068e-3 -
%   and is a reasonable frequency scale otherwise. Where there is no scale to
%   compare, a zero acceleration or a state at the origin, there is no
%   frequency to bound and the guard stands down: a free particle is not an
%   unresolved orbit.
%
%   INPUTS   A        double  [n x m x M]  stencil accelerations
%            R0       double  [n x m]      the base state's position
%            offsets  double  [1 x M]      node offsets; 0 is the base
%            h        double  [1 x 1]      the step, s
%            C        struct  [1 x 1]      the coefficient tables
%   OUTPUTS  (none) Raises gjToolbox:startup:unresolved, or returns.
k0 = find(offsets == 0, 1);
if isempty(k0)
    k0 = 1;
end
acc = vecnorm(A(:, :, k0), 2, 1);
scale = vecnorm(R0, 2, 1);
live = isfinite(acc) & isfinite(scale) & acc > 0 & scale > 0;
if ~any(live)
    return
end
omega = sqrt(acc(live) ./ scale(live));
[worst, k] = max(abs(h) * omega);
if worst >= pi
    error('gjToolbox:startup:unresolved', ...
        ['A step of %g s gives h*omega = %.4g at order %d, which is ' ...
         '%.2f steps per cycle of the dominant motion. Below two per ' ...
         'cycle the startup can still converge, to a SPURIOUS solution, ' ...
         'so its convergence is no longer evidence that the answer is ' ...
         'right - a measured contraction reads healthy while the result ' ...
         'is wrong by tens of orbit radii. Use a step below %.4g s.'], ...
        h, worst, C.order, 2 * pi / worst, pi / omega(k));
end
end

% =========================================================================
function offsets = iOffsets(mode, C)
%IOFFSETS The stencil node indices, relative to node 0.
switch mode
    case "centred"
        offsets = C.nodes;
    case "onesided"
        % NO EVALUATION BEFORE t0. This is the normal case in real GRACE
        % processing, where accelerometer and attitude data start at the
        % beginning of the data span and a centred stencil would ask for
        % values that do not exist. The accuracy cost is about one digit.
        offsets = 0:(C.M - 1);
    case {"seeded", "onesidedBack"}
        % THE MIRROR IMAGE: the base node is the NEWEST node of the
        % stencil, and its state comes back unchanged. That is what a
        % RESUME needs - the stored window's newest entry is the boundary
        % node (decision D-57). A RESTART does not use it: it hangs a
        % FORWARD stencil from the boundary, because every node of a
        % backward one is on the old side of the discontinuity (D-57).
        offsets = -(C.M - 1):0;
    otherwise
        error('gjToolbox:startup:mode', ...
            ['Startup mode must be "centred", "onesided", ' ...
             '"onesidedBack" or "seeded"; got "%s".'], mode);
end
end

% =========================================================================
function A = iSeededStencil(seed, n, m, M)
%ISEEDEDSTENCIL Take the caller's stencil, checking it is the right shape.
if isempty(seed) || ~isfield(seed, 'A')
    error('gjToolbox:startup:seed', ...
        ['Mode "seeded" needs opts.Seed.A, the caller''s own %d-node ' ...
         'acceleration stencil.'], M);
end
A = seed.A;
if ~isequal(size(A), [n m M])
    error('gjToolbox:startup:seed', ...
        'opts.Seed.A is %s; it must be %s.', mat2str(size(A)), ...
        mat2str([n m M]));
end
end

% =========================================================================
function [A, iterations, residual] = iIterate(dyn, grid, R0, V0, C, ...
    offsets, base, opt)
%IITERATE The fixed-point iteration on the stencil accelerations.
[n, m] = size(R0);
M = C.M;
h = grid.Step;
% THIS STARTUP'S EVALUATIONS, not the Budget's lifetime total: a Budget
% shared across a run, or across runs, has counted every earlier phase too,
% and the message below reported that as the startup's cost (D-285).
startEvals = dyn.Budget.total;

[R, V] = iRungeKuttaSeed(dyn, grid, R0, V0, offsets, base);
A = zeros(n, m, M);
for j = 1:M
    A(:, :, j) = dyn.accel(grid.offset(base + offsets(j)), R(:, :, j), ...
        V(:, :, j));
end

idx0 = find(offsets == 0, 1);
residual = Inf;
% THE TRAJECTORY STOPS WHERE IT WOULD STOP ALONE (decision D-326). Column 1
% never reads another column, so its iterates are those of a run without
% variational columns; but the test below is over every column, and a
% column still contracting kept iterating the trajectory past the pass a
% single-column run returns at, moving it by rounding. Once column 1 meets
% the test on its own it is held, and the others iterate against it. At
% m = 1 the two tests are one test and nothing is ever held.
trajectoryDone = false;
for iterations = 1:opt.MaxIter
    [s, S] = iSums(A, R0, V0, C, offsets, idx0, h);
    newA = zeros(n, m, M);
    for j = 1:M
        rj = h ^ 2 * (S(:, :, j) + iContractPages(A, C.aSummed(j, :)));
        vj = h * (s(:, :, j) + iContractPages(A, C.bSummed(j, :)));
        % BASE + OFFSET, and the missing "base" here was invisible for
        % as long as every startup began at node 0. A restart based at a
        % breakpoint then ITERATED at the start of the arc while seeding
        % from the breakpoint - so on a discontinuous model the converged
        % stencil was built out of the OLD side of the jump, which is the
        % one thing a restart exists not to do. It cost a factor of 1e9
        % in the one test that measures it.
        newA(:, :, j) = dyn.accel(grid.offset(base + offsets(j)), rj, vj);
    end
    if trajectoryDone
        newA(:, 1, :) = A(:, 1, :);
    end
    scale = max(abs(newA), [], 'all');
    residual = max(abs(newA - A), [], 'all');
    trajectoryDone = trajectoryDone || ...
        max(abs(newA(:, 1, :) - A(:, 1, :)), [], 'all') <= ...
        opt.Tol * max(max(abs(newA(:, 1, :)), [], 'all'), opt.Floor);
    A = newA;
    if residual <= opt.Tol * max(scale, opt.Floor)
        return
    end
end

error('gjToolbox:startup:noConvergence', ...
    ['The startup stencil did not converge: residual %.3g against a ' ...
     'tolerance of %.3g after %d iterations and %d force evaluations. ' ...
     'The cap is not the problem - a step this large is outside the ' ...
     'method''s contraction region at order %d. Halve the step, or lower ' ...
     'the order.'], residual, opt.Tol * max(max(abs(A), [], 'all'), ...
    opt.Floor), opt.MaxIter, dyn.Budget.total - startEvals, C.order);
end

% =========================================================================
function [R, V] = iRungeKuttaSeed(dyn, grid, R0, V0, offsets, base)
%IRUNGEKUTTASEED A fixed-step RK4 first guess, thrown away by the iteration.
[n, m] = size(R0);
M = numel(offsets);
R = zeros(n, m, M);
V = zeros(n, m, M);
idx0 = find(offsets == 0, 1);
R(:, :, idx0) = R0;
V(:, :, idx0) = V0;

for direction = [1 -1]
    want = offsets(sign(offsets) == direction);
    if isempty(want)
        continue
    end
    steps = max(abs(want));
    h = direction * grid.Step;
    r = R0;
    v = V0;
    for k = 1:steps
        t = grid.offset(base + direction * (k - 1));
        [r, v] = iRk4Step(dyn, t, r, v, h);
        j = find(offsets == direction * k, 1);
        if ~isempty(j)
            R(:, :, j) = r;
            V(:, :, j) = v;
        end
    end
end
end

% =========================================================================
function [r, v] = iRk4Step(dyn, t, r, v, h)
%IRK4STEP One classical RK4 step of r'' = a(t, r, v). Four evaluations.
k1v = dyn.accel(t, r, v);
k1r = v;
k2r = v + (h / 2) * k1v;
k2v = dyn.accel(t + h / 2, r + (h / 2) * k1r, k2r);
k3r = v + (h / 2) * k2v;
k3v = dyn.accel(t + h / 2, r + (h / 2) * k2r, k3r);
k4r = v + h * k3v;
k4v = dyn.accel(t + h, r + h * k3r, k4r);
r = r + (h / 6) * (k1r + 2 * k2r + 2 * k3r + k4r);
v = v + (h / 6) * (k1v + 2 * k2v + 2 * k3v + k4v);
end

% =========================================================================
function [s, S] = iSums(A, R0, V0, C, offsets, idx0, h)
%ISUMS The two running sums at every stencil node, from the exact relations.
[n, m, M] = size(A);
s = zeros(n, m, M);
S = zeros(n, m, M);
s(:, :, idx0) = V0 / h - iContractPages(A, C.bSummed(idx0, :));
S(:, :, idx0) = R0 / h ^ 2 - iContractPages(A, C.aSummed(idx0, :));

for j = (idx0 + 1):M
    s(:, :, j) = s(:, :, j - 1) + (A(:, :, j - 1) + A(:, :, j)) / 2;
    S(:, :, j) = S(:, :, j - 1) + s(:, :, j - 1) + A(:, :, j - 1) / 2;
end
for j = (idx0 - 1):-1:1
    s(:, :, j) = s(:, :, j + 1) - (A(:, :, j) + A(:, :, j + 1)) / 2;
    S(:, :, j) = S(:, :, j + 1) - s(:, :, j) - A(:, :, j) / 2;
end
% OFFSETS IS READ ONLY BY THE CHECK BELOW, and that is the point: the
% recurrences step from one stencil slot to the next, and the slots are
% contiguous by construction. Reading the node number in the recurrences
% instead would let a non-contiguous stencil pass silently.
assert(all(diff(offsets) == 1), ...
    'gjToolbox:startup:size', 'the stencil is not contiguous');
end

% =========================================================================
function out = iContractPages(A, row)
%ICONTRACTPAGES sum_j row(j) * A(:,:,j), as one matrix-vector product.
%   THE TRAJECTORY'S ROWS ARE CONTRACTED ON THEIR OWN when other columns ride
%   with it, by the same n-row product a single-column run makes, so that
%   the BLAS kernel chosen for n*m rows cannot round column 1 differently
%   (decision D-326, as coreStep's iContractWindow). At m = 1 this is the
%   one product it always was.
[n, m, M] = size(A);
Aw = reshape(A, n * m, M);
out = Aw * row(:);
if m > 1
    out(1:n) = Aw(1:n, :) * row(:);
end
out = reshape(out, n, m);
end

% =========================================================================
function [state, stencil] = iAssemble(A, R0, V0, C, offsets, n, m, h, ...
    grid, base, seed)
%IASSEMBLE Pack the converged stencil into the kernel's working state.
%   IT ALSO RETURNS THE STENCIL AS A TRAJECTORY, which is not bookkeeping:
%   the startup CONVERGES the state at every one of its nodes, and those
%   nodes are where the arc begins: without them a solution for [t0 t1]
%   would start at t0 + 4h and eval() could not answer before it. They are
%   the method's own output, not a guess. Decision D-56.
%
%   ONLY THE NODES AT OR AFTER t0 ARE RETURNED. iSums fills s and S from
%   idx0 upwards, so the states below it are not available here - and they
%   are outside the requested span anyway, where a centred startup's nodes
%   at negative offsets are scaffolding, not answers.
M = C.M;
idx0 = find(offsets == 0, 1);
[s, S] = iSums(A, R0, V0, C, offsets, idx0, h);

top = M;
aTop = A(:, :, top);

% A RESUME USES THE SUMS IT WAS GIVEN, which is the whole reason a
% Solution stores them. Re-deriving them from r and v at the boundary is
% algebraically the same and NOT the same to the last bit - and "the
% continuation reproduces one long run bit for bit" is the strongest
% statement available that the summed form is implemented correctly, so it
% is worth not throwing away. The compensated accumulators come across
% whole, low parts included.
resumed = ~isempty(seed) && isfield(seed, 'sHalf') && isfield(seed, 'S');
if resumed
    sHalfAcc = seed.sHalf;
    Sacc = seed.S;
    sTop = gjToolbox.compensated.value(sHalfAcc) + aTop / 2;
    STop = gjToolbox.compensated.value(Sacc);
else
    sTop = s(:, :, top);
    STop = S(:, :, top);
    sHalfAcc = gjToolbox.compensated.init(sTop - aTop / 2);
    Sacc = gjToolbox.compensated.init(STop);
end

state = struct();
if resumed && isfield(seed, 'Aw') && isfield(seed, 'Slot')
    % VERBATIM, ROTATION AND ALL. See the note in gjToolbox.propagate: the
    % stepper's matrix product follows the buffer's current rotation, and
    % rebuilding it canonically changes the order the M terms are summed
    % in, which changes the last bit.
    state.Aw = seed.Aw;
    state.Slot = seed.Slot;
else
    state.Aw = reshape(A, n * m, M);
    state.Slot = M;                % the newest node is the last slot
end
state.Node = base + offsets(end);
state.sHalf = sHalfAcc;
state.S = Sacc;
state.n = n;
state.m = m;
state.h = h;
state.Order = C.order;
state.M = M;
if resumed
    % A RESUME CONTINUES FROM THE STATE IT WAS HANDED, exactly. Rebuilding
    % r and v from the sums here is algebraically the same and not the same
    % to the last bit: the stepper produced this state with the CORRECTOR
    % row and a different permutation of the window, and the summed row
    % below reaches it by another route. Both are right; only one of them
    % reproduces one long arc bit for bit, which is the whole claim the
    % stored sums exist to support.
    state.R = R0;
    state.V = V0;
else
    state.R = h ^ 2 * (STop + iContractPages(A, C.aSummed(top, :)));
    state.V = h * (sTop + iContractPages(A, C.bSummed(top, :)));
end
state.Epoch = grid.Epoch;
% THE ORIGIN TRAVELS WITH THE STATE, as the epoch does, because the native
% kernel evaluates at t0 + node*h and has no grid to read it from (D-159).
state.Origin = grid.Origin;

keep = idx0:M;
K = numel(keep);
stencil = struct('Nodes', base + offsets(keep), ...
    'R', zeros(n, m, K), 'V', zeros(n, m, K), 'A', A(:, :, keep));
for q = 1:K
    j = keep(q);
    stencil.R(:, :, q) = h ^ 2 * (S(:, :, j) + iContractPages(A, C.aSummed(j, :)));
    stencil.V(:, :, q) = h * (s(:, :, j) + iContractPages(A, C.bSummed(j, :)));
end
end
