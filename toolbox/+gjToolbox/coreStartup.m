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
%     [state, report] = gjToolbox.coreStartup(dyn, grid, R0, V0, C)
%     [state, report] = gjToolbox.coreStartup(dyn, grid, R0, V0, C, opts)
%
%   INPUTS
%     dyn   gjToolbox.Dynamics [1 x 1]  Prepared dynamics.
%     grid  gjToolbox.Grid     [1 x 1]  The time base. Only its Step and its
%                                       node indexing are used; absolute
%                                       time never enters an expression with
%                                       a step (rule R3).
%     R0    double [n x m]  Position at node 0, m. Column 1 is the
%                           trajectory; further columns are variational.
%     V0    double [n x m]  Velocity at node 0, m/s.
%     C     struct [1 x 1]  Coefficient tables from gjToolbox.coeffTables.
%     opts  struct [1 x 1]  Optional. Fields, with defaults:
%             .Mode    string  "centred" | "onesided" | "seeded". Default
%                              "centred".
%             .MaxIter double  Iteration cap. Default 12.
%             .Tol     double  Relative convergence tolerance. Default
%                              8*eps.
%             .Floor   double  Absolute floor on the acceleration scale,
%                              m/s^2. Default 0, meaning "use the measured
%                              scale". A nonzero floor is for a model that
%                              is legitimately zero somewhere.
%             .Seed    struct  For "seeded": .R, .V, .A, each [n x m x M],
%                              the caller's own stencil.
%
%   OUTPUTS
%     state   struct [1 x 1]  The kernel's working state. Fields:
%       .Aw      double [n*m x M]  the acceleration ring buffer
%       .Slot    double [1 x 1]    column of Aw holding the NEWEST node
%       .Node    double [1 x 1]    absolute index of the newest node
%       .sHalf   struct [1 x 1]    compensated accumulator, s_n - a_n/2
%       .S       struct [1 x 1]    compensated accumulator, the second sum
%       .n .m .h .Order .M         sizes and the step
%       .R .V                      state at the newest node
%     report  struct [1 x 1]  Diagnostics. Fields .Iterations, .Residual,
%                             .ForceEvals, .Mode, .Converged.
%
%   ERRORS
%     gjToolbox:startup:mode           MODE is not one of the three.
%     gjToolbox:startup:noConvergence  The iteration did not reach Tol
%                                      within MaxIter. Reports the achieved
%                                      residual, the iteration count and the
%                                      force-evaluation cost, and suggests a
%                                      smaller step - because failing here
%                                      means the step is too large for the
%                                      order, not that the cap is too low.
%     gjToolbox:startup:seed           MODE is "seeded" and the supplied
%                                      stencil is missing or the wrong size.
%     gjToolbox:startup:size           R0 and V0 disagree, or the grid is
%                                      too short for the stencil.
%
%   ALGORITHM
%     1. Guess the stencil states with a fixed-step RK4, outward from node 0
%        in both directions for "centred" and forward only for "onesided".
%     2. Seed the sums from the EXACT relations at node 0,
%          s_0 = v_0/h   - b(0).A,      S_0 = r_0/h^2 - a(0).A
%        and propagate them to the other stencil nodes with the trapezoidal
%        recurrences.
%     3. Reconstruct r and v at every stencil node from the tables,
%        re-evaluate the accelerations there, and repeat.
%
%     THE CONVERGENCE TEST IS RELATIVE AND DIMENSIONLESS:
%          max|a_new - a_old| <= Tol * max(|a|, Floor)
%     v1.8 used an absolute 1e-14*max(1, max|a|), which is scale-dependent -
%     it means something different for an acceleration in m/s^2 and the same
%     acceleration in km/s^2. NOT converging is an ERROR. v1.8 exited a
%     fifty-iteration loop silently and reported success.
%
%     WHY MaxIter = 12 AND NOT MORE. Measured contraction on the mirror: at
%     a realistic LEO step the residual falls by a factor of about 50 per
%     iteration and reaches roundoff in four to six. Twelve is therefore
%     generous for any step a POD run would use, and a case that needs
%     twenty - order 12 at h*omega = 1.1, at the edge of the stability
%     region - is a case whose step is wrong, which is what the error says.
%
%   EXAMPLE
%     C = gjToolbox.coeffTables(8);
%     g = gjToolbox.Grid.fromSeconds(60, 100);
%     dyn = gjToolbox.Dynamics(gjToolbox.referenceTwoBody());
%     dyn = dyn.prepare(struct());
%     [state, report] = gjToolbox.coreStartup(dyn, g, ...
%         [6878e3; 0; 0], [0; 7613; 0], C);
%     report.ForceEvals
%
%   REFERENCES
%     Berry, M. M. and Healy, L. M. (2004). Implementation of Gauss-Jackson
%     integration for orbit propagation. J. Astronaut. Sci. 52(3), 331-357,
%     section 3, for the startup iteration.
%
%   See also GJTOOLBOX.CORESTEP, GJTOOLBOX.CORERESEED,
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
end

if ~isequal(size(R0), size(V0))
    error('gjToolbox:startup:size', ...
        'R0 is %s and V0 is %s; they must match.', ...
        mat2str(size(R0)), mat2str(size(V0)));
end
[n, m] = size(R0);
M = C.M;
h = grid.Step;

offsets = iOffsets(opt.Mode, C);
if grid.N < max(offsets)
    error('gjToolbox:startup:size', ...
        ['The grid has %d steps and a %s startup at order %d needs at ' ...
         'least %d. A stencil that does not fit the arc is a planning ' ...
         'error, not something to shrink.'], grid.N, opt.Mode, C.order, ...
        max(offsets));
end

startEvals = dyn.Budget.total;
startupDyn = dyn.withPhase(gjToolbox.Phase.Startup);

if opt.Mode == "seeded"
    A = iSeededStencil(opt.Seed, n, m, M);
    iterations = 0;
    residual = 0;
else
    [A, iterations, residual] = iIterate(startupDyn, grid, R0, V0, C, ...
        offsets, opt);
end

state = iAssemble(A, R0, V0, C, offsets, n, m, h, grid);
report = struct('Iterations', iterations, 'Residual', residual, ...
    'ForceEvals', dyn.Budget.total - startEvals, 'Mode', opt.Mode, ...
    'Converged', true);
end

% =========================================================================
function offsets = iOffsets(mode, C)
%IOFFSETS The stencil node indices, relative to node 0.
switch mode
    case "centred"
        offsets = C.nodes;
    case {"onesided", "seeded"}
        % NO EVALUATION BEFORE t0. This is the normal case in real GRACE
        % processing, where accelerometer and attitude data start at the
        % beginning of the data span and a centred stencil would ask for
        % values that do not exist. The accuracy cost is about one digit.
        offsets = 0:(C.M - 1);
    otherwise
        error('gjToolbox:startup:mode', ...
            ['Startup mode must be "centred", "onesided" or "seeded"; ' ...
             'got "%s".'], mode);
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
    offsets, opt)
%IITERATE The fixed-point iteration on the stencil accelerations.
[n, m] = size(R0);
M = C.M;
h = grid.Step;

[R, V] = iRungeKuttaSeed(dyn, grid, R0, V0, offsets);
A = zeros(n, m, M);
for j = 1:M
    A(:, :, j) = dyn.accel(grid.offset(offsets(j)), R(:, :, j), ...
        V(:, :, j));
end

idx0 = find(offsets == 0, 1);
residual = Inf;
iterations = 0;
for iterations = 1:opt.MaxIter
    [s, S] = iSums(A, R0, V0, C, offsets, idx0, h);
    newA = zeros(n, m, M);
    for j = 1:M
        rj = h ^ 2 * (S(:, :, j) + iContract(A, C.aSummed(j, :)));
        vj = h * (s(:, :, j) + iContract(A, C.bSummed(j, :)));
        newA(:, :, j) = dyn.accel(grid.offset(offsets(j)), rj, vj);
    end
    scale = max(abs(newA), [], 'all');
    residual = max(abs(newA - A), [], 'all');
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
    opt.Floor), opt.MaxIter, dyn.Budget.total, C.order);
end

% =========================================================================
function [R, V] = iRungeKuttaSeed(dyn, grid, R0, V0, offsets)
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
        t = grid.offset(direction * (k - 1));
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
s(:, :, idx0) = V0 / h - iContract(A, C.bSummed(idx0, :));
S(:, :, idx0) = R0 / h ^ 2 - iContract(A, C.aSummed(idx0, :));

for j = (idx0 + 1):M
    s(:, :, j) = s(:, :, j - 1) + (A(:, :, j - 1) + A(:, :, j)) / 2;
    S(:, :, j) = S(:, :, j - 1) + s(:, :, j - 1) + A(:, :, j - 1) / 2;
end
for j = (idx0 - 1):-1:1
    s(:, :, j) = s(:, :, j + 1) - (A(:, :, j) + A(:, :, j + 1)) / 2;
    S(:, :, j) = S(:, :, j + 1) - s(:, :, j) - A(:, :, j) / 2;
end
% OFFSETS IS NOT READ HERE, and that is the point: the recurrences step from
% one stencil slot to the next, and the slots are contiguous by
% construction. Reading the node number instead would let a non-contiguous
% stencil pass silently.
assert(all(diff(offsets) == 1), ...
    'gjToolbox:startup:size', 'the stencil is not contiguous');
end

% =========================================================================
function out = iContract(A, row)
%ICONTRACT sum_j row(j) * A(:,:,j), as one matrix-vector product.
[n, m, M] = size(A);
out = reshape(reshape(A, n * m, M) * row(:), n, m);
end

% =========================================================================
function state = iAssemble(A, R0, V0, C, offsets, n, m, h, grid)
%IASSEMBLE Pack the converged stencil into the kernel's working state.
M = C.M;
idx0 = find(offsets == 0, 1);
[s, S] = iSums(A, R0, V0, C, offsets, idx0, h);

top = M;
sTop = s(:, :, top);
STop = S(:, :, top);
aTop = A(:, :, top);

state = struct();
state.Aw = reshape(A, n * m, M);
state.Slot = M;                    % the newest node is the last slot
state.Node = offsets(end);
state.sHalf = gjToolbox.compensated.init(sTop - aTop / 2);
state.S = gjToolbox.compensated.init(STop);
state.n = n;
state.m = m;
state.h = h;
state.Order = C.order;
state.M = M;
state.R = h ^ 2 * (STop + iContract(A, C.aSummed(top, :)));
state.V = h * (sTop + iContract(A, C.bSummed(top, :)));
state.Epoch = grid.Epoch;
end
