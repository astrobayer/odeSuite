function [state, out] = coreStartup(dyn, grid, R0, V0, C, opts)
%CORESTARTUP Seed the Gauss-Jackson difference table and running sums self-consistently.
%   Gauss-Jackson is not self-starting: the summed form needs the
%   accelerations at a whole stencil of M = order+1 nodes and the two
%   running sums seeded so that the corrector rows reproduce the initial
%   state exactly. This is where the accuracy of the arc is won or lost -
%   the startup error is a floor under everything that follows - so the
%   stencil is iterated to self-consistency against the coefficient tables
%   (handover L4.2, decision D-41 for the conventions).
%
%   MODES
%     "centred"   nodes -half..top about the initial node (top = half for
%                 even orders, half+1 for odd - the extra node TRAILS). What
%                 Berry and Healy prescribe; needs force evaluations BEFORE
%                 t0, which real accelerometer data do not offer.
%     "onesided"  nodes 0..order, all at or after t0. The normal case in
%                 GRACE processing. Accuracy cost: about one digit against
%                 centred on a smooth problem (measured in tStartup).
%     "seeded"    the caller supplies r and v at the M nodes of the
%                 one-sided stencil (opts.Seed.R, .V); only the sums are
%                 seeded, no iteration.
%
%   SYNTAX
%     [state, out] = gjToolbox.coreStartup(dyn, grid, R0, V0, C, opts)
%
%   INPUTS
%     dyn   gjToolbox.Dynamics [1 x 1]  Prepared.
%     grid  gjToolbox.Grid     [1 x 1]  The node grid; opts.StartNode is the
%                                     grid index of the initial state.
%     R0    double  [n x m]           Position columns at the start node.
%     V0    double  [n x m]           Velocity columns.
%     C     struct  [1 x 1]           gjToolbox.coeffTables(order).
%     opts  struct  [1 x 1]           Fields, all optional:
%       .Mode       string  "centred" (default) | "onesided" | "seeded"
%       .MaxIter    double  12 (default). NOT converging is an error.
%       .Tol        double  8*eps (default), relative: converged when
%                           max|a_new - a_old| <= Tol * max(max|a|, Floor).
%       .Floor      double  1e-30 m/s^2 (default): the explicit floor of the
%                           relative test, so a field that is identically
%                           zero converges at once instead of never.
%       .Guess      string  "taylor" (default) | "rk4": the first stencil
%                           guess, r0 + v0 tau + a0 tau^2/2 (one evaluation)
%                           or fixed-step RK4 at h (4 per step). The
%                           iteration is a contraction either way; the
%                           Taylor guess costs fewer evaluations at every
%                           step this toolbox targets (measured, tStartup).
%       .StartNode  double  0 (default). Grid index of R0, V0.
%       .Seed       struct  .R, .V double [n x m x M] for "seeded".
%
%   OUTPUTS
%     state  struct  [1 x 1]  The kernel's working state at the NEWEST node
%                             of the stencil, what gjToolbox.coreStep takes:
%       .order .M .half .top .nodes   from C (top = nodes(end))
%       .h        double  [1 x 1]  grid.Step
%       .n .m     double            state size and columns
%       .node     double  [1 x 1]  grid index of the newest table node
%       .A        double  [n*m x M]  acceleration ring buffer, one column
%                                   per slot; the newest node is in slot
%                                   .head, the oldest in the next slot
%       .head     double  [1 x 1]  slot of the newest node
%       .s .sc    double  [n x m]  first sum at the newest node and its
%                                   TwoSum compensation (D-42)
%       .S .Sc    double  [n x m]  second sum and compensation
%       .r .v     double  [n x m]  state at the newest node
%       .stencil  struct           .nodes (1 x M grid indices), .R, .V, .A
%                                   double [n x m x M], the converged stencil
%     out    struct  [1 x 1]  Diagnostics: .mode, .iterations, .residual
%                             (the last max|a_new - a_old| relative), .evals
%                             (force evaluations counted in phase startup),
%                             .guess.
%
%   ERRORS
%     gjToolbox:startup:noConvergence   MaxIter reached; the message gives
%                                       the residual, the iteration count
%                                       and the evaluations spent (v1.8
%                                       exited a 50-iteration loop
%                                       silently).
%     gjToolbox:startup:mode            Mode is not one of the three, or
%                                       Guess not one of the two.
%     gjToolbox:startup:seed            "seeded" without a Seed of size
%                                       [n x m x M].
%     gjToolbox:startup:nonFinite       A force evaluation returned NaN or
%                                       Inf during the iteration.
%
%   ALGORITHM
%     With local nodes k (from C.nodes), a_k the accelerations, b and A the
%     summed rows: the seed node j (local 0 for centred, the first node for
%     onesided and seeded) gives s_j = v_j/h - b[j,:].a, S_j = r_j/h^2 -
%     A[j,:].a; s and S propagate to the other nodes with s_k = s_{k-1} +
%     (a_{k-1} + a_k)/2, S_k = S_{k-1} + s_{k-1} + a_{k-1}/2 (and the
%     inverses backwards); every other node is reconstructed as v_k = h(s_k
%     + b[k,:].a), r_k = h^2(S_k + A[k,:].a); the accelerations are
%     re-evaluated and the loop repeats until the change satisfies the
%     test. The seed node's state is never touched. Negative h mirrors the
%     stencil in time through grid.offset.
%
%   EXAMPLE
%     dyn = gjToolbox.Dynamics(gjToolbox.referenceTwoBody());
%     g = gjToolbox.Grid(0, 60, 1000);
%     dyn.prepare(gjToolbox.DynamicsSource.context(g, StateSize = 3, ...
%         StencilSpan = [-240 60000]));
%     C = gjToolbox.coeffTables(8);
%     [state, out] = gjToolbox.coreStartup(dyn, g, [7e6; 0; 0], [0; 7.5e3; 0], C, ...
%         struct('Mode', "centred"));
%     out.iterations, out.evals
%
%   REFERENCES
%     Berry, M. M. and Healy, L. M. (2004). Implementation of Gauss-Jackson
%     integration for orbit propagation. J. Astronaut. Sci. 52(3), 331-357.
%
%   See also GJTOOLBOX.CORESTEP, GJTOOLBOX.COEFFTABLES, GJTOOLBOX.GRID.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-09-14 13:00 UTC by Claude Fable 5.1 (Anthropic).

arguments
    dyn (1, 1) gjToolbox.Dynamics
    grid (1, 1) gjToolbox.Grid
    R0 double
    V0 double
    C (1, 1) struct
    opts (1, 1) struct = struct()
end

mode     = iOpt(opts, 'Mode', "centred");
maxIter  = iOpt(opts, 'MaxIter', 12);
tol      = iOpt(opts, 'Tol', 8 * eps);
floorA   = iOpt(opts, 'Floor', 1e-30);
guess    = iOpt(opts, 'Guess', "taylor");
k0       = iOpt(opts, 'StartNode', 0);
if ~any(mode == ["centred", "onesided", "seeded"]) || ~any(guess == ["taylor", "rk4"])
    error('gjToolbox:startup:mode', ...
        'Mode must be "centred", "onesided" or "seeded" and Guess "taylor" or "rk4".');
end

[n, m] = size(R0);
h  = grid.Step;
M  = C.M;
nodes = C.nodes;                                % local, -half..top
top = nodes(end);
b = C.bSummed; A = C.aSummed;
iPhase = double(gjToolbox.Phase.Startup);
budget = dyn.Budget;
accel = dyn.Bound.accel;
if dyn.CountsColumns
    w = m;
else
    w = 1;
end

% ---- stencil layout ---------------------------------------------------------
if mode == "centred"
    local = nodes;                              % seed at local 0
    j = find(nodes == 0);
else
    local = nodes - nodes(1);                   % 0..order, seed at the first
    j = 1;
end
kGrid = k0 + local;                             % grid indices of the stencil
tau = local * h;                                % offsets from the seed node, s
tStencil = grid.offset(kGrid);                  % offsets from the grid epoch

R = zeros(n, m, M); V = zeros(n, m, M); Acc = zeros(n, m, M);
evals = 0;

% ---- first guess ---------------------------------------------------------------
switch mode
    case "seeded"
        seed = iOpt(opts, 'Seed', []);
        if ~isstruct(seed) || ~all(isfield(seed, {'R', 'V'})) ...
                || ~isequal(size(seed.R), [n m M]) || ~isequal(size(seed.V), [n m M])
            error('gjToolbox:startup:seed', ...
                'Mode "seeded" needs opts.Seed.R and .V of size [%d x %d x %d].', ...
                n, m, M);
        end
        R = seed.R; V = seed.V;
        for k = 1:M
            Acc(:, :, k) = iEval(accel, tStencil(k), R(:, :, k), V(:, :, k));
        end
        budget.count(iPhase, w * M); evals = evals + M;
    otherwise
        a0 = iEval(accel, tStencil(j), R0, V0);
        budget.count(iPhase, w); evals = evals + 1;
        if guess == "taylor"
            for k = 1:M
                R(:, :, k) = R0 + V0 * tau(k) + a0 * (tau(k)^2 / 2);
                V(:, :, k) = V0 + a0 * tau(k);
            end
        else
            R(:, :, j) = R0; V(:, :, j) = V0;
            % forward from the seed, then backward, fixed-step RK4 at h
            r = R0; v = V0; a = a0;
            for k = j + 1:M
                [r, v, a, ne] = iRk4(accel, tStencil(k - 1), r, v, a, h);
                R(:, :, k) = r; V(:, :, k) = v;
                budget.count(iPhase, w * ne); evals = evals + ne;
            end
            r = R0; v = V0; a = a0;
            for k = j - 1:-1:1
                [r, v, a, ne] = iRk4(accel, tStencil(k + 1), r, v, a, -h);
                R(:, :, k) = r; V(:, :, k) = v;
                budget.count(iPhase, w * ne); evals = evals + ne;
            end
        end
        R(:, :, j) = R0; V(:, :, j) = V0;
        Acc(:, :, j) = a0;
        for k = [1:j - 1, j + 1:M]
            Acc(:, :, k) = iEval(accel, tStencil(k), R(:, :, k), V(:, :, k));
        end
        budget.count(iPhase, w * (M - 1)); evals = evals + M - 1;
end

% ---- iterate to self-consistency ---------------------------------------------
Aflat = reshape(Acc, n * m, M);
iterations = 0; residual = NaN;
others = [1:j - 1, j + 1:M];
h2 = h * h;
while true
    % seed the sums at node j, propagate to every node
    s = zeros(n, m, M); S = zeros(n, m, M);
    s(:, :, j) = V0 / h  - reshape(Aflat * b(j, :).', n, m);
    S(:, :, j) = R0 / h2 - reshape(Aflat * A(j, :).', n, m);
    for k = j + 1:M
        s(:, :, k) = s(:, :, k - 1) + (Acc(:, :, k - 1) + Acc(:, :, k)) / 2;
        S(:, :, k) = S(:, :, k - 1) + s(:, :, k - 1) + Acc(:, :, k - 1) / 2;
    end
    for k = j - 1:-1:1
        s(:, :, k) = s(:, :, k + 1) - (Acc(:, :, k) + Acc(:, :, k + 1)) / 2;
        S(:, :, k) = S(:, :, k + 1) - s(:, :, k) - Acc(:, :, k) / 2;
    end
    if mode == "seeded"
        break                                   % states given; sums only
    end
    % reconstruct every other node from the tables
    for k = others
        V(:, :, k) = h  * (s(:, :, k) + reshape(Aflat * b(k, :).', n, m));
        R(:, :, k) = h2 * (S(:, :, k) + reshape(Aflat * A(k, :).', n, m));
    end
    Aold = Acc;
    for k = others
        Acc(:, :, k) = iEval(accel, tStencil(k), R(:, :, k), V(:, :, k));
    end
    budget.count(iPhase, w * (M - 1)); evals = evals + M - 1;
    Aflat = reshape(Acc, n * m, M);
    iterations = iterations + 1;
    scale = max(max(abs(Acc(:))), floorA);
    residual = max(abs(Acc(:) - Aold(:))) / scale;
    if residual <= tol
        break
    end
    if iterations >= maxIter
        error('gjToolbox:startup:noConvergence', ...
            ['Startup did not converge: residual %.3g (relative) after %d ' ...
             'iterations and %d force evaluations, tolerance %.3g. The step ' ...
             'is probably beyond the stability limit for this force model; ' ...
             'reduce h or the order.'], residual, iterations, evals, tol);
    end
end

% ---- the state at the newest node ---------------------------------------------
state = struct('order', C.order, 'M', M, 'half', C.half, 'top', top, 'nodes', nodes, ...
    'h', h, 'n', n, 'm', m, 'node', kGrid(M), 'A', Aflat, 'head', M, ...
    's', s(:, :, M), 'sc', zeros(n, m), 'S', S(:, :, M), 'Sc', zeros(n, m), ...
    'r', R(:, :, M), 'v', V(:, :, M), ...
    'stencil', struct('nodes', kGrid, 'R', R, 'V', V, 'A', Acc));
out = struct('mode', mode, 'iterations', iterations, 'residual', residual, ...
    'evals', evals, 'guess', guess);
end

% =========================================================================
function v = iOpt(opts, name, default)
%IOPT Field with a default.
if isfield(opts, name) && ~isempty(opts.(name))
    v = opts.(name);
else
    v = default;
end
end

% -------------------------------------------------------------------------
function a = iEval(accel, t, r, v)
%IEVAL One bound evaluation with the finiteness check the kernel owes.
a = accel(t, r, v);
if ~all(isfinite(a(:)))
    error('gjToolbox:startup:nonFinite', ...
        'The force model returned a non-finite acceleration at t = %.17g s.', t);
end
end

% -------------------------------------------------------------------------
function [r, v, a, ne] = iRk4(accel, t, r, v, a1, h)
%IRK4 One classical RK4 step of the second-order system; a1 = a(t, r, v).
r2 = r + 0.5 * h * v;            v2 = v + 0.5 * h * a1;
a2 = accel(t + 0.5 * h, r2, v2);
r3 = r + 0.5 * h * v2;           v3 = v + 0.5 * h * a2;
a3 = accel(t + 0.5 * h, r3, v3);
r4 = r + h * v3;                 v4 = v + h * a3;
a4 = accel(t + h, r4, v4);
r = r + h / 6 * (v + 2 * v2 + 2 * v3 + v4);
v = v + h / 6 * (a1 + 2 * a2 + 2 * a3 + a4);
a = accel(t + h, r, v);
ne = 4;
end
