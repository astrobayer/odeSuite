function [state, out] = coreStep(dyn, grid, state, C, opts)
%CORESTEP Advance the summed Gauss-Jackson table to a node: the hot path.
%   Steps the working state of gjToolbox.coreStartup from its newest node to
%   opts.StopNode (default the end of the grid), predictor-corrector with a
%   fixed step (rule R5), TwoSum-compensated running sums (rule R7, D-42),
%   the acceleration history in a ring buffer that is never shifted, and
%   every force evaluation counted (rule R6). This is the only place in the
%   toolbox where per-step cost matters; everything that can be hoisted out
%   of the loop is, and the interpreter overhead per step is measured in
%   tStep (handover L4.3).
%
%   PER STEP (n = the newest node, window = the M accelerations a_{n-M+1..n})
%     S_{n+1} = S_n + s_n + a_n/2                                   (compensated)
%     v_pred  = h   (s_n + a_n/2 + window . bPredictExplicit)         (D-41)
%     r_pred  = h^2 (S_{n+1}     + window . aPredict)
%     a_{n+1} = accel(t_{n+1}, r_pred, v_pred)                         [E]
%     repeat k times:                                               [C][E]
%       s_{n+1} = s_n + (a_n + a_{n+1})/2                              (compensated)
%       v_corr  = h   (s_{n+1} + window' . bCorrect)     window' holds a_{n+1}
%       r_corr  = h^2 (S_{n+1} + window' . aCorrect)
%       a_{n+1} = accel(t_{n+1}, r_corr, v_corr)
%     accept: the corrected state, the last evaluation in the ring.
%   k = 1 is PECE (2 evaluations per step), k = 2 PECEC (3), "auto"
%   iterates until the correction is below CorrectorTol relative, at most
%   MaxCorrectorIters, and records the contraction factor.
%
%   SYNTAX
%     [state, out] = gjToolbox.coreStep(dyn, grid, state, C, opts)
%
%   INPUTS
%     dyn    gjToolbox.Dynamics [1 x 1]  Prepared; its Bound.accel is called.
%     grid   gjToolbox.Grid     [1 x 1]  Node times are (k) * grid.Step.
%     state  struct  [1 x 1]           From gjToolbox.coreStartup (or a
%                                      previous coreStep / coreReseed).
%     C      struct  [1 x 1]           gjToolbox.coeffTables(state.order).
%     opts   struct  [1 x 1]           Fields, all optional:
%       .StopNode           double  grid.N (default). Steps until
%                                   state.node == StopNode.
%       .CorrectorIters     double | "auto"   1 (default) = PECE.
%       .CorrectorTol       double  8*eps (default), relative, for "auto".
%       .MaxCorrectorIters  double  4 (default).
%       .EstimateError      logical true (default): the Milne estimate of
%                                   the local error, per step.
%       .Store              string  "all" (default) | "none": keep R, V, A
%                                   at every accepted node in out.
%       .CheckRestart       logical true (default): after each accepted
%                                   step, ask dyn.needsRestart (only polled
%                                   when the source overrides it) and stop
%                                   at that node with out.restartAt set.
%       .Compensated        logical true (default). false disables the
%                                   compensation of s and S - a TEST HOOK
%                                   for tStep's precision comparison, never
%                                   for production.
%
%   OUTPUTS
%     state  struct  [1 x 1]  Advanced to the last accepted node (fields as
%                             in coreStartup, .stencil dropped).
%     out    struct  [1 x 1]
%       .nodes      double  [1 x K]        grid indices of the stored nodes
%       .R .V .A    double  [n x m x K]    stored history ("all"), else []
%       .lte        struct                 .position, .velocity double
%                                          [1 x K] max over the columns of
%                                          the Milne estimate, m and m/s
%                                          (NaN when EstimateError is off);
%                                          .max, .mean of position
%       .theta      double  [1 x K]        contraction factor per step
%                                          (NaN for fixed 1 corrector pass)
%       .thetaMax   double  [1 x 1]
%       .evals      struct                 .predictor, .corrector
%       .steps      double  [1 x 1]        steps taken
%       .restartAt  double  [1 x 1] | []   node at which needsRestart fired
%       .stoppedAt  double  [1 x 1]        state.node on return
%
%   ERRORS
%     gjToolbox:step:nonFinite         A force evaluation returned NaN or
%                                      Inf; the message names t.
%     gjToolbox:step:options           CorrectorIters is neither a positive
%                                      integer nor "auto", or StopNode is
%                                      not beyond state.node in the step
%                                      direction.
%   Warnings:
%     gjToolbox:step:weakContraction   Once per call: the measured
%                                      contraction factor exceeded 0.5.
%
%   ALGORITHM
%     The ring buffer is an (n*m)-by-M matrix; slot head holds the newest
%     node and slot head+1 (mod M) the oldest. The two contractions per
%     stage are ONE product of the ring with a [M x 2] block of coefficient
%     rows permuted to the current slot order, so no acceleration is ever
%     copied. Node times are grid.Origin + index * h, one add per step
%     (rule R3, D-50: the grid's exact two-part offset costs a method call
%     the hot path cannot afford). Milne: lte = c_c / (c_p -
%     c_c) (y_corr - y_pred) with the error constants of C.errorConst (see
%     gjToolbox.coreLte, whose formula this loop inlines).
%
%   EXAMPLE
%     C = gjToolbox.coeffTables(8);
%     su = struct('Mode', "onesided");
%     [state, diag] = gjToolbox.coreStartup(dyn, g, r0, v0, C, su);
%     [state, out] = gjToolbox.coreStep(dyn, g, state, C, struct('StopNode', g.N));
%     out.evals.predictor + out.evals.corrector     % 2 * steps for PECE
%
%   REFERENCES
%     Berry, M. M. and Healy, L. M. (2004). Implementation of Gauss-Jackson
%     integration for orbit propagation. J. Astronaut. Sci. 52(3), 331-357.
%
%   See also GJTOOLBOX.CORESTARTUP, GJTOOLBOX.CORELTE, GJTOOLBOX.COEFFTABLES.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-09-14 13:00 UTC by Claude Fable 5.1 (Anthropic).

arguments
    dyn (1, 1) gjToolbox.Dynamics
    grid (1, 1) gjToolbox.Grid
    state (1, 1) struct
    C (1, 1) struct
    opts (1, 1) struct = struct()
end

% ---- options ----------------------------------------------------------------------
stopNode   = iOpt(opts, 'StopNode', grid.N);
iters      = iOpt(opts, 'CorrectorIters', 1);
corrTol    = iOpt(opts, 'CorrectorTol', 8 * eps);
maxCorr    = iOpt(opts, 'MaxCorrectorIters', 4);
estimate   = iOpt(opts, 'EstimateError', true);
store      = iOpt(opts, 'Store', "all") == "all";
checkRst   = iOpt(opts, 'CheckRestart', true);
compensate = iOpt(opts, 'Compensated', true);
auto = isstring(iters) || ischar(iters);
msgIters = 'CorrectorIters must be a positive integer or "auto".';
if auto
    if string(iters) ~= "auto"
        error('gjToolbox:step:options', msgIters);
    end
    kFixed = 0;
else
    if ~isscalar(iters) || iters < 1 || iters ~= fix(iters)
        error('gjToolbox:step:options', msgIters);
    end
    kFixed = iters;
end
N = stopNode - state.node;
if N < 0 || N ~= fix(N)
    error('gjToolbox:step:options', ...
        'StopNode (%g) must be an integer at or beyond the current node (%g).', ...
        stopNode, state.node);
end

% ---- hoist everything -------------------------------------------------------------
n = state.n; m = state.m; nm = n * m;
M = state.M;
h = state.h; h2 = h * h;
origin = grid.Origin;                               % D-50: one add per step
accel = dyn.Bound.accel;
budget = dyn.Budget;
iPred = 2; iCorr = 3;                               % gjToolbox.Phase indices
if dyn.CountsColumns
    w = m;
else
    w = 1;
end
pollRestart = checkRst && iOverridesRestart(dyn.Source);
ring = state.A;                                     % nm x M
head = state.head;
s = state.s; sc = state.sc; S = state.S; Sc = state.Sc;
if ~compensate
    s = s + sc; sc = zeros(n, m); S = S + Sc; Sc = zeros(n, m);
end
r = state.r; v = state.v;
node = state.node;
aN = reshape(ring(:, head), n, m);                 % a at the newest node
predRows = [C.bPredictExplicitT, C.aPredictT];      % M x 2
corrRows = [C.bCorrectT, C.aCorrectT];              % M x 2
slots = 1:M;
ec = C.errorConst;
milneR = ec.rCorrect / (ec.rPredict - ec.rCorrect);
milneV = ec.vCorrect / (ec.vPredict - ec.vCorrect);

if store
    Rh = zeros(n, m, N); Vh = zeros(n, m, N); Ah = zeros(n, m, N);
else
    Rh = []; Vh = []; Ah = [];
end
lteR = NaN(1, N); lteV = NaN(1, N); theta = NaN(1, N);
nPred = 0; nCorr = 0;
restartAt = [];
warnedWeak = false;
K = 0;

% ---- the loop ---------------------------------------------------------------------
for step = 1:N
    t1 = origin + (node + 1) * h;
    % ---- predictor ----
    x = s + aN / 2;                                 % increment of S
    if compensate
        t = S + x; z = t - S; Sc = Sc + ((S - (t - z)) + (x - z)); S = t;
    else
        S = S + x;
    end
    pos = mod(slots - head - 1, M) + 1;             % slot -> window position
    T = ring * predRows(pos, :);                    % nm x 2
    vPred = h  * (x + reshape(T(:, 1), n, m));      % x = s + a_n/2
    rPred = h2 * (S + Sc + reshape(T(:, 2), n, m));
    aNew = accel(t1, rPred, vPred);
    nPred = nPred + 1;
    if ~all(isfinite(aNew(:)))
        error('gjToolbox:step:nonFinite', ...
            'The force model returned a non-finite acceleration at t = %.17g s.', t1);
    end
    newSlot = mod(head, M) + 1;                     % the oldest slot, overwritten
    ring(:, newSlot) = aNew(:);
    pos = mod(slots - newSlot - 1, M) + 1;
    % ---- corrector ----
    rPrev = rPred; dPrev = NaN; th = NaN;
    k = 0;
    while true
        k = k + 1;
        x = (aN + aNew) / 2;
        if compensate
            t = s + x; z = t - s; s1c = sc + ((s - (t - z)) + (x - z)); s1 = t;
        else
            s1 = s + x; s1c = sc;
        end
        T = ring * corrRows(pos, :);
        vCorr = h  * (s1 + s1c + reshape(T(:, 1), n, m));
        rCorr = h2 * (S + Sc + reshape(T(:, 2), n, m));
        aNew = accel(t1, rCorr, vCorr);
        nCorr = nCorr + 1;
        if ~all(isfinite(aNew(:)))
            error('gjToolbox:step:nonFinite', ...
                ['The force model returned a non-finite acceleration at ' ...
                 't = %.17g s.'], t1);
        end
        ring(:, newSlot) = aNew(:);
        if auto
            d = max(abs(rCorr(:) - rPrev(:)));
            if k > 1
                th = d / dPrev;
            end
            scale = max(abs(rCorr(:)));
            if d <= corrTol * scale || k >= maxCorr
                break
            end
            dPrev = d; rPrev = rCorr;
        elseif k >= kFixed
            break
        end
    end
    % ---- accept ----
    if estimate
        lteR(step) = milneR * max(abs(rCorr(:) - rPred(:)));
        lteV(step) = milneV * max(abs(vCorr(:) - vPred(:)));
    end
    theta(step) = th;
    if ~isnan(th) && th > 0.5 && ~warnedWeak
        warning('gjToolbox:step:weakContraction', ...
            ['Corrector contraction factor %.3g at node %d exceeds 0.5: the step ' ...
             'is too large for this force model.'], th, node + 1);
        warnedWeak = true;
    end
    s = s1; sc = s1c;
    head = newSlot;
    node = node + 1;
    r = rCorr; v = vCorr; aN = aNew;
    K = K + 1;
    if store
        Rh(:, :, K) = r; Vh(:, :, K) = v; Ah(:, :, K) = aN;
    end
    if pollRestart && dyn.needsRestart(t1, r, v)
        restartAt = node;
        break
    end
end

budget.count(iPred, w * nPred);
budget.count(iCorr, w * nCorr);

% ---- pack -------------------------------------------------------------------------
state.A = ring; state.head = head;
state.s = s; state.sc = sc; state.S = S; state.Sc = Sc;
state.r = r; state.v = v; state.node = node;
if isfield(state, 'stencil')
    state = rmfield(state, 'stencil');
end
if store
    Rh = Rh(:, :, 1:K); Vh = Vh(:, :, 1:K); Ah = Ah(:, :, 1:K);
end
lteR = lteR(1:K); lteV = lteV(1:K); theta = theta(1:K);
out = struct('nodes', state.node - K + (1:K), 'R', Rh, 'V', Vh, 'A', Ah, ...
    'lte', struct('position', abs(lteR), 'velocity', abs(lteV), ...
        'max', max(abs(lteR), [], 'omitnan'), 'mean', mean(abs(lteR), 'omitnan')), ...
    'theta', theta, 'thetaMax', max(theta, [], 'omitnan'), ...
    'evals', struct('predictor', nPred, 'corrector', nCorr), ...
    'steps', K, 'restartAt', restartAt, 'stoppedAt', node);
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
function tf = iOverridesRestart(source)
%IOVERRIDESRESTART True when the source's class overrides needsRestart.
mc = metaclass(source);
tf = false;
for k = 1:numel(mc.MethodList)
    mth = mc.MethodList(k);
    if strcmp(mth.Name, 'needsRestart')
        tf = ~strcmp(mth.DefiningClass.Name, 'gjToolbox.DynamicsSource');
        return
    end
end
end
