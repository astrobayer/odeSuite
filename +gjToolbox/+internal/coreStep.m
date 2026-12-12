function [state, out] = coreStep(dyn, grid, state, C, opt)
%CORESTEP The summed Gauss-Jackson stepping loop. THE HOT PATH.
%   The only place in this toolbox where per-step cost matters, and the only
%   place written for the interpreter rather than for the reader.
%
%   PER-STEP ALGORITHM, and the one subtlety that decides whether it works.
%   The summed relations are v_n = h(s_n + b(n).A) and r_n = h^2(S_n +
%   a(n).A), with s_n - s_(n-1) = (a_(n-1) + a_n)/2. Carrying s directly
%   would put a_(n+1) inside the accumulator - a value the predictor does
%   not have - so the compensated state is
%
%       sHalf = s_n - a_n/2,   which advances as   sHalf_(n+1) = sHalf_n + a_n
%       S_(n+1) = S_n + sHalf_(n+1)
%
%   both of which close BEFORE a_(n+1) exists. Then
%
%       r_pred = h^2 (S_(n+1) + aPredict     . A_win)
%       v_pred = h   (sHalf_(n+1) + bPredictStep . A_win)      [E]
%       a_(n+1) = dyn.accel(t_(n+1), r_pred, v_pred)
%       s_(n+1) = sHalf_(n+1) + a_(n+1)/2                       [C]
%       r_corr = h^2 (S_(n+1) + aCorrect . A_win2)
%       v_corr = h   (s_(n+1) + bCorrect . A_win2)              [E]
%
%   bPredictStep, NOT bPredict. The stored bPredict is the row of the
%   functional alone; the stepper also needs the a_(n+1)/2 that sits inside
%   s_(n+1), which it gets by extrapolating off the stencil - exactly, for
%   every polynomial the method integrates. Using bPredict here loses a
%   whole order and produces a trajectory that looks entirely plausible.
%   The two rows are shipped under names that cannot be confused for that
%   reason.
%
%   MEASURED, on the Python mirror of this exact arrangement:
%     polynomial exactness to 2e-16 relative for degree <= order, at orders
%     4, 8 and 13; global convergence h^(order+2) with fitted slopes 6.04,
%     7.90, 10.16, 12.12 and 14.05 at orders 4, 6, 8, 10 and 12 on a
%     two-body arc; force evaluations exactly 2 per step under PECE;
%     compensated against naive over 1e5 steps, 3.2e-14 versus 4.4e-11.
%
%   THE ORDER OF CONVERGENCE IS order+2, NOT order. P-14 states 2^order per
%   halving. That is wrong and the measurement above settles it: a stencil
%   of order+1 points integrating a second-order equation directly is of
%   global order order+2 in position, and "order" in this toolbox names the
%   DEGREE THE COEFFICIENTS ARE EXACT FOR, not the convergence exponent.
%   The two differ by two and always have.
%
%   SYNTAX
%     [state, out] = gjToolbox.internal.coreStep(dyn, grid, state, C)
%     [state, out] = gjToolbox.internal.coreStep(..., LastNode = k, ...
%         CorrectorIters = 2)
%
%   INPUTS
%     dyn    gjToolbox.Dynamics [1 x 1]  Prepared dynamics.
%     grid   gjToolbox.Grid     [1 x 1]  The time base.
%     state  struct [1 x 1]  From gjToolbox.internal.coreStartup or a previous call.
%     C      struct [1 x 1]  Coefficient tables from gjToolbox.coeffTables.
%     Name-value options, all optional:
%     LastNode          double [1 x 1]  The node to stop at, a whole node
%                                       of the grid. Default grid.N.
%     CorrectorIters    double [1 x 1]  Corrector passes per step, or
%                                       "auto". Default 1 (PECE).
%     MaxCorrectorIters double [1 x 1]  The pass cap under "auto".
%                                       Default 4.
%     CorrectorTol      double [1 x 1]  Relative convergence test under
%                                       "auto". Default 8*eps.
%     EstimateError     logical [1 x 1] Default true.
%     Collect           logical [1 x 1] Keep the history. Default true.
%     OutputFcn         function_handle Called per step as
%                                       stop = f(t, R, V, A), t an offset in
%                                       s; [] for none (the default).
%     Compensated       logical [1 x 1] Default true. False throws the
%                                       compensation away on EVERY step,
%                                       giving the naive accumulator the
%                                       summed form is measured against.
%                                       It exists so that the control for
%                                       that measurement is a real control
%                                       and not a partly compensated one
%                                       (decision D-61). Never what a run
%                                       wants.
%
%   OUTPUTS
%     state  struct [1 x 1]  Advanced to LastNode.
%     out    struct [1 x 1]  Fields:
%       .Nodes        double [1 x K]    node indices reached
%       .T            double [1 x K]    their offsets, s
%       .R .V .A      double [n x m x K] history, empty if Collect is false
%       .ForceEvals   double [1 x 1]    evaluations charged by this call
%       .Steps        double [1 x 1]    steps taken
%       .Theta        double [1 x 1]    worst corrector contraction
%                                       measured; NaN when none was
%                                       measured, which is always so at
%                                       CorrectorIters = 1 (D-233)
%       .LteMax       double [1 x 1]    largest position error estimate, m,
%                                       of the TRAJECTORY column, column 1
%       .LteMean      double [1 x 1]    mean of the same
%       .Stopped      logical [1 x 1]   the OutputFcn asked to stop
%
%   ERRORS
%     gjToolbox:step:node        LastNode is behind the current node,
%                                beyond grid.N, or not a whole node.
%     gjToolbox:step:corrector   CorrectorIters is neither a positive
%                                integer nor "auto", or MaxCorrectorIters
%                                is not a positive finite integer.
%
%   WARNINGS
%     gjToolbox:step:weakContraction  The measured corrector contraction
%                                     factor exceeded 0.5, meaning the step
%                                     is large enough that the corrector is
%                                     barely converging. Issued once per
%                                     call, with the measured value, by
%                                     gjToolbox.internal.stepReport.
%
%   ALGORITHM
%     THETA IS SAMPLED ONLY WHILE THE CORRECTOR IS STILL CONTRACTING ABOVE
%     ROUNDOFF. Once it has converged, successive deltas are differences of
%     numbers that agree to the last bit and their ratio measures rounding,
%     not contraction (decision D-58). One pass gives no ratio at all, so
%     PECE reports NaN.
%
%     THE RUNNING SUMS ARE COMPENSATED with Neumaier's two-sum, so the
%     rounding of every addition is carried rather than lost.
%
%     THE ACCELERATION HISTORY IS A RING BUFFER of M columns, held as an
%     (n*m)-by-M matrix so that a contraction is one matrix-vector product
%     and never a reshape of a permuted 3-D array. Nothing is shifted and
%     nothing is reallocated; the newest value overwrites the oldest slot
%     and the READING ORDER changes instead.
%
%     AND THE COEFFICIENTS ARE PERMUTED, NOT THE BUFFER. The window has to
%     be read oldest-first to line up with the stencil, which rotates by one
%     slot every step. Permuting the M-element coefficient row costs M
%     doubles; permuting the buffer would cost n*m*M and would do it once
%     per step for the length of the arc. The predictor's two rows are
%     packed into one M-by-2 block, so both contractions are a single
%     matrix-matrix product.
%
%     Everything else is hoisted: h, h^2, the sizes, the coefficient rows
%     and the bound function handle are locals before the loop, and there is
%     no struct field access, no property access and no anonymous function
%     inside it. The checks before the loop and the report after it are
%     shared with gjToolbox.internal.coreStepNative
%     (gjToolbox.internal.stepLastNode, gjToolbox.internal.stepReport).
%
%   EXAMPLE
%     C = gjToolbox.coeffTables(8);
%     g = gjToolbox.Grid.fromSeconds(60, 1440);
%     dyn = gjToolbox.Dynamics(gjToolbox.referenceTwoBody());
%     dyn = dyn.prepare(struct());
%     s0 = gjToolbox.internal.coreStartup(dyn, g, [6878e3; 0; 0], [0; 7613; 0], C);
%     [s1, out] = gjToolbox.internal.coreStep(dyn, g, s0, C);
%     out.ForceEvals / out.Steps        % exactly 2 under PECE
%
%   REFERENCES
%     Berry, M. M. and Healy, L. M. (2004). Implementation of Gauss-Jackson
%     integration for orbit propagation. J. Astronaut. Sci. 52(3), 331-357.
%     Neumaier, A. (1974). Rundungsfehleranalyse einiger Verfahren zur
%     Summation endlicher Summen. Z. Angew. Math. Mech. 54(1), 39-51.
%
%   See also GJTOOLBOX.INTERNAL.CORESTARTUP, GJTOOLBOX.INTERNAL.CORELTE,
%   GJTOOLBOX.INTERNAL.COREINTERPOLANT, GJTOOLBOX.INTERNAL.STEPREPORT.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-10 17:20 UTC by Claude Opus 5 (Anthropic).

arguments
    dyn (1, 1) gjToolbox.Dynamics
    grid (1, 1) gjToolbox.Grid
    state (1, 1) struct
    C (1, 1) struct
    opt.LastNode double = []
    opt.CorrectorIters = 1
    opt.MaxCorrectorIters (1, 1) double {mustBePositive} = 4
    opt.CorrectorTol (1, 1) double {mustBePositive} = 8 * eps
    opt.EstimateError (1, 1) logical = true
    opt.Collect (1, 1) logical = true
    opt.OutputFcn = []
    opt.Compensated (1, 1) logical = true
end

% THE GRID'S OWN NODES, AND WHOLE ONES: the check both steppers share.
lastNode = gjToolbox.internal.stepLastNode(opt.LastNode, state.Node, grid.N);
[iters, auto] = iResolveCorrector(opt.CorrectorIters, ...
    opt.MaxCorrectorIters);

% ---- hoist everything the loop touches -------------------------------
n = state.n;
m = state.m;
M = state.M;
h = state.h;
h2 = h * h;
aPredict = C.aPredict(:);
bPredictStep = C.bPredictStep(:);
aCorrect = C.aCorrect(:);
bCorrect = C.bCorrect(:);
predictBlock = [aPredict, bPredictStep];
correctBlock = [aCorrect, bCorrect];
Aw = state.Aw;
slot = state.Slot;
node = state.Node;
sSum = state.sHalf.sum;
sComp = state.sHalf.comp;
SSum = state.S.sum;
SComp = state.S.comp;
cP = C.errorConst.vCorrect / (C.errorConst.rPredict - C.errorConst.rCorrect);
stepDyn = dyn.withPhase(gjToolbox.Phase.Predictor);
correctorDyn = dyn.withPhase(gjToolbox.Phase.Corrector);
perm = zeros(M, 2);
perm2 = zeros(M, 2);
outputFcn = opt.OutputFcn;
hasOutput = ~isempty(outputFcn);
estimate = opt.EstimateError;
collect = opt.Collect;
% THE CONTROL FOR THE COMPENSATION CLAIM, AND IT HAS TO BE A REAL CONTROL.
% "Compensated = false" throws the correction away on EVERY step, which is
% what a naive accumulator does. Flushing the terms only now and then would
% leave the correction working between flushes and measure a fraction of the
% effect: against a genuinely naive sum the mirror measures an advantage of
% 394. Decision D-61.
compensate = opt.Compensated;
[sSum, sComp, SSum, SComp] = iFoldIfNaive(compensate, sSum, sComp, SSum, ...
    SComp);

steps = lastNode - node;
startEvals = dyn.Budget.total;

nodes = zeros(1, steps);
tOut = zeros(1, steps);
[Rh, Vh, Ah] = iAllocateHistory(collect, n, m, steps);
lteAll = zeros(1, steps);
% NaN, NOT ZERO, AND THE DIFFERENCE IS THE WHOLE OF DECISION D-233. The
% sample below is taken only while the iteration is still contracting above
% roundoff, so a run may legitimately take none - with one corrector
% iteration it never does. Seeded with 0 this field then reported the BEST
% achievable rate for "no rate was measured", and every consumer read the
% optimistic meaning. MATLAB's max omits NaN, so max(NaN, theta) is theta
% and max(NaN, NaN) is NaN: the accumulation below needs no change, and
% NaN > 0.5 is false so the weak-contraction warning stays correctly quiet.
worstTheta = NaN;
stopped = false;
taken = 0;

for k = 1:steps
    % ---- the compensated sums advance, both before a_(n+1) exists ----
    % Each is Neumaier's two-sum (Neumaier 1974): the rounding error of
    % sum + term is recovered exactly from whichever operand is larger and
    % accumulated in the "comp" part.
    aNow = reshape(Aw(:, slot), n, m);
    t1 = sSum + aNow;
    if compensate
        big = abs(sSum) >= abs(aNow);
        sComp = sComp + (big .* ((sSum - t1) + aNow) + ...
            ~big .* ((aNow - t1) + sSum));
    end
    sSum = t1;
    sHalf = sSum + sComp;

    t2 = SSum + sHalf;
    if compensate
        big = abs(SSum) >= abs(sHalf);
        SComp = SComp + (big .* ((SSum - t2) + sHalf) + ...
            ~big .* ((sHalf - t2) + SSum));
    end
    SSum = t2;
    Snext = SSum + SComp;

    % ---- one matrix multiply for both predictor contractions ---------
    readOrder = mod(slot + (0:M - 1), M) + 1;     % oldest slot first
    perm(readOrder, :) = predictBlock;
    contrib = iContractWindow(Aw, perm, n, m);
    Rp = h2 * (Snext + reshape(contrib(:, 1), n, m));
    Vp = h * (sHalf + reshape(contrib(:, 2), n, m));

    node = node + 1;
    tNext = grid.offset(node);
    A1 = stepDyn.accel(tNext, Rp, Vp);

    % ---- correct ------------------------------------------------------
    Rc = Rp;
    Vc = Vp;
    newSlot = mod(slot, M) + 1;
    readOrder2 = mod(newSlot + (0:M - 1), M) + 1;
    perm2(readOrder2, :) = correctBlock;
    prev = Inf;
    for c = 1:iters
        % THE WINDOW MUST CARRY THE NEW NODE BEFORE IT IS CONTRACTED: the
        % corrector's stencil ENDS at the node being corrected, which is
        % what makes it a corrector rather than a second predictor.
        Aw(:, newSlot) = A1(:);
        contrib2 = iContractWindow(Aw, perm2, n, m);
        sFull = sHalf + A1 / 2;
        Rnew = h2 * (Snext + reshape(contrib2(:, 1), n, m));
        Vnew = h * (sFull + reshape(contrib2(:, 2), n, m));
        delta = max(abs(Rnew - Rc), [], 'all');
        % THETA IS ONLY DEFINED WHILE THE ITERATION IS STILL CONTRACTING
        % ABOVE ROUNDOFF. Once the corrector has converged, successive
        % deltas are differences of numbers that agree to the last bit,
        % and delta/prev is the ratio of one rounding to another: with
        % three fixed iterations on a well-resolved step the reported
        % contraction came out as 8.6e304, a normal number over a
        % denormal. Below the floor the iteration has nothing left to
        % contract, so there is no rate to report and the sample is not
        % taken. Decision D-58.
        floorR = 8 * eps * max(max(abs(Rnew), [], 'all'), realmin);
        if c > 1 && prev > floorR
            worstTheta = max(worstTheta, delta / prev);
        end
        prev = delta;
        Rc = Rnew;
        Vc = Vnew;
        % THE FINAL [E] IS NOT OPTIONAL. PECE is predict, evaluate,
        % correct, EVALUATE: what enters the difference table for the next
        % step is the acceleration at the CORRECTED state, not the one at
        % the predicted state that was used to correct it. Storing the
        % latter costs an order and looks like a working integrator.
        A1 = correctorDyn.accel(tNext, Rc, Vc);
        if auto && delta <= opt.CorrectorTol * ...
                max(max(abs(Rc), [], 'all'), realmin)
            break
        end
    end
    Aw(:, newSlot) = A1(:);
    slot = newSlot;

    if estimate
        % THE TRAJECTORY COLUMN ONLY (decision D-305). Every other column
        % is variational and carries its own unit - Phi_r none, Phi_v s, a
        % sensitivity m per parameter unit - so a max over all of them
        % reported a parameter column's 3.0e-06 for a trajectory's 5.2e-09
        % m on a 900 s bucket arc. The metres a run's accuracy is about are
        % column 1's; propagate never steps any other column layout.
        lteAll(k) = max(abs(cP * (Rc(:, 1) - Rp(:, 1))));
    end

    taken = k;
    nodes(k) = node;
    tOut(k) = tNext;
    if collect
        Rh(:, :, k) = Rc;
        Vh(:, :, k) = Vc;
        Ah(:, :, k) = A1;
    end
    if hasOutput && outputFcn(tNext, Rc, Vc, A1)
        stopped = true;
        break
    end
end

state.Aw = Aw;
state.Slot = slot;
state.Node = node;
state.sHalf = struct('sum', sSum, 'comp', sComp);
state.S = struct('sum', SSum, 'comp', SComp);
if taken > 0
    state.R = Rc;
    state.V = Vc;
end

% THE WARNING AND THE OUTPUT STRUCT ARE THE ONE COPY BOTH STEPPERS SHARE.
[Rh, Vh, Ah] = iTrimHistory(collect, Rh, Vh, Ah, taken);
out = gjToolbox.internal.stepReport(nodes(1:taken), tOut(1:taken), Rh, ...
    Vh, Ah, dyn.Budget.total - startEvals, worstTheta, lteAll(1:taken), ...
    stopped);
end

% =========================================================================
function Y = iContractWindow(Aw, P, n, m)
%ICONTRACTWINDOW Aw * P, with the trajectory's rows contracted on their own.
%   THE TRAJECTORY MUST NOT DEPEND ON THE COLUMNS THAT RIDE WITH IT
%   (decision D-326). Aw * P is one BLAS product over n*m rows, and MKL
%   may pick its kernel, and with it how the first n rows are rounded, by
%   the row count - the effect coreInterpolant met across query counts. On
%   R2026a Update 5 the same arc with and without variational columns
%   stopped agreeing to the bit (tVariational, LteMean 8e-04 relative).
%   Rows 1..n are column 1 of the n-by-m state, so they are contracted by
%   the same n-row product a single-column run makes. At m = 1 this is the
%   one product it always was, to the bit.
Y = Aw * P;
if m > 1
    Y(1:n, :) = Aw(1:n, :) * P;
end
end

% =========================================================================
function [sSum, sComp, SSum, SComp] = iFoldIfNaive(compensate, sSum, sComp, ...
    SSum, SComp)
%IFOLDIFNAIVE For Compensated = false, fold the startup's correction in once.
%   Fold the correction the startup left in, once, and then carry none: a
%   control that kept a frozen residual would not be a naive sum, it would
%   be a naive sum with one free correction in it (decision D-61).
if ~compensate
    sSum = sSum + sComp;
    sComp = zeros(size(sComp));
    SSum = SSum + SComp;
    SComp = zeros(size(SComp));
end
end

% =========================================================================
function [Rh, Vh, Ah] = iAllocateHistory(collect, n, m, steps)
%IALLOCATEHISTORY The n-by-m-by-steps history arrays, or [] when not kept.
if collect
    Rh = zeros(n, m, steps);
    Vh = zeros(n, m, steps);
    Ah = zeros(n, m, steps);
else
    Rh = [];
    Vh = [];
    Ah = [];
end
end

% =========================================================================
function [Rh, Vh, Ah] = iTrimHistory(collect, Rh, Vh, Ah, taken)
%ITRIMHISTORY The first TAKEN pages of a kept history; [] stays [].
if collect
    Rh = Rh(:, :, 1:taken);
    Vh = Vh(:, :, 1:taken);
    Ah = Ah(:, :, 1:taken);
end
end

% =========================================================================
function [iters, auto] = iResolveCorrector(request, maxIters)
%IRESOLVECORRECTOR One integer, or the "auto" flag. Resolved before the loop.
% THE CAP IS A PASS COUNT, so a whole number of at least one. Under "auto" it
% is the loop bound, and 0.5 ran ZERO corrector passes: a predictor-only
% step reporting an error estimate of 0 m (decision D-285).
if ~(isnumeric(maxIters) && isscalar(maxIters) && isfinite(maxIters) && ...
        maxIters == fix(maxIters) && maxIters >= 1)
    error('gjToolbox:step:corrector', ...
        ['MaxCorrectorIters must be a positive whole number of corrector ' ...
         'passes; got %s.'], gjToolbox.valueSummary(maxIters));
end
if (isstring(request) || ischar(request)) && ...
        strcmpi(string(request), "auto")
    iters = maxIters;
    auto = true;
    return
end
if ~(isnumeric(request) && isscalar(request) && isfinite(request) && ...
        request == fix(request) && request >= 1)
    error('gjToolbox:step:corrector', ...
        ['CorrectorIters must be a positive integer or "auto"; got %s. ' ...
         '1 is PECE and 2 is PECEC.'], gjToolbox.valueSummary(request));
end
iters = request;
auto = false;
end
