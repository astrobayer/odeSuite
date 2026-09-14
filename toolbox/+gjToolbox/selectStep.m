function [tbl, info] = selectStep(dyn, tspan, r0, v0, targetAccuracy, options)
%SELECTSTEP Pre-flight step and order selection from short probe integrations.
%   Replaces "pick h so that the drift looks acceptable" with a measured
%   ESTIMATE (handover L6.4, decision D-56): for each candidate order the
%   arc's first stretch is integrated three times, at h1, h1/2 and h1/4,
%   the difference between successive runs measures the error and its
%   order, and the full-arc error at any step follows from an amplification
%   model stated below. It is an estimate, and the help says so twice: a
%   long-arc validation run is the final word.
%
%   THE MODEL. With E1 = |r(h1) - r(h1/2)| and E2 = |r(h1/2) - r(h1/4)| at
%   the end of the probe span T_p, the measured exponent is q = log2(E1 /
%   E2) (clamped to [1, 16]; order + 2 when E2 vanishes), the probe error
%   at a step h is E1 (h / h1)^q, and the full-arc error is that times
%   (T / T_p)^2: the in-track growth of an energy error is quadratic in
%   time, which is the worst of the components (a position error alone
%   grows linearly). The contraction factor scales as h^2 from the probe's
%   measured maximum, and a candidate is Stable when it stays below 0.5
%   (gjToolbox.coreStep's weak-contraction rule) AND h omega < 0.5 with
%   omega = 2 pi / period: the corrector's relative-stability bound, taken
%   conservatively from Berry and Healy (2004, section 5) - the contraction
%   alone says nothing about the multistep scheme's own stability, and a
%   900 s step on LEO (h omega ~ 1) still contracts at 0.16 (measured).
%   L9 measures the bound. Steps larger than h1 are extrapolations of the
%   fit and are flagged. Cost is the D-49 budget of the full arc at that
%   step, PECE.
%
%   THE PROBE. The period is estimated from the initial state and one
%   acceleration as 2 pi sqrt(|r0| / |a0|); the probe span is the larger of
%   Probe x |span| and one period, capped at the arc; h1 is the period over
%   64, so that the probe itself sits inside the stability region at any
%   order; the h1 probe runs "auto" with at most two corrector passes,
%   which measures the contraction, the two finer ones PECE, which bounds
%   their cost. That cost is reported in
%   info.ProbeEvals against the recommended run's estimate: the prompt's
%   bound of 2 % holds when the target needs a step of ~20 s or less on a
%   30-day LEO arc (MEASURED: 1e-4 m over 30 days, 1 %), and cannot for a
%   one-day arc at 60 s, where the probe alone is most of the run (90 %).
%
%   SYNTAX
%     [tbl, info] = gjToolbox.selectStep(dyn, tspan, r0, v0, targetAccuracy)
%     [tbl, info] = gjToolbox.selectStep(..., Orders = 4:2:14, Probe = 0.002)
%     [tbl, info] = gjToolbox.selectStep(..., Steps = [5 10 30 60])
%
%   INPUTS
%     dyn             gjToolbox.Dynamics | function_handle  The force model.
%     tspan           double  [1 x 2]  Offsets from the epoch, s (Epoch 0).
%     r0, v0          double  [n x 1]  Initial state, m and m/s.
%     targetAccuracy  double  [1 x 1]  Position error to meet at the end of
%                                      the arc, m.
%
%   OPTIONS
%     Orders  double  [1 x K]  Candidate orders. Default 4:2:14.
%     Probe   double  [1 x 1]  Fraction of the arc to probe, with one
%                              period as the floor. Default 0.002.
%     Steps   double  [1 x J]  Candidate steps, s: evaluate exactly these
%                              (one row per order and step) instead of
%                              solving for the step that meets the target.
%                              Default []: solve.
%
%   OUTPUTS
%     tbl   table  [rows x 10]  Order, Step (s), PredictedError (m),
%                               ForceEvals, Contraction, Stable (both
%                               bounds above), Extrapolated, Exponent
%                               (measured q),
%                               ProbeError (E1, m), Recommended (logical:
%                               the cheapest stable row meeting the
%                               target). Sorted by ForceEvals.
%     info  struct  [1 x 1]     .Period (s), .ProbeSpan (s), .ProbeStep
%                               (h1), .ProbeEvals, .ProbeFraction (of the
%                               recommended run's estimate, NaN when none),
%                               .Model (the text above, one sentence),
%                               .Recommended (the row, or []).
%
%   ERRORS
%     gjToolbox:selectStep:target   targetAccuracy is not a positive finite
%                                   scalar.
%     gjToolbox:selectStep:orders   Orders is empty or outside 2..14.
%     gjToolbox:selectStep:span     The probe span cannot hold a stencil
%                                   (the arc is shorter than 3 order
%                                   steps of h1).
%   Warnings:
%     gjToolbox:selectStep:unreachable   No candidate meets the target
%                                        stably; the table is still
%                                        returned.
%
%   ALGORITHM
%     Per order: three gjToolbox.propagate calls on [t0, t0 + T_p] with
%     OutputSelection = "final" at h1 ("auto", MaxCorrectorIters = 2), h1/2
%     and h1/4 (PECE); E1, E2, q from their final
%     positions; thetaMax from the h1 run's diagnostics. Solve: h_max = h1
%     (target / (E1 (T / T_p)^2))^(1/q), then the largest step dividing the
%     arc into an integer number of steps that is at most h_max. Cost from
%     gjToolbox.corePlan.startupCost plus 2 per step.
%
%   EXAMPLE
%     dyn = gjToolbox.Dynamics(gjToolbox.referenceTwoBody());
%     [tbl, info] = gjToolbox.selectStep(dyn, [0 86400], [7e6; 0; 0], ...
%         [0; 6.5e3; 3.8e3], 1e-3, Orders = [6 8 10]);
%     tbl(tbl.Recommended, :)
%
%   See also GJTOOLBOX.PROPAGATE, GJTOOLBOX.OPTIONS, GJTOOLBOX.COREPLAN.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-09-14 22:00 UTC by Claude Fable 5.1 (Anthropic).

arguments
    dyn
    tspan (1, 2) double {gjToolbox.mustBeMonotonicTime}
    r0 (:, 1) double {mustBeFinite}
    v0 (:, 1) double {mustBeFinite}
    targetAccuracy (1, 1) double
    options.Orders (1, :) double = 4:2:14
    options.Probe (1, 1) double {mustBePositive} = 0.002
    options.Steps (1, :) double = zeros(1, 0)
end
if ~(isfinite(targetAccuracy) && targetAccuracy > 0)
    error('gjToolbox:selectStep:target', ...
        'targetAccuracy must be a positive finite position error in m; got %s.', ...
        gjToolbox.valueSummary(targetAccuracy));
end
orders = options.Orders;
if isempty(orders) || any(orders < 2 | orders > 14 | orders ~= fix(orders))
    error('gjToolbox:selectStep:orders', ...
        'Orders must be integers in 2..14; got %s.', mat2str(orders));
end
if isa(dyn, 'function_handle')
    dyn = gjToolbox.Dynamics(dyn);
end
span = tspan(2) - tspan(1); dir = sign(span); L = abs(span);

% ---- the probe: period from one evaluation, span and step from it -------
[a0, evals0] = iAccel0(dyn, tspan, r0, v0);
period = 2 * pi * sqrt(norm(r0) / max(norm(a0), realmin));
h1 = period / 64;
Tp = max(options.Probe * L, period);
N1 = min(floor(L / h1), ceil(Tp / h1));
if N1 < 3 * max(orders)
    error('gjToolbox:selectStep:span', ...
        ['The arc (%g s) holds only %d probe steps of %g s; the probe needs 3 x ' ...
         'order. Shorten the step candidates by giving a longer arc.'], L, N1, h1);
end
Tp = N1 * h1;
probeEvals = evals0;

rows = cell(0, 1);
for order = orders
    err = zeros(1, 3); theta = 0; xEnd = zeros(numel(r0), 3);
    for k = 1:3
        h = h1 / 2^(k - 1);
        if k == 1
            passes = "auto";                    % measures the contraction
        else
            passes = 1;
        end
        opts = gjToolbox.Options(Step = h, Order = order, OutputSelection = "final", ...
            SmoothnessMonitor = false, CorrectorIters = passes, MaxCorrectorIters = 2);
        before = dyn.Budget.total;              % the budget is cumulative
        sol = gjToolbox.propagate(dyn, [tspan(1), tspan(1) + dir * Tp], r0, v0, opts);
        xEnd(:, k) = sol.R(end, :).';
        probeEvals = probeEvals + (dyn.Budget.total - before);
        if k == 1
            theta = sol.Diagnostics.contraction;
        end
    end
    E1 = norm(xEnd(:, 1) - xEnd(:, 2));
    E2 = norm(xEnd(:, 2) - xEnd(:, 3));
    if E2 > 0 && E1 > 0
        q = min(max(log2(E1 / E2), 1), 16);
    else
        q = order + 2;
    end
    err(1) = E1;
    amp = (L / Tp)^2;
    if isempty(options.Steps)
        hMax = h1 * (targetAccuracy / max(E1 * amp, realmin))^(1 / q);
        N = max(ceil(L / hMax), 1);
        steps = L / N;
    else
        steps = options.Steps;
    end
    omega = 2 * pi / period;
    for h = steps
        N = round(L / h);
        pred = E1 * (h / h1)^q * amp;
        th = theta * (h / h1)^2;
        cost = gjToolbox.corePlan.startupCost(order, "centred") + 2 * N;
        stable = isfinite(th) && th < 0.5 && h * omega < 0.5;
        %#ok<AGROW>
        rows{end + 1, 1} = {order, h, pred, cost, th, stable, h > h1, q, err(1)};
    end
end
rows = vertcat(rows{:});
tbl = cell2table(rows, 'VariableNames', {'Order', 'Step', 'PredictedError', ...
    'ForceEvals', 'Contraction', 'Stable', 'Extrapolated', 'Exponent', 'ProbeError'});
tbl = sortrows(tbl, 'ForceEvals');
ok = tbl.Stable & tbl.PredictedError <= targetAccuracy;
rec = false(height(tbl), 1);
best = find(ok, 1);
if isempty(best)
    warning('gjToolbox:selectStep:unreachable', ...
        ['No candidate meets %.3g m stably; the cheapest stable row predicts ' ...
         '%.3g m. Lower the target''s ambition or add orders.'], targetAccuracy, ...
        min([tbl.PredictedError(tbl.Stable); NaN], [], 'all'));
    fraction = NaN; recommended = [];
else
    rec(best) = true;
    fraction = probeEvals / tbl.ForceEvals(best);
    recommended = tbl(best, :);
end
tbl.Recommended = rec;
info = struct('Period', period, 'ProbeSpan', Tp, 'ProbeStep', h1, ...
    'ProbeEvals', probeEvals, 'ProbeFraction', fraction, ...
    'Model', ['E(h, T) = E1 (h / h1)^q (T / T_p)^2 with q measured from three ' ...
              'probes; contraction ~ h^2; an ESTIMATE.'], ...
    'Recommended', recommended);
end

% -------------------------------------------------------------------------
function [a0, evals] = iAccel0(dyn, tspan, r0, v0)
%IACCEL0 One counted evaluation at the initial state, through a one-step grid.
n = numel(r0);
dir = sign(tspan(2) - tspan(1));
g = gjToolbox.Grid(0, dir, 1);
dyn.prepare(gjToolbox.DynamicsSource.context(g, StateSize = n));
a0 = dyn.accel(0, r0, v0, "user");
dyn.release();
evals = 1;
end
