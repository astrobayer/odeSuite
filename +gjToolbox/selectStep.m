function rec = selectStep(dyn, tspan, r0, v0, targetAccuracy, varargin)
%SELECTSTEP Pre-flight step-size and order selection, from a short probe.
%   The tool that replaces "pick h so that the drift looks acceptable". It
%   integrates a small fraction of the arc at a few (order, step) pairs,
%   reads the local error the Milne device reports, and extrapolates what
%   each pair would cost and achieve over the WHOLE arc.
%
%   IT IS AN ESTIMATE, and the help says so because the alternative is a
%   user who treats it as a guarantee. A long-arc validation run is still
%   the final word: the probe sees one part of one orbit, and a force model
%   whose roughness varies around the orbit - drag at perigee, eclipse
%   entries - is not represented by it.
%
%   THE AMPLIFICATION MODEL IS STATED, NOT HIDDEN. A per-step position error
%   e accumulates over N = T/h steps into a global error of about N*e, and
%   an error in the ENERGY additionally shows up in-track growing as t^2,
%   because a wrong semi-major axis is a wrong mean motion. This function
%   uses
%       globalError ~ (T/h) * lte * (1 + (T / P)^2 / 2)
%   with P the orbital period when one can be inferred from the state and
%   the amplification term dropped when it cannot - an unbound state, or
%   one that is not three-dimensional, in which case the default probe
%   steps are scaled by the arc instead of the period (decision D-287).
%   That second factor is
%   what separates a one-hour arc from a thirty-day one, and leaving it out
%   would recommend a step size that is correct for the probe and an order
%   of magnitude optimistic for the run.
%
%   SYNTAX
%     rec = gjToolbox.selectStep(dyn, tspan, r0, v0, targetAccuracy)
%     rec = gjToolbox.selectStep(..., Mu = mu, Orders = 4:2:14, Probe = 0.02)
%     rec = gjToolbox.selectStep(..., Steps = [30 60 120])
%
%   INPUTS
%     dyn             gjToolbox.Dynamics | gjToolbox.DynamicsSource |
%                     function_handle  The model, in any form
%                     gjToolbox.propagate accepts.
%     tspan           double [1 x 2]  The FULL arc, in seconds.
%     r0              double [n x 1]  Initial position, m.
%     v0              double [n x 1]  Initial velocity, m/s.
%     targetAccuracy  double [1 x 1]  Wanted position accuracy over the full
%                                     arc, in metres.
%     Orders          double [1 x K]  Orders to consider. Default 6:2:12.
%     Steps           double [1 x S]  Probe steps, s. Default, and it is
%                                     derived rather than fixed: eight
%                                     values logarithmically spaced over the
%                                     range a stability argument allows.
%                                     EVERY CANDIDATE IS SNAPPED to the
%                                     nearest step that divides the arc,
%                                     arc/round(arc/h), so that the
%                                     recommendation runs on TSPAN as it
%                                     stands; the table reports the snapped
%                                     steps (decision D-287).
%     Probe           double [1 x 1]  Fraction of the arc to integrate.
%                                     Default 0.02, at least one period.
%     Mu              double [1 x 1]  For the period estimate, m^3/s^2.
%                                     Defaults to EMPTY, not to Earth:
%                                     omitting it uses 3.986004418e14 and
%                                     WARNS, as gjToolbox.invariants does
%                                     (decisions D-70, D-253). Given, it is
%                                     one positive, finite real number.
%
%   OUTPUTS
%     rec  table [R x 7]  Sorted by cost. Variables:
%       Order           double   the order
%       Step            double   the step, s
%       PredictedError  double   position error over the full arc, m
%       ForceEvals      double   predicted evaluations for the full arc
%       Contraction     double   the measured corrector contraction factor,
%                                or NaN when none could be measured because
%                                the corrector converged below roundoff
%       Stable          logical  inside the contraction bound: a measured
%                                factor under 0.5, or an unmeasurable one,
%                                which means it converged below roundoff
%       Recommended     logical  the cheapest that meets the target
%     rec.Properties.UserData  struct [1 x 1]  The probe's own cost:
%       ProbeForceEvals  double  evaluations the probe spent, all pairs
%       ProbeFraction    double  probed length over the arc length
%       ProbeShareOfRun  double  ProbeForceEvals over the recommended
%                                pair's predicted ForceEvals
%
%   ERRORS
%     gjToolbox:selectStep:target  TARGETACCURACY is not positive and finite.
%     gjToolbox:selectStep:mu      MU is given and is not one positive,
%                                  finite real number (decision D-287).
%     gjToolbox:options:badType    MU is complex or not a number (the
%                                  common options engine, D-332); every
%                                  other problem of an option is
%                                  gjToolbox:options:<kind>.
%     gjToolbox:selectStep:probe   The probe fraction is outside (0, 1].
%     gjToolbox:selectStep:none    No candidate met the target. The message
%                                  names the best achieved and by how much
%                                  it missed, because "no answer" without a
%                                  number is not actionable.
%
%   WARNINGS
%     gjToolbox:selectStep:assumedMu  MU was omitted and Earth's value was
%                                  used for the period estimate. The
%                                  dynamics cannot report its central body,
%                                  so this states the assumption rather than
%                                  making it silently (decision D-253).
%
%   ALGORITHM
%     1 Probe. Integrate the first Probe fraction of the arc (at least one
%       period where a period can be inferred) at every candidate pair, and
%       record the largest local error and the corrector contraction.
%     2 Extrapolate, with the model above.
%     3 Cost. Predicted evaluations follow the planner's budget arithmetic
%       for the startup, copied by hand rather than called, and two
%       evaluations per step after it. They can differ from
%       gjToolbox.Plan's estimate by the centred startup's floor(order/2)
%       steps, which the planner credits and this does not.
%     4 Flag. A pair whose measured contraction exceeds 0.5 is marked
%       unstable and is never recommended, however cheap. The probe runs
%       TWO corrector iterations so that this column is a verdict: with
%       one, no rate is ever sampled and every candidate would read as
%       stable (decision D-233). A pair outside the contraction region
%       never reaches the flag - the startup refuses it and iProbe skips
%       it - so the two mechanisms are complementary, not redundant.
%
%     THE PROBE COST IS REPORTED, AND IT IS NOT SMALL. Measured on the
%     documented example - one day, default Orders and Steps, 32 candidates -
%     the probe spends 18681 force evaluations against the cheapest
%     candidate's predicted 674 for the WHOLE arc, and 1652 for the
%     recommended one, order 12 at h = 113.24 s (measured with the snapped
%     steps of decision D-287).
%
%     The reason is structural: the probe integrates Probe of the arc at
%     EVERY candidate pair, so its cost grows as
%     numel(Orders) * numel(Steps), and the small-step candidates dominate
%     it. Read UserData.ProbeForceEvals before assuming it is cheap, and
%     narrow Orders or Steps when it matters. The probe is worth its cost
%     when the arc is long - it is one period against a month - and not
%     when the arc is barely longer than the probe itself.
%
%   EXAMPLE
%     mu = 3.986004418e14;
%     rec = gjToolbox.selectStep(gjToolbox.referenceTwoBody(mu), ...
%         [0 86400], [6878e3; 0; 0], [0; 7613; 0], 1e-3, Mu = mu);
%     disp(rec(rec.Recommended, :))
%
%   REFERENCES
%     Montenbruck, O. and Gill, E. (2000). Satellite Orbits, section 4.2,
%     for the in-track amplification of an energy error.
%
%   See also GJTOOLBOX.PROPAGATE, GJTOOLBOX.INTERNAL.CORELTE, GJTOOLBOX.PLAN.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-10 19:30 UTC by Claude Opus 5 (Anthropic).

arguments
    dyn
    tspan (1, 2) double
    r0 (:, 1) double
    v0 (:, 1) double
    targetAccuracy (1, 1) double
end
arguments (Repeating)
    varargin
end
opt = gjToolbox.internal.optionsEntry("selectStep", string.empty, varargin);
mu = iValidate(targetAccuracy, opt);
arcLength = abs(tspan(2) - tspan(1));
period = iPeriod(r0, v0, mu);
probeLength = max(opt.Probe * arcLength, min(period, arcLength));

steps = iCandidateSteps(opt.Steps, period, arcLength);
[rows, probeEvals] = iProbeAll(dyn, r0, v0, opt.Orders, steps, ...
    probeLength, tspan(1), arcLength, period);
[rec, first] = iRecommend(rows, targetAccuracy, arcLength);

% The probe's own cost, reported rather than assumed.
rec.Properties.UserData = struct('ProbeForceEvals', probeEvals, ...
    'ProbeFraction', probeLength / arcLength, ...
    'ProbeShareOfRun', probeEvals / max(rec.ForceEvals(first), 1));
end

% =========================================================================
function mu = iValidate(targetAccuracy, opt)
%IVALIDATE The checks no ARGUMENTS validator expresses, and the mu used.
if ~(isfinite(targetAccuracy) && targetAccuracy > 0)
    error('gjToolbox:selectStep:target', ...
        'The target accuracy must be a positive finite number of metres; got %s.', ...
        gjToolbox.valueSummary(targetAccuracy));
end
% A NEGATIVE OR ZERO MU made every state read as unbound and the probe
% steps infinite (decision D-287).
if ~isempty(opt.Mu) && ~(isreal(opt.Mu) && isfinite(opt.Mu) && opt.Mu > 0)
    error('gjToolbox:selectStep:mu', ...
        'Mu must be one positive, finite real number, m^3/s^2; got %s.', ...
        gjToolbox.valueSummary(opt.Mu));
end
if ~(opt.Probe > 0 && opt.Probe <= 1)
    error('gjToolbox:selectStep:probe', ...
        'The probe fraction must lie in (0, 1]; got %s.', ...
        gjToolbox.valueSummary(opt.Probe));
end

mu = opt.Mu;
if isempty(mu)
    mu = gjToolbox.internal.earthConstants().Mu;
    warning('gjToolbox:selectStep:assumedMu', ...
        ['MU was not given, so Earth''s 3.986004418e14 m^3/s^2 was ' ...
         'assumed for the period estimate. The dynamics cannot report its ' ...
         'central body; pass Mu = ... to state it (decision D-253).']);
end
end

% =========================================================================
function steps = iCandidateSteps(steps, period, arcLength)
%ICANDIDATESTEPS The probe steps, derived when not given, snapped to the arc.
if isempty(steps)
    % DERIVED, NOT TABULATED. The upper end is a twentieth of a period,
    % which is where an eighth-order stencil still spans a smooth arc; the
    % lower end is a five-hundredth, below which the cost is absurd before
    % the accuracy is interesting.
    %
    % WITHOUT A PERIOD THE ARC IS THE SCALE (decision D-287): an unbound
    % or non-three-dimensional state has P = Inf, and Inf / 500 is no step.
    scale = period;
    if ~isfinite(scale)
        scale = arcLength;
    end
    steps = logspace(log10(scale / 500), log10(scale / 20), 8);
end
% SNAPPED TO DIVIDE THE ARC (decision D-287). A logspace value such as
% 113.166 s does not divide 86400 s, and gjToolbox.propagate refuses the
% recommendation with gjToolbox:grid:incommensurate. The snapped step is the
% nearest one that does, arc/round(arc/h), at least one step per arc.
steps = unique(arcLength ./ max(round(arcLength ./ abs(steps)), 1), 'stable');
end

% =========================================================================
function [rows, probeEvals] = iProbeAll(dyn, r0, v0, orders, steps, ...
        probeLength, t0, arcLength, period)
%IPROBEALL One probe per (order, step) pair, and what each predicts.
rows = cell(0, 1);
probeEvals = 0;
for order = orders
    for h = steps
        [err, theta, evals] = iProbe(dyn, r0, v0, order, h, ...
            probeLength, t0);
        probeEvals = probeEvals + evals;
        if isnan(err)
            continue
        end
        predicted = iExtrapolate(err, h, arcLength, period);
        fullEvals = iCost(order, h, arcLength);
        % STABLE MEANS ONE OF TWO MEASURED THINGS, not "theta happened to
        % be zero". Until decision D-233 theta was 0 whenever no rate was
        % sampled, so "theta < 0.5" was true for every candidate and this
        % column screened nothing - the rejection users attributed to it
        % was actually the startup refusing steps outside the contraction
        % region, which iProbe catches and skips.
        %
        % With the probe running two corrector iterations (see iProbe), a
        % NaN means the corrector converged below the roundoff floor, which
        % is the comfortable case; a number is a real rate. Both are
        % stable; neither is an absence of information.
        rows{end + 1} = {order, h, predicted, fullEvals, theta, ...
            theta < 0.5 | isnan(theta), false};                   %#ok<AGROW>
    end
end
end

% =========================================================================
function [rec, first] = iRecommend(rows, targetAccuracy, arcLength)
%IRECOMMEND The table, sorted by cost, with the cheapest that meets the target.
if isempty(rows)
    error('gjToolbox:selectStep:none', ...
        ['No candidate could be probed at all. Every (order, step) pair ' ...
         'failed to start, which means the step range is outside the ' ...
         'method''s contraction region for this problem.']);
end

rec = cell2table(vertcat(rows{:}), 'VariableNames', ...
    {'Order', 'Step', 'PredictedError', 'ForceEvals', 'Contraction', ...
     'Stable', 'Recommended'});
rec = sortrows(rec, 'ForceEvals');

meets = rec.Stable & rec.PredictedError <= targetAccuracy;
if ~any(meets)
    [best, where] = min(rec.PredictedError(rec.Stable));
    stableRows = rec(rec.Stable, :);
    error('gjToolbox:selectStep:none', ...
        ['No stable candidate reaches %.3g m over %.3g s. The best is ' ...
         'order %d at h = %.4g s, predicting %.3g m - short by a factor ' ...
         'of %.1f. Widen Orders, widen Steps, or accept less.'], ...
        targetAccuracy, arcLength, stableRows.Order(where), ...
        stableRows.Step(where), best, best / targetAccuracy);
end
first = find(meets, 1);
rec.Recommended(first) = true;
end

% =========================================================================
function P = iPeriod(r0, v0, mu)
%IPERIOD The Keplerian period, or the arc itself when there is no orbit.
if numel(r0) ~= 3
    P = Inf;
    return
end
rn = norm(r0);
energy = (v0.' * v0) / 2 - mu / rn;
if energy >= 0
    P = Inf;                        % unbound: no period to work from
    return
end
a = -mu / (2 * energy);
P = 2 * pi * sqrt(a ^ 3 / mu);
end

% =========================================================================
function [err, theta, evals] = iProbe(dyn, r0, v0, order, h, len, t0)
%IPROBE One short integration, reporting the local error and contraction.
err = NaN;
theta = NaN;
evals = 0;
N = max(round(len / h), order + 4);
try
    % TWO CORRECTOR ITERATIONS, SO THETA MEANS SOMETHING. With one there
    % is no second correction to form a ratio with, so no rate is ever
    % sampled and the Stable column above would be reporting a verdict
    % nobody made (decision D-233). The second iteration costs one extra
    % force evaluation per probe step, over opt.Probe of the arc only, and
    % it is what turns "no sample" into the informative statement that the
    % corrector converged below roundoff.
    opts = gjToolbox.Options(Order = order, Step = h, ...
        OutputSelection = "final", EstimateError = true, ...
        SmoothnessMonitor = false, CorrectorIters = 2);
    sol = gjToolbox.propagate(dyn, [t0, t0 + N * h], r0, v0, opts);
catch cause
    if startsWith(cause.identifier, 'gjToolbox:startup')
        % Outside the contraction region: not a candidate, not an error.
        % THE MATCH IS A PREFIX and so takes every gjToolbox:startup:*
        % identifier, :noConvergence and :unresolved meant here; :mode and
        % :seed cannot arise from the options built above, and :size would
        % mean r0 and v0 disagree, which then reads as "no candidate".
        return
    end
    rethrow(cause);
end
err = sol.Diagnostics.LteMax;
theta = sol.Diagnostics.Contraction;
evals = sol.Diagnostics.ForceEvals.total;
end

% =========================================================================
function e = iExtrapolate(lte, h, arcLength, period)
%IEXTRAPOLATE The stated amplification model, and nothing implicit.
steps = arcLength / abs(h);
amplification = 1;
if isfinite(period) && period > 0
    amplification = 1 + (arcLength / period) ^ 2 / 2;
end
e = steps * lte * amplification;
end

% =========================================================================
function n = iCost(order, h, arcLength)
%ICOST Predicted evaluations for the full arc, PECE at two per step.
%   A COPY OF gjToolbox.internal.corePlanLayout's iBudget, KEPT IN STEP BY
%   HAND, not a call to it: the same RK4 nodes and the same typical startup
%   iteration count, so the two agree on the startup. They are not one
%   authority, and they differ in one term - the planner credits a centred
%   startup with floor(order/2) steps it does not take, and this does not.
%   Calling the planner instead would change the reported numbers, which is
%   a numerical change and not made here (decision D-324).
M = order + 1;
rk4Nodes = M - 1;
typicalIterations = 5;
startup = 4 * rk4Nodes + M * (1 + typicalIterations);
steps = arcLength / abs(h);
n = startup + 2 * steps;
end
