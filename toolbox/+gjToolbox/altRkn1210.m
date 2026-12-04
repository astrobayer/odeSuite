function sol = altRkn1210(dyn, tspan, r0, v0, opt)
%ALTRKN1210 Adaptive Runge-Kutta-Nystrom 12(10). A ONE-STEP CROSS-CHECK.
%   The 17-stage embedded Runge-Kutta-Nystrom pair of Dormand, El-Mikkawy and
%   Prince: order 12, with an order 10 estimate that chooses the step. It is
%   here for the two things a one-step method gives that a multistep kernel
%   cannot, and it is not the recommended integrator.
%
%   WHY IT EXISTS.
%     1 IT NEEDS NO STARTUP AND NO HISTORY. Every claim the summed kernel
%       makes rests on a startup that converged and on a difference table
%       that stayed valid. This method carries neither, so where the two
%       agree they agree for reasons that share almost nothing - the
%       coefficients, the formulation, the startup and the reseed are all
%       different - and an error in any of that machinery cannot cancel.
%     2 IT CHOOSES ITS OWN STEP. On an eccentric arc the cost of a fixed
%       step is set by perigee and paid everywhere; here the step control
%       reports what the arc actually needed, which is the measurement the
%       one-step versus multistep crossover in tests/tRkn.m is built on.
%
%   WHAT IT IS NOT. It is not faster than gjToolbox.propagate on the arcs
%   this toolbox is for. A near-circular LEO arc at fixed accuracy costs the
%   summed kernel two force evaluations per step; it costs this method 17 per
%   step, and no step-size advantage is available on an orbit whose curvature
%   barely varies. The crossover is measured in tRkn rather than asserted
%   here.
%
%   IT INTEGRATES a(t, r), NOT a(t, r, v), AND SAYS SO RATHER THAN
%   PRETENDING. The published tableau is a SPECIAL Runge-Kutta-Nystrom: one
%   stage matrix, satisfying sum_j A(i,j) = c_i^2/2, and no stage velocities
%   anywhere in it. A model whose acceleration reads v needs a second matrix
%   that this method does not have and that nothing in the rows it does have
%   can supply. Such a model is REFUSED, and the refusal is measured, not
%   assumed: from the model's own da/dv wherever the dynamics has partials -
%   exact in both modes, because the central-difference fallback of a model
%   that ignores v differences two identical accelerations and returns
%   exactly zero - and from a bitwise two-point probe for a caller who
%   switched the fallback off and has none (decision D-200).
%
%   SYNTAX
%     sol = gjToolbox.altRkn1210(dyn, tspan, r0, v0)
%     sol = gjToolbox.altRkn1210(dyn, tspan, r0, v0, h)
%     sol = gjToolbox.altRkn1210(dyn, tspan, r0, v0, opts)
%
%   INPUTS
%     dyn    gjToolbox.Dynamics | gjToolbox.DynamicsSource | function_handle
%            The model. A bare @(t, r, v) is wrapped with no ceremony, and
%            must not read its third argument - see the refusal above.
%     tspan  double [1 x 2]  Offsets in seconds from opts.Epoch.
%     r0     double [n x 1]  Initial position, m.
%     v0     double [n x 1]  Initial velocity, m/s.
%     h      double [1 x 1]  REPORTING step, s. A shorthand for
%                            gjToolbox.Options(Step = h). Of the four
%                            alternatives, altRkn1210 and altStormerCowell
%                            take a bare step here; altIrkGauss and altMcpi
%                            refuse one (decision D-321).
%     opts   gjToolbox.Options [1 x 1]  The full option set. Name-value
%                            trailing arguments are NOT accepted here, as in
%                            gjToolbox.altStormerCowell: a comparison builds
%                            ONE option set and hands the same object to both
%                            integrators.
%
%   OUTPUTS
%     sol  gjToolbox.Solution [1 x 1]  The same type gjToolbox.propagate
%          returns, with ONE ROW PER GRID NODE - which is what makes it a
%          drop-in substitute for reading: eval, stm, OutputTimes, append and
%          the output selection all read rows through nodes.
%          sol.Sums.Formulation is "rkn", which is what stops
%          gjToolbox.Solution.restart from resuming it with the summed kernel
%          and what makes sol.report name the right method.
%          sol.Coefficients describes the Gauss-Jackson INTERPOLANT of order
%          opts.Order that eval and OutputTimes read, so its Source is
%          "gjToolbox.coeffData" (decision D-318).
%
%   OPTIONS
%     READ      Step - as the REPORTING step, see ALGORITHM - RelTol, AbsTol,
%               Epoch, Variational = "stm", OutputSelection, OutputTimes,
%               OutputFcn (once per node), SmoothnessMonitor, MaxForceEvals
%               (checked BEFORE each step is spent, decision D-200), and
%               Order, which names the INTERPOLANT dense output is read
%               through and has nothing to do with this method's own order of
%               12.
%     REFUSED   Events, Variational = "params" or "stm+params", an Encke
%               reference, Startup = "seeded", a dynamics bound natively, and
%               a velocity-dependent model. Each errors; none is ignored.
%     NOT READ  CorrectorIters, MaxCorrectorIters, CorrectorTol,
%               EstimateError, Startup otherwise, Parallel. A one-step
%               method has no corrector to iterate and no startup to
%               choose, its error estimate is the embedded pair and is always
%               on because the step control reads it, and Parallel belongs
%               to gjToolbox.propagateBatch, which parallelises over ARCS and
%               works on this integrator unchanged.
%
%   ERRORS
%     gjToolbox:altRkn1210:state         r0 and v0 disagree in size.
%     gjToolbox:altRkn1210:options       The fifth argument is neither a step
%                                        size nor a gjToolbox.Options.
%     gjToolbox:altRkn1210:unsupported   An option or a model asked for a
%                                        feature this method does not
%                                        implement: events, an Encke
%                                        reference, a seeded startup, a
%                                        natively bound dynamics, or
%                                        Variational beyond "stm". The
%                                        message names which.
%     gjToolbox:altRkn1210:velocityDependent
%                                        The acceleration reads v. This
%                                        tableau has no stage velocities and
%                                        cannot step such a model; the
%                                        message says which test found it.
%     gjToolbox:altRkn1210:stepFloor     The step control asked for a step
%                                        below the arc's own time resolution,
%                                        16*eps times the largest of |t| on
%                                        the arc, the span and the reporting
%                                        step, so no progress is possible.
%                                        The message names the time, the
%                                        step and the floor. Tolerances far
%                                        below what double precision
%                                        supports, and true discontinuities,
%                                        both land here. A step CLIPPED to a
%                                        node is never refused, whatever its
%                                        size: it ends on the node by
%                                        assignment (decision D-306).
%     gjToolbox:altRkn1210:budget        The next step's 17 evaluations would
%                                        pass opts.MaxForceEvals. Raised
%                                        BEFORE they are spent.
%     Every identifier gjToolbox.internal.corePlan, gjToolbox.coeffTables and
%     gjToolbox.modelVariational document is reachable through this function
%     and is not restated here.
%
%   ACCURACY
%     ORDER 12 IN THE STEP, measured by halving it rather than by tightening
%     the tolerance (decision D-200): with a working controller the global
%     error of a tolerance-driven run behaves like tol^(p/(p+1)), so the
%     slope such a run reports is about 0.92 whatever the tableau is. Loose
%     tolerances make this integrator fixed-step - every step is clipped to
%     the next node and accepted - and halving opts.Step then halves the real
%     step. tRkn measures both, and reports the second as a statement about
%     the CONTROLLER.
%
%     THE LOCAL ERROR ESTIMATE IS THE EMBEDDED PAIR, so Diagnostics.LteMax
%     and .LteMean are real numbers here and not the NaN
%     gjToolbox.altStormerCowell reports: that formulation has no error
%     constants of its own, and this one carries its estimate by
%     construction because the step control reads it.
%
%   ALGORITHM
%     One step of h from (t_n, y_n, y'_n), with f_1 the acceleration at the
%     node, which the previous step already evaluated:
%
%       Y_i    = y_n + c_i h y'_n + h^2 sum_(j<i) A(i,j) f_j
%       f_i    = f(t_n + c_i h, Y_i)                         i = 2 .. 17
%       y_(n+1)  = y_n + h y'_n + h^2 sum_i bhat_i  f_i
%       y'_(n+1) = y'_n         + h   sum_i bphat_i f_i
%
%     advancing on the HIGH-ORDER pair - local extrapolation - and estimating
%     the error from its difference against the embedded one. 17 evaluations
%     per accepted step: 16 stages plus the acceleration at the node reached,
%     which is both the row this integrator reports and the next step's first
%     stage. A rejected step costs 16 and re-uses the cached first stage. The
%     method is not FSAL: c(16) = c(17) = 1 are stages at the endpoint, not
%     at the corrected state.
%
%     THE STEP IS ADAPTIVE AND THE REPORTING GRID IS NOT. opts.Step is the
%     REPORTING step: every internal step is clipped so that it lands on the
%     next node, so the Solution has one row per node like every other
%     integrator's and is substitutable for reading. A caller who wants the
%     adaptive advantage on an eccentric arc asks for a COARSE reporting
%     step. A declared breakpoint is a node like any other and needs no
%     reseed - there is no difference table here.
%
%     THE CLOCK AND THE STATE TAKE THE SAME STEP. An unclipped step is the
%     representable difference (t + h) - t, not h, so the time a row is
%     reported at is the time its state was integrated to at any offset
%     from the epoch (decision D-306). Stepping the state by h while t
%     rounded to the spacing of doubles cost 7.4e-05 m over 5400 s of LEO
%     arc at an offset of 1e8 s, against 1.1e-08 m now and 4.0e-08 m at
%     offset 0.
%
%     THE CLIP IS NOT EVIDENCE THE CONTROLLER WANTED A SMALL STEP, and the
%     two are carried separately. An arc reporting every 60 s whose
%     controller wants 400 s would otherwise collapse to 60 s permanently
%     after the first clip and lose the whole point of the component.
%
%     PI CONTROL on the accepted step, Hairer's form: with p = 12,
%     beta = 0.4/(p+1), alpha = 1/(p+1) - 0.75 beta, safety 0.9, growth
%     clipped to [0.2, 5] accepted and [0.1, 1] rejected, and the error
%     memory updated on acceptance only. The error norm is the RMS of the
%     embedded difference over position and velocity OF THE TRAJECTORY
%     COLUMN, scaled by AbsTol + RelTol max(|y_n|, |y_(n+1)|) componentwise.
%     The variational columns ride on that step: scaling Phi's entries by a
%     position tolerance would be a units error (decision D-200).
%
%   LIMITATIONS
%     No events, no Encke, no restart, no native engine, no parameter
%     sensitivities, and no velocity-dependent model. Each is refused rather
%     than ignored. Variational = "stm" IS supported, and the velocity
%     refusal is what makes it sound: a model with Gv = 0 has an extended
%     system that is velocity-independent too.
%
%     THE VELOCITY TEST HAS ONE HOLE, and it is named rather than glossed: a
%     model whose dependence on v vanishes exactly at the initial state
%     passes it, whichever branch judged it. The test is a measurement at one
%     state, and the only alternative - repeating it at every node - would
%     spend a force evaluation per node to catch a model that is pathological
%     by construction.
%
%   EXAMPLE
%     mu = 3.986004418e14;
%     r0 = [6878e3; 0; 0];
%     v0 = [0; sqrt(mu / 6878e3); 0];
%     opts = gjToolbox.Options(Order = 8, Step = 60, RelTol = 1e-12);
%     one = gjToolbox.altRkn1210(gjToolbox.referenceTwoBody(mu), ...
%         [0 86400], r0, v0, opts);
%     many = gjToolbox.propagate(gjToolbox.referenceTwoBody(mu), ...
%         [0 86400], r0, v0, opts);
%     max(vecnorm(one.R - many.R, 2, 2))    % the two kernels, in metres
%
%   REFERENCES
%     Dormand, J. R., El-Mikkawy, M. E. A. and Prince, P. J. (1987).
%     High-order embedded Runge-Kutta-Nystrom formulae. IMA Journal of
%     Numerical Analysis 7, 423-430.
%     Hairer, E., Norsett, S. P. and Wanner, G. (1993). Solving Ordinary
%     Differential Equations I, II.4 and II.10, for the step control and the
%     Nystrom form.
%
%   See also GJTOOLBOX.RKNDATA, GJTOOLBOX.PROPAGATE,
%   GJTOOLBOX.ALTSTORMERCOWELL, GJTOOLBOX.ALTIRKGAUSS, GJTOOLBOX.COMPARE.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-16 03:05 UTC by Claude (Anthropic).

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

% THE PROBE IS CHARGED LIKE EVERYTHING ELSE, so startEvals is read before it
% and not after: an evaluation that does not appear in ForceEvals is an
% evaluation the cost comparison this file exists for would understate.
startEvals = dyn.Budget.total;
iRefuseVelocity(dyn, plan.Grid.offset(0), r0, v0);

map = plan.ColumnMap;
if opts.Variational ~= "none"
    dyn = gjToolbox.modelVariational(dyn, opts.Variational);
    dyn = dyn.prepare(struct('Span', tspan, 'StencilSpan', tspan));
end
[R0, V0] = gjToolbox.VariationalSource.initialState(map, r0, v0);

[history, diagnostics] = iRun(dyn, plan, R0, V0, opts, startEvals);
diagnostics.WallTime = toc(wall);
sol = iAssemble(plan, history, diagnostics, opts, dyn, n);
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
error('gjToolbox:altRkn1210:options', ...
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
    error('gjToolbox:altRkn1210:state', ...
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
%IREFUSEOPTIONS Every feature this method does not implement, by name.
if ~isempty(opts.Events)
    iUnsupported("Events", "locating an event needs an interpolant of " + ...
        "the STEP, and this tableau publishes none");
end
if ismember(opts.Variational, ["params", "stm+params"])
    iUnsupported("Variational = """ + opts.Variational + """", ...
        "the time-windowed scheme needs the window switching that lives " + ...
        "in gjToolbox.propagate's segment walk (decision D-187), which " + ...
        "this integrator does not have");
end
if opts.Startup == "seeded"
    iUnsupported("Startup = ""seeded""", ...
        "there is nothing to seed: a one-step method carries no history");
end
end

% =========================================================================
function iRefusePlan(plan, dyn)
%IREFUSEPLAN The refusals only the PREPARED model and the plan can see.
%   BREAKPOINTS ARE NOT AMONG THEM, unlike gjToolbox.altStormerCowell's.
%   They are grid nodes, every step is clipped to a node, and there is no
%   difference table to reseed - so honouring one costs nothing and refusing
%   it would be a refusal with no reason behind it (decision D-200).
if ~isempty(gjToolbox.EnckeSource.locate(dyn))
    iUnsupported("an Encke reference", ...
        "rectification is defined against the summed tables");
end
if plan.Engine == "native"
    iUnsupported("the native stepping engine", ...
        "csrc/gj_arc.c steps the summed form and this is a one-step form");
end
end

% =========================================================================
function iUnsupported(what, why)
%IUNSUPPORTED One identifier, one message shape, one recommendation.
error('gjToolbox:altRkn1210:unsupported', ...
    ['gjToolbox.altRkn1210 does not implement %s, because %s. It is a ' ...
     'one-step cross-check and not the production kernel; use ' ...
     'gjToolbox.propagate, which implements all of it.'], what, why);
end

% =========================================================================
function iRefuseVelocity(dyn, t0, r0, v0)
%IREFUSEVELOCITY A velocity-dependent model, MEASURED (decision D-200).
%   THE GRADIENT IS THE TEST WHEREVER THERE IS ONE, and it is exact for this
%   question in BOTH its modes: an analytic da/dv is exact by construction,
%   and the central-difference fallback of a model that ignores v differences
%   two bitwise-identical accelerations and returns exactly zero. So the
%   1e-8 the fallback is otherwise worth does not weaken this refusal.
%
%   THE PROBE BELOW IS NOT DEAD CODE. A caller who built the dynamics with
%   FiniteDifferenceFallback = false has no partials at all, by choice, and
%   that run still has to be judged.
probe = dyn.withPhase(gjToolbox.Phase.User);
if dyn.HasGradient
    [~, ~, Gv] = probe.accelAndGradient(t0, r0, v0);
    if any(Gv(:) ~= 0)
        iVelocityError(sprintf(['its %s da/dv is not zero: %d of the %d ' ...
            'entries differ from zero, the largest by %.3g'], ...
            dyn.GradientMode, nnz(Gv), numel(Gv), max(abs(Gv(:)))));
    end
    return
end

% NO PARTIALS AT ALL: TWO EVALUATIONS, COMPARED BITWISE. A model that does
% not read v returns the same bits for both; anything else has read it.
a1 = probe.accel(t0, r0, v0);
scale = max(max(abs(v0)), 1);
a2 = probe.accel(t0, r0, v0 + scale * sqrt(eps));
if ~isequaln(a1, a2)
    iVelocityError(sprintf(['perturbing v0 by %.3g m/s changed the ' ...
        'acceleration by %.3g m/s^2, so the model reads v'], ...
        scale * sqrt(eps), max(abs(a1(:) - a2(:)))));
end
end

% =========================================================================
function iVelocityError(evidence)
%IVELOCITYERROR One identifier, and the evidence that raised it.
error('gjToolbox:altRkn1210:velocityDependent', ...
    ['gjToolbox.altRkn1210 integrates a(t, r) and this model reads v - ' ...
     '%s. RKN12(10) is a SPECIAL Runge-Kutta-Nystrom: it has one stage ' ...
     'matrix and no stage velocities, so there is nothing to evaluate a ' ...
     'velocity-dependent acceleration AT. Use gjToolbox.propagate, or ' ...
     'gjToolbox.altIrkGauss, both of which step a(t, r, v).'], evidence);
end

% =========================================================================
function [history, diagnostics] = iRun(dyn, plan, R0, V0, opts, startEvals)
%IRUN The adaptive loop, node by node. The only loop in this file.
grid = plan.Grid;
N = grid.N;
[n, m] = size(R0);
tab = gjToolbox.rknData();
stages = tab.stages;
% THE TWO WEIGHT DIFFERENCES, formed once: what the embedded pair estimates
% is the difference between the two, and forming it from the difference of
% the WEIGHTS rather than of the two states is what keeps the estimate from
% being the subtraction of two nearly equal positions.
tab.dB = tab.bhat - tab.b;
tab.dBp = tab.bphat - tab.bp;

% THE CONTROLLER'S CONSTANTS, resolved once (ALGORITHM has the reasoning).
p1 = tab.order + 1;
beta = 0.4 / p1;
alpha = 1 / p1 - 0.75 * beta;
safety = 0.9;

stepDyn = dyn.withPhase(gjToolbox.Phase.Predictor);
hReport = opts.Step;
direction = sign(hReport);
% THE ARC'S OWN RESOLUTION, AT THE TIMES IT RUNS AT (decision D-306). The
% spacing of doubles near t is eps*|t|, so a step below 16 of those cannot
% place its 17 stage times apart and no controller can make progress. The
% largest |t| on the arc is in the max: with the span alone, an arc at an
% offset of 1e8 s had a floor of 1.9e-11 s against a spacing of 1.5e-8 s.
% On an arc starting at 0 the extra terms are the span itself, so the floor
% there is the one it always was.
tFirst = grid.offset(0);
tLast = grid.offset(N);
stepFloor = 16 * eps * max([abs(tFirst), abs(tLast), abs(tLast - tFirst), ...
    abs(hReport)]);

t = grid.offset(0);
R = R0;
V = V0;
A0 = stepDyn.accel(t, R, V);

Th = zeros(N + 1, 1);
Rh = zeros(n, m, N + 1);
Vh = zeros(n, m, N + 1);
Ah = zeros(n, m, N + 1);
Th(1) = t;
Rh(:, :, 1) = R;
Vh(:, :, 1) = V;
Ah(:, :, 1) = A0;
nodes = (0:N).';
kept = 1;

hCur = hReport;
errPrev = 1;
taken = 0;
rejected = 0;
hMin = Inf;
hMax = 0;
lteMax = 0;
lteSum = 0;
outputFcn = opts.OutputFcn;
hasOutput = ~isempty(outputFcn);

for k = 1:N
    tEnd = grid.offset(k);
    while true
        remaining = tEnd - t;
        if remaining == 0
            break
        end
        % THE CLIP, and the controller's own step kept beside it.
        clipped = abs(hCur) >= abs(remaining);
        if clipped
            % A CLIPPED STEP ALWAYS MAKES PROGRESS, whatever its size: it
            % ends on the node by assignment below, not by t + h. So the
            % floor is not applied to it (decision D-306). An unclipped
            % step that lands a few ulps short of a node leaves a remainder
            % far below the floor, and refusing that remainder was a
            % refusal of a run that had nothing wrong with it.
            h = remaining;
            tNew = tEnd;
        else
            h = direction * abs(hCur);
            if abs(h) < stepFloor
                iStepFloor(t, h, stepFloor);
            end
            % THE STEP THE CLOCK TAKES IS THE STEP THE STATE TAKES (decision
            % D-306). t + h rounds to the spacing of doubles near t, and
            % advancing the state by h while the clock moved by the rounded
            % amount let the two drift apart by up to eps*|t|/2 a step: 7.4e-5
            % m over 5400 s of LEO arc at an offset of 1e8 s. tNew - t is exact
            % whenever |h| <= |t| (Sterbenz), and nonzero above the floor.
            tNew = t + h;
            h = tNew - t;
        end
        iBudget(dyn, startEvals, stages, opts);

        [Rnew, Vnew, err, lte] = iStep(stepDyn, t, R, V, A0, h, tab, opts);

        if err <= 1
            taken = taken + 1;
            hMin = min(hMin, abs(h));
            hMax = max(hMax, abs(h));
            lteMax = max(lteMax, lte);
            lteSum = lteSum + lte;
            t = tNew;                     % the node exactly when clipped
            R = Rnew;
            V = Vnew;
            A0 = stepDyn.accel(t, R, V);
            fac = min(5, max(0.2, ...
                safety * err ^ (-alpha) * errPrev ^ beta));
            errPrev = max(err, 1e-4);
            grown = abs(h) * fac;
            if clipped
                % A CLIP IS NOT A MEASUREMENT OF WHAT THE ARC NEEDS: the
                % controller keeps whatever it had asked for.
                hCur = direction * max(abs(hCur), grown);
            else
                hCur = direction * grown;
            end
        else
            rejected = rejected + 1;
            hCur = direction * abs(h) * ...
                min(1, max(0.1, safety * err ^ (-1 / p1)));
        end
    end

    kept = kept + 1;
    Th(kept) = t;
    Rh(:, :, kept) = R;
    Vh(:, :, kept) = V;
    Ah(:, :, kept) = A0;
    if hasOutput && outputFcn(t, R, V, A0)
        break
    end
end

history = struct('T', Th(1:kept), 'Nodes', nodes(1:kept), ...
    'R', Rh(:, :, 1:kept), 'V', Vh(:, :, 1:kept), 'A', Ah(:, :, 1:kept), ...
    'Stages', stages);

[flagged, flagTimes] = iMonitor(history, opts);
diagnostics = struct( ...
    'ForceEvals', struct('total', dyn.Budget.total - startEvals, ...
        'byPhase', dyn.Budget.byPhase), ...
    'LteMax', lteMax, ...
    'LteMean', lteSum / max(taken, 1), ...
    'Contraction', NaN, ...
    'StartupIterations', 0, ...
    'StartupNodes', 1, ...
    'Rectifications', 0, ...
    'WallTime', 0, ...
    'DiscontinuitiesFlagged', flagged, ...
    'DiscontinuityTimes', flagTimes, ...
    'CondPhi', iCondPhi(plan, R, V), ...
    'Steps', struct('Taken', taken, 'Rejected', rejected, ...
        'Min', iFiniteOr(hMin, 0), 'Max', hMax), ...
    'Warnings', strings(0, 1));
end

% =========================================================================
function [Rnew, Vnew, err, lte] = iStep(dyn, t, R, V, A0, h, tab, opts)
%ISTEP One RKN step, and the embedded estimate that judges it.
%   THE STAGE VELOCITY HANDED TO THE MODEL IS v_n, UNCHANGED. This tableau
%   defines no stage velocities, and nothing reads the argument: that is
%   exactly what iRefuseVelocity established before the run started, and for
%   an extended system it is Gv = 0 that makes the variational columns ignore
%   it too (decision D-200).
[n, m] = size(R);
h2 = h * h;
hV = h * V;
c = tab.c;
F = zeros(n * m, tab.stages);
F(:, 1) = A0(:);
for i = 2:tab.stages
    w = tab.A(i, 1:i - 1).';
    Ri = R + c(i) * hV + h2 * reshape(F(:, 1:i - 1) * w, n, m);
    F(:, i) = reshape(dyn.accel(t + c(i) * h, Ri, V), [], 1);
end

Rnew = R + hV + h2 * reshape(F * tab.bhat, n, m);
Vnew = V + h * reshape(F * tab.bphat, n, m);

% THE ERROR IS THE TRAJECTORY COLUMN'S, in each half's own units.
dR = h2 * reshape(F * tab.dB, n, m);
dV = h * reshape(F * tab.dBp, n, m);
scaleR = opts.AbsTol + opts.RelTol * max(abs(R(:, 1)), abs(Rnew(:, 1)));
scaleV = opts.AbsTol + opts.RelTol * max(abs(V(:, 1)), abs(Vnew(:, 1)));
err = sqrt(mean([dR(:, 1) ./ scaleR; dV(:, 1) ./ scaleV] .^ 2));

% THE REPORTED LOCAL ERROR IS IN METRES, which is what Diagnostics.LteMax
% means for gjToolbox.propagate - the largest position error estimate of the
% step. The scaled err above is the CONTROLLER's number and is not it.
lte = max(abs(dR(:, 1)));
if ~isfinite(err)
    % A NaN OR Inf IS A REJECTION, not a comparison that happens to be
    % false: err <= 1 is false for NaN, but the controller would then take
    % NaN ^ -alpha as its factor and carry the NaN into the step size.
    err = Inf;
end
end

% =========================================================================
function iStepFloor(t, h, floorH)
%ISTEPFLOOR The refusal when no step can make progress.
error('gjToolbox:altRkn1210:stepFloor', ...
    ['The step control asked for %.6g s at t = %.17g s, below this arc''s ' ...
     'own time resolution of %.6g s - at that size t + h is t and no ' ...
     'progress is possible. Either RelTol and AbsTol are tighter than ' ...
     'double precision supports on this arc, or the model has a real ' ...
     'discontinuity here that no step size can integrate across; declare ' ...
     'it as a breakpoint.'], abs(h), t, floorH);
end

% =========================================================================
function iBudget(dyn, startEvals, stages, opts)
%IBUDGET The cap, checked BEFORE the step is spent (decision D-200).
%   gjToolbox.internal.corePlanLayout compares its own prediction against
%   MaxForceEvals, and that prediction is the SUMMED kernel's two
%   evaluations per step - eight times short of this method's 17. A stage
%   count known in advance is what lets this one be a pre-check rather than
%   a report of money already gone.
spent = dyn.Budget.total - startEvals;
if spent + stages > opts.MaxForceEvals
    error('gjToolbox:altRkn1210:budget', ...
        ['The next step''s %d stage evaluations would take this run to ' ...
         '%d, past opts.MaxForceEvals = %g. %d have been spent. This ' ...
         'method costs %d evaluations per accepted step where the summed ' ...
         'kernel costs 2, so a budget that fits gjToolbox.propagate does ' ...
         'not fit this integrator.'], stages, spent + stages, ...
        opts.MaxForceEvals, spent, stages);
end
end

% =========================================================================
function [flagged, flagTimes] = iMonitor(history, opts)
%IMONITOR The smoothness monitor over the node accelerations (D-193).
flagged = 0;
flagTimes = zeros(1, 0);
C = gjToolbox.coeffTables(opts.Order);
if ~opts.SmoothnessMonitor || numel(history.Nodes) < C.M
    return
end
n = size(history.A, 1);
flag = gjToolbox.internal.coreSmoothness(reshape(history.A(:, 1, :), n, []), C);
suspect = flag.SuspectDiscontinuity;
onset = suspect & ~[false, suspect(1:end - 1)];
times = reshape(history.T, 1, []);
ends = times(C.M:end);
flagged = nnz(onset);
flagTimes = ends(onset);
end

% =========================================================================
function condPhi = iCondPhi(plan, R, V)
%ICONDPHI cond(Phi) at the arc's last node, or NaN without the columns.
%   There are no closed windows here: this integrator refuses the parameter
%   columns, so the only Phi that is ever inverted is the final one.
condPhi = struct('Final', NaN, 'Closed', zeros(1, 0), 'Max', NaN);
map = plan.ColumnMap;
if ~isempty(map.PhiR)
    phiCols = [map.PhiR, map.PhiV];
    condPhi.Final = cond([R(:, phiCols); V(:, phiCols)]);
    condPhi.Max = condPhi.Final;
end
end

% =========================================================================
function x = iFiniteOr(x, fallback)
%IFINITEOR The value, or the fallback when no step was ever taken.
if ~isfinite(x)
    x = fallback;
end
end

% =========================================================================
function sol = iAssemble(plan, history, diagnostics, opts, dyn, n)
%IASSEMBLE The same Solution gjToolbox.propagate builds, MARKED.
C = gjToolbox.coeffTables(opts.Order);

% THE OUTPUT TIMES, FROM THE WHOLE HISTORY and before the output selection
% discards any of it, with the interpolant eval uses (decision D-190).
output = gjToolbox.Solution.noOutput(n);
asked = plan.OutputPolicy.InterpolationTimes(:);
if ~isempty(asked)
    rowNodes = reshape(history.Nodes, [], 1);
    [r, v, a] = gjToolbox.Solution.interpolateRows(plan.Grid, C, rowNodes, ...
        reshape(history.R(:, 1, :), n, []).', ...
        reshape(history.V(:, 1, :), n, []).', ...
        reshape(history.A(:, 1, :), n, []).', asked.', rowNodes(1), ...
        rowNodes(end));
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

% THE MARKER. There is no history to continue from - that is what "one-step"
% means - so what travels is the final state and the FORMULATION that
% produced it. Without the field, gjToolbox.Solution.restart would hand this
% to the summed kernel and resume an arc this integrator never computed.
last = size(history.R, 3);
sums = struct('Formulation', "rkn", 'Stages', history.Stages, ...
    'R', history.R(:, :, last), 'V', history.V(:, :, last));

sol = gjToolbox.Solution(struct( ...
    'Grid', plan.Grid, ...
    'T', T, ...
    'Nodes', nodes, ...
    'R', Rtraj, ...
    'V', Vtraj, ...
    'A', Atraj, ...
    'RColumns', Y, ...
    'VColumns', Yv, ...
    'ColumnMap', plan.ColumnMap, ...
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
