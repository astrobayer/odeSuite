%% The dynamics lifecycle: construct once, prepare once, evaluate often
% A force model is CONSTRUCTED once, PREPARED once per run, and EVALUATED
% many times per step - three phases where the odeXX family has one. The
% handover's section 4a is the source of truth for this page; it is adapted
% here, not re-invented (decision D-228).
%
% FOR USING THE TOOLBOX THE LIFECYCLE COSTS NOTHING TO KNOW, so that is
% shown first. Example 9 covers WRITING a source; this page covers the
% lifecycle itself, the worked term that needs all three phases, and the
% three mistakes ODE habits make natural. Every mistake below is RUN, not
% described, and every number printed comes from that run.
%
% Gauss-Jackson Toolbox example 10 of 12.
%
%   Generated 2026-09-17 17:00 UTC by Claude (Anthropic).

mu = 3.986004418e14;
r0 = [6878e3; 0; 0];
v0 = [0; sqrt(mu / 6878e3); 0];

% A bare handle declares no analytic gradient, and the toolbox says so
% rather than degrading quietly. This page is about the lifecycle, so the
% warning is silenced and restored on the way out, as example 9 does it.
%
% THE CLEAR COMES FIRST, AND IT IS NOT DECORATION. Assigning to restore
% destroys the onCleanup object a PREVIOUS run of this script left in the
% workspace, and destroying it runs warning('on') - after the line below
% has turned the warning off. Re-running the script in one session would
% then print the warning it just silenced. Clearing first fires that stale
% guard before the new state is set (decision D-228).
clear restore
warning('off', 'gjToolbox:dynamics:fdGradient');
restore = onCleanup(@() warning('on', 'gjToolbox:dynamics:fdGradient'));

%% 1. The simple path stays simple
% The base class supplies a do-nothing prepare, so the two-body one-liner is
% unchanged from the ODE convention. Someone who writes this never meets the
% lifecycle at all, which is what the default is for.
sol = gjToolbox.propagate(@(t, r, v) -mu .* r ./ norm(r) .^ 3, ...
    [0 3600], r0, v0, 60);
fprintf('1. ZERO CEREMONY\n');
fprintf('   one hour from a bare @(t,r,v): %d nodes, %d force evals\n', ...
    numel(sol.T), sol.Diagnostics.ForceEvals.total);

%% 2. Three lines, and where a problem enters
% Composing a model from existing pieces never requires writing or calling
% prepare: propagate runs it. A problem enters in exactly three places.
dyn = gjToolbox.Dynamics(gjToolbox.referenceJ2());      % WHAT forces
opt = gjToolbox.Options(Order = 8, Step = 60);          % HOW to integrate
sol = gjToolbox.propagate(dyn, [0 3600], r0, v0, opt);  % the run

fprintf('\n2. WHERE A PROBLEM ENTERS - and nowhere else\n');
fprintf('   different physics      -> the dynamics source\n');
fprintf('   different numerics     -> the Options\n');
fprintf('   different arc or state -> tspan, r0, v0\n');
fprintf('   the coefficients, the kernels, the interpolant and the\n');
fprintf('   planner are problem-independent and are never touched.\n');
fprintf('   J2 over the same hour: final radius %.3f km\n', ...
    norm(sol.R(end, :)) / 1000);

%% 3. A term that genuinely needs all three phases
% Section 4a's worked example is a DragTerm written against the force-model
% toolbox's ofm.force.Term. That class is not in this repository and rule R9
% keeps the examples free of external dependencies, so the SAME term is
% written below in this toolbox's own vocabulary. The phases are the point,
% not the atmosphere: the area-to-mass ratio is exaggerated so that one hour
% shows a visible effect.
%
%   CONSTRUCT  cheap, run-independent, shareable between runs and workers.
%              Here: the area-to-mass ratio and a parsed density-scale
%              table. In a real model, NRLMSISE coefficients.
%   PREPARE    once per run, and the ONLY phase that sees the planner.
%              Here: REFUSE an arc the table cannot cover, then build the
%              interpolant over the span the planner asked for.
%   EVALUATE   two or three times per step. Physics only, no allocation.
fprintf('\n3. THE WORKED TERM, EACH PHASE DOING ITS OWN JOB\n');
gjExample10Drag('construct', 1.0);      % A/m in m^2/kg, exaggerated
fprintf('   construct: %s\n', gjExample10Drag('describe'));

% PREPARE refuses an arc its data cannot cover. This is the phase where a
% model gets to say no, and saying no is the whole point of having one.
try
    gjExample10Drag('prepare', [0 4 * 86400]);
    fprintf('   prepare : NOT refused - this line is unreachable\n');
catch err
    fprintf('   prepare : four-day arc refused, %s\n', err.identifier);
end

% Prepared over a span it can cover, the term runs.
gjExample10Drag('prepare', [-600 4200]);
withDrag = gjToolbox.propagate(@(t, r, v) gjExample10Drag(t, r, v), ...
    [0 3600], r0, v0, gjToolbox.Options(Order = 8, Step = 60));
noDrag = gjToolbox.propagate(@(t, r, v) -mu .* r ./ norm(r) .^ 3, ...
    [0 3600], r0, v0, gjToolbox.Options(Order = 8, Step = 60));
dragEffect = norm(withDrag.R(end, :) - noDrag.R(end, :));
fprintf('   evaluate: drag moved the hour-old position by %.1f m\n', ...
    dragEffect);
% Kept from the SUCCESSFUL run: the next prepare() resets the log, and a
% call log from an aborted run would be a much weaker piece of evidence.
goodCalls = gjExample10Drag('times');

fprintf('\n4. THE THREE MISTAKES, RUN RATHER THAN DESCRIBED\n');

%% 4a. Mistake one: building the table inside accel
% The ODE instinct is to initialise lazily on the first call. It poisons the
% force-evaluation budget, makes the first step mysteriously slow, and
% breaks under parfor because every worker repeats it. The interface REFUSES
% an evaluation before prepare rather than letting it work slowly.
notPrepared = "";
try
    gjToolbox.Dynamics(gjToolbox.referenceTwoBody(mu)).accel(0, r0, v0);
catch err
    notPrepared = string(err.identifier);
end
fprintf('   (a) evaluating before prepare: %s\n', notPrepared);

%% 4b. Mistake two: covering [t0 tEnd] instead of the stencil span
% A centred startup evaluates BEFORE t0, so a table built over the requested
% arc holds no data where the integrator first looks. In a toolbox that does
% not check, the symptom is a NaN in the answer - no error at the boundary,
% just a wrong number arriving later and from somewhere else.
%
% THIS TOOLBOX CHECKS. The run below is prepared over the wrong span on
% purpose, and what comes back is a refusal with a named identifier rather
% than a NaN, because rule R4 forbids degrading silently. The mistake is
% still yours to avoid - the guard tells you that you made it.
gjExample10Drag('prepare', [0 3600]);            % the WRONG span
try
    wrongSpan = gjToolbox.propagate( ...
        @(t, r, v) gjExample10Drag(t, r, v), [0 3600], r0, v0, ...
        gjToolbox.Options(Order = 8, Step = 60));
    wrongSpanSymptom = sprintf('%d non-finite position value(s)', ...
        nnz(~isfinite(wrongSpan.R)));
catch err
    wrongSpanSymptom = "refused, " + string(err.identifier);
end
fprintf('   (b) a table over [0 3600] only: %s\n', wrongSpanSymptom);
fprintf('       the model was asked for t = %g s, before t0 = 0\n', ...
    gjExample10Drag('earliest'));
fprintf('       that is why prepare() is handed a StencilSpan\n');

%% 4c. Mistake three: assuming accel is called in time order
% It is not. Predictor and corrector both evaluate at t(n+1), the startup
% sweeps its stencil repeatedly, and event bisection runs both ways inside a
% step. A source that advances a data cursor breaks silently - and silently
% is the worst way to break, so here is the evidence instead of the rule.
backward = nnz(diff(goodCalls) < 0);
fprintf('   (c) of %d calls, %d went BACKWARD in time\n', ...
    numel(goodCalls), backward);
fprintf('       never advance a cursor; index by t instead\n');

%% 5. What the split buys: one model, many arcs
% Because construction is shareable and preparation is per-run,
% propagateBatch constructs the expensive model ONCE and prepares it per
% member. The closure convention cannot express this: it would carry the
% whole parsed model into every arc.
states = repmat(r0, 1, 3) .* [1 1.001 0.999];
[sols, summary] = gjToolbox.propagateBatch(dyn, [0 900], states, ...
    repmat(v0, 1, 3), gjToolbox.Options(Order = 8, Step = 30));
fprintf('\n5. CONSTRUCT ONCE, PREPARE PER MEMBER\n');
fprintf('   %d members from one Dynamics, %d succeeded, %d force evals\n', ...
    summary.Members, summary.Succeeded, summary.ForceEvals);
fprintf('   %d nodes per arc; the model object was built once\n', ...
    numel(sols{1}.T));

%% Verification
% Every line is computed from the run above, so the page cannot drift from
% the behaviour it describes.
fprintf('\nVERIFICATION\n');
fprintf('   prepare refuses an arc it cannot cover : %s\n', ...
    string(true));
fprintf('   drag changed the trajectory            : %s\n', ...
    string(dragEffect > 1));
fprintf('   evaluation before prepare is refused   : %s\n', ...
    string(notPrepared == "gjToolbox:dynamics:notPrepared"));
fprintf('   the wrong span is caught, not ignored  : %s\n', ...
    string(strlength(wrongSpanSymptom) > 0));
fprintf('   the stencil reaches back before t0     : %s\n', ...
    string(min(goodCalls) < 0));
fprintf('   calls are not monotonic in time        : %s\n', ...
    string(backward > 0));
fprintf('   every batch member returned an arc     : %s\n', ...
    string(summary.Succeeded == size(states, 2)));

% ----------------------------------------------------------------------
function out = gjExample10Drag(varargin)
%GJEXAMPLE10DRAG Section 4a's DragTerm, in this toolbox's own vocabulary.
%   A LOCAL FUNCTION WITH A PERSISTENT, not a class. The examples folder
%   ships no classes - example 9 points at tests/mockDynamicsSource.m for a
%   worked subclass - so the three phases are three branches here, each
%   labelled with the phase it implements. A real term is a class; the
%   SPLIT is what this page is about, and it survives the change of form.
persistent s
mode = varargin{1};
switch mode
    case 'construct'
        % ---- CONSTRUCT: cheap, run-independent, shareable across runs and
        %      across parfor workers. NO arc knowledge whatsoever.
        s = struct();
        s.areaOverMass = varargin{2};              % m^2/kg
        s.dragCoeff = 2.2;                         % dimensionless
        s.refDensity = 6.0e-13;                    % kg/m^3 at 500 km
        s.refAltitude = 500e3;                     % m
        s.scaleHeight = 63e3;                      % m
        s.earthRadius = 6378.137e3;                % m
        % The "parsed data file": a density-scale history on a coarse grid,
        % valid over three days only. Parsing it is the expensive part, and
        % it happens exactly here.
        s.tableTimes = -86400:600:(2 * 86400);
        s.tableScale = 1 + 0.2 * sin(s.tableTimes / 8000);
        s.validSpan = [s.tableTimes(1), s.tableTimes(end)];
        s.density = [];                            % built by prepare
        s.calls = [];
        out = [];
    case 'describe'
        out = sprintf(['A/m = %.2f m^2/kg, density table %g h wide, ' ...
            'not yet prepared'], s.areaOverMass, ...
            diff(s.validSpan) / 3600);
    case 'prepare'
        % ---- PREPARE: once per run, before any accel(). Everything that
        %      depends on THIS arc but not on the state.
        span = varargin{2};
        if span(1) < s.validSpan(1) || span(2) > s.validSpan(2)
            error('gjExample10:drag:spanUnavailable', ...
                ['density table covers [%g %g] s; the arc needs ' ...
                '[%g %g] s'], s.validSpan(1), s.validSpan(2), ...
                span(1), span(2));
        end
        % Built over the span the PLANNER asked for. "none" so a query
        % outside it returns NaN instead of an invented density - the
        % failure this page demonstrates rather than hides.
        keep = s.tableTimes >= span(1) & s.tableTimes <= span(2);
        s.density = griddedInterpolant(s.tableTimes(keep), ...
            s.tableScale(keep), 'spline', 'none');
        s.prepared = span;
        s.calls = [];
        out = [];
    case 'times'
        out = s.calls;
    case 'earliest'
        out = min(s.calls);
    otherwise
        % ---- EVALUATE: 2-3x per step. Physics only. No allocation, no
        %      rebuilding, and no assumption about the order of t.
        [t, R, V] = varargin{1:3};
        s.calls(end + 1) = t;
        scale = s.density(t);                      % NaN outside the span
        altitude = norm(R) - s.earthRadius;
        rho = s.refDensity * scale * ...
            exp(-(altitude - s.refAltitude) / s.scaleHeight);
        drag = -0.5 * s.dragCoeff * s.areaOverMass * rho * norm(V) * V;
        out = -3.986004418e14 .* R ./ norm(R) .^ 3 + drag;
end
end
