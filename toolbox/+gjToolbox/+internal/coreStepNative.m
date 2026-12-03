function [state, out] = coreStepNative(dyn, grid, state, C, opt)
%CORESTEPNATIVE The summed Gauss-Jackson stepping loop, taken in C.
%   gjToolbox.internal.coreStep's twin for a dynamics built with Binding = "native":
%   the same inputs, the same state in and out, the same output struct field
%   for field, and the steps themselves taken by csrc/gj_arc.c around
%   csrc/gj_step.c through the native gateway. gjToolbox.propagate chooses
%   between the two ONCE, from Plan.Engine, so the stepping loop never
%   branches on a mode (decisions D-134, D-137).
%
%   IT MARSHALS, CHARGES AND REPORTS, AND IT DOES NO ARITHMETIC ON THE ARC.
%   gjToolbox.nativeState converts the state both ways; the kernel returns
%   the history, the committed state, the count it charged and the two
%   numbers only a step can see. What is left here is putting those in
%   coreStep's layout, charging the Budget, and applying the Milne constant
%   through its one authority.
%
%   WHAT THE TWO ENGINES AGREE TO, AND WHY NOT BITWISE. coreStep contracts
%   the difference window with a matrix product and gj_step with a
%   Neumaier-compensated loop: two summation orders, measured at one ulp
%   over 200 steps at order 8 on two machines and under five deliberately
%   different associations (decisions D-130, D-141). The force-evaluation
%   count is identical as an integer, phase by phase. The local error
%   estimate is the identical function of the identical predictor-corrector
%   gap, so the two engines' estimates differ only by their trajectories.
%
%   SYNTAX
%     [state, out] = gjToolbox.internal.coreStepNative(dyn, grid, state, C)
%     [state, out] = gjToolbox.internal.coreStepNative(dyn, grid, state, C, opts)
%
%   INPUTS
%     dyn    gjToolbox.Dynamics [1 x 1]  Prepared, with Binding "native".
%     grid   gjToolbox.Grid     [1 x 1]  The time base.
%     state  struct [1 x 1]  From gjToolbox.internal.coreStartup,
%                            gjToolbox.internal.coreStep,
%                            gjToolbox.internal.coreReseed or a previous call.
%     C      struct [1 x 1]  Coefficient tables from gjToolbox.coeffTables.
%     opts   name-value      Optional, the names coreStep takes, so one call
%                            site serves both:
%              .LastNode          double  Stop here. Default grid.N.
%              .CorrectorIters    double  A positive integer: 1 is PECE, 2
%                                 PECEC. Default 1. "auto" is refused.
%              .MaxCorrectorIters double  Accepted and unused: it bounds
%                                 "auto" only, exactly as in coreStep.
%              .CorrectorTol      double  Accepted and unused, likewise.
%              .EstimateError     logical Default true.
%              .OutputFcn         handle  Must be empty; refused otherwise.
%
%   OUTPUTS
%     state  struct [1 x 1]  Advanced to opts.LastNode, in coreStep's layout.
%     out    struct [1 x 1]  Exactly coreStep's fields:
%       .Nodes        double [1 x K]    node indices reached
%       .T            double [1 x K]    their offsets, s
%       .R .V .A      double [n x m x K] history
%       .ForceEvals   double [1 x 1]    evaluations charged by this call, in
%                                       the Budget's units
%       .Steps        double [1 x 1]    steps taken
%       .Theta        double [1 x 1]    worst corrector contraction seen
%       .LteMax       double [1 x 1]    largest position error estimate, m,
%                                       of the trajectory column (D-305)
%       .LteMean      double [1 x 1]    mean of the same
%       .Stopped      logical [1 x 1]   always false: there is no OutputFcn
%
%   ERRORS
%     gjToolbox:step:native      DYN is not bound natively; an OutputFcn was
%                                given; or CorrectorIters is "auto". The C
%                                arc cannot honour any of the three and says
%                                so rather than stepping in MATLAB.
%     gjToolbox:step:corrector   CorrectorIters is neither a positive integer
%                                nor "auto".
%     gjToolbox:step:node        opts.LastNode is behind the current node,
%                                beyond grid.N, or not a whole node.
%     gjToolbox:native:accel     The native model refused an evaluation, or
%                                wrote a non-finite acceleration, inside the
%                                span. The message names the node and the
%                                time; the evaluations the span spent,
%                                refusal included, are ALREADY CHARGED to
%                                dyn.Budget when this is raised.
%     gjToolbox:native:notBuilt  The kernel has gone since the dynamics was
%                                built. Raised through gjToolbox.nativeStepper,
%                                with the gateway's own gjToolbox:native:entry,
%                                :field and :shape, which are documented
%                                there.
%
%   WARNINGS
%     gjToolbox:step:weakContraction  The measured corrector contraction
%                                     factor exceeded 0.5. The same
%                                     identifier and the same sentence as
%                                     gjToolbox.internal.coreStep, which defines it.
%
%   ALGORITHM
%     1 Pack the state (gjToolbox.nativeState), run the arc
%       (gjToolbox.nativeStepper "run", handed dyn.breakpointSides() so
%       the C arc asks the model on the segment's own side of a declared
%       restart, as accel() does: decision D-302), unpack the committed
%       state.
%     2 Charge the Budget with the kernel's own count, through
%       gjToolbox.Dynamics.charge: one predictor evaluation per step
%       attempted, the remainder to the corrector. BEFORE any refusal is
%       raised, so a span that died at its seventh evaluation reads
%       predictor 4 and corrector 3, not zero (decision D-136).
%     3 The local error. The kernel reports, per step, the GAP max|r_corr -
%       r_pred| over the block and never applies the Milne constant, whose
%       one authority is gjToolbox.internal.coreLte. Applying coreLte to the gap
%       gives coreStep's own number from the same iterates, not a close one:
%       subtraction, abs and max are exact, rounding a product is symmetric
%       about zero so |fl(c*d)| = fl(|c|*|d|), and it is monotone so the
%       maximum of the rounded products is the rounded product of the
%       maximum (decision D-135).
%     4 Theta is the kernel's, computed under decision D-58's rule in C.
%
%   EXAMPLE
%     % MyNativeSource stands for a gjToolbox.DynamicsSource whose prepare()
%     % publishes a NativeEntry; tests/nativeJ2Source.m is a complete one,
%     % built on the gateway's J2 fixture.
%     C = gjToolbox.coeffTables(8);
%     g = gjToolbox.Grid.fromSeconds(60, 1440);
%     dyn = gjToolbox.Dynamics(MyNativeSource(), Binding = "native", ...
%         FiniteDifferenceFallback = false);
%     dyn = dyn.prepare(struct());
%     s0 = gjToolbox.internal.coreStartup(dyn, g, [6878e3; 0; 0], [0; 7613; 0], C);
%     [s1, out] = gjToolbox.internal.coreStepNative(dyn, g, s0, C);
%     out.ForceEvals / out.Steps        % exactly 2 under PECE, as in MATLAB
%
%   LIMITATIONS
%     No OutputFcn, no "auto" corrector, no state transition matrix: each is
%     refused by name, by gjToolbox.internal.corePlanLayout for a run and here for a
%     direct caller. A Budget with a finite MaxEvals is charged when a span
%     returns and so is checked after the span was spent; gjToolbox.propagate
%     refuses that combination at planning, and a direct caller is told so
%     here. The capacity is the kernel's: n*m at most 48 and M at most 16.
%
%   REFERENCES
%     Berry, M. M. and Healy, L. M. (2004). Implementation of Gauss-Jackson
%     integration for orbit propagation. J. Astronaut. Sci. 52(3), 331-357.
%
%   See also GJTOOLBOX.INTERNAL.CORESTEP, GJTOOLBOX.NATIVESTEPPER,
%   GJTOOLBOX.NATIVESTATE, GJTOOLBOX.INTERNAL.CORELTE, GJTOOLBOX.PLAN.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-14 23:00 UTC by Claude (Anthropic).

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
    opt.OutputFcn = []
end

% ---- what the C arc cannot honour, refused before anything moves ------
if dyn.Binding ~= "native"
    error('gjToolbox:step:native', ...
        ['gjToolbox.internal.coreStepNative steps a dynamics bound natively, and ' ...
         'this one is bound "%s": there is no compiled entry for the C arc ' ...
         'to call. gjToolbox.internal.coreStep steps it in MATLAB.'], dyn.Binding);
end
if ~isempty(opt.OutputFcn)
    error('gjToolbox:step:native', ...
        ['The native arc has no per-step hook, so an OutputFcn cannot be ' ...
         'honoured; a MATLAB call per step is the round trip decision D-74 ' ...
         'measured as costing more than the port saves.']);
end
iters = iFixedCorrector(opt.CorrectorIters);

lastNode = opt.LastNode;
if isempty(lastNode)
    lastNode = grid.N;
end
if lastNode < state.Node
    error('gjToolbox:step:node', ...
        ['The stepper is at node %d and was asked to stop at node %d. A ' ...
         'backward arc is a grid with a NEGATIVE STEP, not a decreasing ' ...
         'node index.'], state.Node, lastNode);
end
% THE GRID'S OWN NODES, AND WHOLE ONES, as coreStep refuses them (decision
% D-285). The C arc is handed a step COUNT, so node 1000 of a 100-step grid
% stepped 1000 times past the span, and a fractional node a count the
% gateway truncated (decision D-301).
if ~(isscalar(lastNode) && lastNode == fix(lastNode) && lastNode <= grid.N)
    error('gjToolbox:step:node', ...
        ['LastNode must be a whole node of the grid, 0 to %d; got %s. ' ...
         'The stepper does not integrate past the span it was given.'], ...
        grid.N, gjToolbox.valueSummary(lastNode));
end

n = state.n;
m = state.m;
first = state.Node;
steps = lastNode - first;
startEvals = dyn.Budget.total;

% ---- 1. the arc, in C ----------------------------------------------------
% THE SEGMENT'S OWN SIDE OF A DECLARED RESTART travels with the arc, so the
% C model is asked where accel() would ask it. Without it the closing node
% was asked at t itself: 14.8 m against 6.4e-08 m on a forward arc whose
% step force has H(0) = 1 (decision D-302).
raw = gjToolbox.nativeStepper("run", gjToolbox.nativeState("pack", state), ...
    C, dyn.Source.NativeEntry, iters, steps, dyn.breakpointSides());
report = raw.Report;

% ---- 2. charged BEFORE anything is raised --------------------------------
refused = ~strcmp(report.Status, 'ok');
attempted = report.StepsDone + double(refused);
% A VARIATIONAL RUN IS CHARGED AS ITS MATLAB TWIN CHARGES IT (D-238): the
% wrapper counts nothing (CountMode "none") and its inner dynamics one column
% per evaluation, the trajectory whose gradient forms the rest.
payer = dyn;
mPaid = m;
if isa(dyn.Source, 'gjToolbox.VariationalSource')
    payer = dyn.Source.Inner;
    mPaid = 1;
end
payer.charge(gjToolbox.Phase.Predictor, attempted, mPaid);
payer.charge(gjToolbox.Phase.Corrector, report.Evals - attempted, mPaid);
if refused
    error('gjToolbox:native:accel', ...
        ['The native model refused the evaluation at t = %.17g, node %d, ' ...
         'with status "%s". %d step(s) of this span committed before it, ' ...
         'and the %d evaluation(s) it spent are charged. The run stops: a ' ...
         'value the model disclaimed is not a value to integrate.'], ...
        report.FailTime, report.FailNode, report.Status, ...
        report.StepsDone, report.Evals);
end

state = gjToolbox.nativeState("unpack", state, raw.State);
K = report.StepsDone;

% ---- 3. the local error, through its one authority -----------------------
if opt.EstimateError && K > 0
    est = gjToolbox.internal.coreLte(zeros(1, K), raw.Gap, zeros(1, K), ...
        zeros(1, K), C, state.h);
    lteAll = abs(est.position);
else
    lteAll = zeros(1, K);
end

% THE C KERNEL KEEPS 0 AS ITS SENTINEL; MATLAB'S IS NaN. gj_arc.c,
% gj_step.c and gj_conform.c all seed theta to 0.0 for "no sample taken",
% and gj_conform.c PRINTS it for the cross-language conformance check the
% mirror reads - so changing the C would ripple into a comparison that has
% nothing to do with this. The sentinel is normalised here instead, at the
% one boundary where the two languages meet, so both engines report the
% same thing to a MATLAB caller (decision D-233).
%
% An exactly-zero MEASURED rate is indistinguishable from no sample, and
% that is the right answer anyway: it needs a bitwise-zero correction,
% which means the corrector converged exactly, so there is no rate.
theta = report.Theta;
if theta == 0
    theta = NaN;
end
if theta > 0.5
    warning('gjToolbox:step:weakContraction', ...
        ['The corrector contraction factor reached %.3g, against the ' ...
         '0.5 that makes a single corrector pass safe. The step is large ' ...
         'for this order: theta scales as h^2, so halving the step ' ...
         'quarters it.'], theta);
end

nodes = first + (1:K);
out = struct();
out.Nodes = nodes;
out.T = grid.offset(nodes);
out.R = reshape(raw.R, n, m, K);
out.V = reshape(raw.V, n, m, K);
out.A = reshape(raw.A, n, m, K);
out.ForceEvals = dyn.Budget.total - startEvals;
out.Steps = K;
out.Theta = theta;
out.LteMax = max(lteAll, [], 'all');
out.LteMean = mean(lteAll);
out.Stopped = false;
if isempty(out.LteMax)
    out.LteMax = 0;
    out.LteMean = 0;
end
end

% =========================================================================
function iters = iFixedCorrector(request)
%IFIXEDCORRECTOR A positive integer, or a refusal that says why not.
if (isstring(request) || ischar(request)) && ...
        strcmpi(string(request), "auto")
    error('gjToolbox:step:native', ...
        ['CorrectorIters = "auto" decides inside the step whether to ' ...
         'iterate again, and the native arc takes a fixed count. Give 1 ' ...
         'for PECE or 2 for PECEC.']);
end
if ~(isnumeric(request) && isscalar(request) && isfinite(request) && ...
        request == fix(request) && request >= 1)
    error('gjToolbox:step:corrector', ...
        ['CorrectorIters must be a positive integer or "auto"; got %s. ' ...
         '1 is PECE and 2 is PECEC.'], gjToolbox.valueSummary(request));
end
iters = double(request);
end
