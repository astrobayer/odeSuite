classdef Dynamics
%DYNAMICS The adapter between a DynamicsSource and the kernels.
%   NOT A FORCE MODEL, and it contains no physics (design rule R9). It adds
%   exactly four things the frozen interface deliberately leaves out.
%
%   1 BUDGET COUNTING (design rule R6). Every force evaluation in this toolbox passes
%     through a gjToolbox.Budget, counted by phase. Force evaluations are
%     the currency of the project: they are the cost function the integrator
%     exists to minimise and the only machine-independent performance
%     metric, so they are counted exactly rather than timed.
%
%   2 BINDING RESOLUTION (project decision Q1). "scalar", "vectorized",
%     "mex" or "native", fused or unfused, resolved ONCE at construction into
%     two stored handles - one accel-only, one accel-plus-gradient - so the
%     stepper picks between two function handles and there is NO MODE BRANCH
%     INSIDE THE STEPPING LOOP. matlab.mixin.Heterogeneous dispatch is
%     deliberately nowhere near the hot path; it can cost tens of
%     microseconds per call.
%
%     "native" IS TWO PROMISES AT ONCE (decisions D-134 to D-140). Every
%     evaluation this adapter makes goes through the source's compiled entry,
%     csrc/gj_native.h, via gjToolbox.nativeStepper("accel"); and
%     gjToolbox.propagate steps every span of the run in C, through
%     gjToolbox.internal.coreStepNative, charging this adapter's Budget with what the
%     kernel spent. The ENTRY is bound at prepare() and not at construction,
%     because the contract builds it there: construction checks the word,
%     refuses a wrapping source the C arc cannot step, validates an entry that
%     was published early, and requires the kernel to be built.
%
%   3 VALIDATION. The supplied GRADIENT is checked against central
%     differences of the supplied acceleration at PREPARE time, once per
%     Dynamics value: a sign error or a transpose in Gr yields a plausible
%     state transition matrix, a slowly converging least squares and a
%     biased answer, so it is caught before the first step. It cannot run
%     at construction, because it has to EVALUATE the acceleration and the
%     frozen interface forbids accel() before prepare().
%
%     Shape and finiteness are checked on EVERY call: a result that does
%     not have the shape of R raises gjToolbox:dynamics:shapeChanged, and a
%     NaN or Inf raises gjToolbox:dynamics:nonFinite naming the time and
%     the offending column, which turns a silent divergence into a
%     diagnosable one.
%
%   4 THE FINITE-DIFFERENCE FALLBACK, for sources whose hasGradient() is
%     false. Step rule cbrt(eps)*scale, a one-time gjToolbox:dynamics:
%     fdGradient warning, and its cost stated: about 1e-8 relative, which
%     caps state-transition-matrix accuracy at the same figure. It is a
%     FALLBACK. Analytic gradients are the primary path (decision Q2), and
%     that is why the STM tolerances elsewhere are 1e-12 rather than 1e-6.
%
%   WHERE m > 1 ACTUALLY MATTERS, because it is routinely misunderstood:
%   with analytic gradients the variational columns are advanced by Gr and
%   Gv, NOT by the force model. So the n-by-m accel call serves ensembles,
%   batch members and multi-satellite arcs - not the state transition
%   matrix.
%
%   SYNTAX
%     dyn = gjToolbox.Dynamics(fcn)
%     dyn = gjToolbox.Dynamics(source)
%     dyn = gjToolbox.Dynamics(source, Binding = "vectorized")
%     dyn = gjToolbox.Dynamics(source, Binding = "native")
%     dyn = gjToolbox.Dynamics(source, Budget = b)
%     A = dyn.accel(t, R, V)
%     [A, Gr, Gv, Gp] = dyn.accelAndGradient(t, R, V)
%     dyn.charge(phase, calls, m)
%     dyn = dyn.prepare(context)
%     dyn = dyn.withPhase(phase)
%     dyn = dyn.withBudget(budget)
%     dyn = dyn.withSource(src)
%     dyn = dyn.withBreakpointSides(tOpen, tClose, direction)
%     sides = dyn.breakpointSides()
%     dyn = dyn.release()
%     dyn = dyn.snapshot()
%
%   PROPERTIES
%     Source        gjToolbox.DynamicsSource  The wrapped source.
%     Binding       string  [1 x 1]  "scalar" | "vectorized" | "mex" |
%                                    "native", as RESOLVED, never as
%                                    requested.
%     Budget        gjToolbox.Budget          The counter. Handle semantics,
%                                    shared with the planner and the
%                                    diagnostics.
%     StateSize     double  [1 x 1]  n, cached from the source.
%     HasGradient   logical [1 x 1]  Whether partials are available at all,
%                                    analytic or by fallback.
%     GradientMode  string  [1 x 1]  "analytic" | "finiteDifference" |
%                                    "none".
%     Fused         logical [1 x 1]  Whether the source's evaluate() is
%                                    cheaper than two calls. Always false
%                                    under "native", where the acceleration
%                                    is the entry's and never evaluate()'s,
%                                    and unless the gradient is analytic
%                                    (D-304). Fused or not, a Dynamics with
%                                    a breakpoint side set asks the source
%                                    for A, Gr and Gv on that side.
%     CountMode     string  [1 x 1]  "columns" (one evaluation per column,
%                                    the default and what a real force
%                                    model costs), "single" (one per call)
%                                    or "none" (something closer to the
%                                    model is counting).
%     Phase         double  [1 x 1]  The gjToolbox.Phase index counted
%                                    against. Set with withPhase().
%     ValidateGradient logical [1x1] Whether prepare() will check the
%                                    supplied gradient against central
%                                    differences.
%     GradientTolerance double [1x1] The RELATIVE bound that check uses.
%                                    It is one of two allowances: the
%                                    check also permits the roundoff of
%                                    the central difference itself, so a
%                                    block that is honestly smaller than
%                                    its own difference quotient's noise
%                                    is not failed for it. See ALGORITHM.
%     ProbeState    double  [2n x 1] The state [r; v] the gradient check
%                                    probes at t = 0, or empty for the
%                                    built-in asymmetric probe. Set it for
%                                    a source that is defined only near
%                                    its orbit (D-237).
%     GradientProbeEvals double [1x1] What that check cost, in force
%                                    evaluations: 4n, once, at prepare
%                                    time. It is NOT on the Budget, which
%                                    reports the cost of INTEGRATING an
%                                    arc and must not move because
%                                    validation was switched on; it is
%                                    reported here so the exclusion is
%                                    readable rather than silent. THE
%                                    CHECK RUNS ONCE PER DYNAMICS VALUE: a
%                                    second prepare() of one that has
%                                    passed it - the variational wrapper
%                                    re-prepares its inner dynamics - does
%                                    not repeat it, so 4n is the whole
%                                    cost (decision D-295).
%
%   METHODS
%     Dynamics      Constructor. INPUTS src (function_handle or
%                   gjToolbox.DynamicsSource); Binding string ("auto" |
%                   "scalar" | "vectorized" | "mex" | "native", default
%                   "auto"; "auto" never resolves to "native", because a
%                   run must not change its engine because a source grew a
%                   property); Budget gjToolbox.Budget (optional, one is
%                   made);
%                   ValidateGradient logical (default true);
%                   GradientTolerance double (default 1e-6, relative);
%                   ProbeState double [2n x 1] (default [], the built-in
%                   probe) - the state the gradient check probes;
%                   FiniteDifferenceFallback logical (default true) - set
%                   false to get NO gradient rather than a 1e-8 substitute;
%                   CountMode ("columns" | "single" | "none", default
%                   "columns") - how many evaluations one accel() call
%                   charges to the budget; Phase (string | gjToolbox.Phase
%                   | double, default gjToolbox.Phase.Predictor) - the
%                   phase accel() counts against until withPhase() says
%                   otherwise. OUTPUT dyn.
%     prepare       Prepare the source for one run. INPUT context struct
%                   [1x1]. OUTPUT dyn, with a prepared source. It runs
%                   the gradient check (ValidateGradient) once per
%                   Dynamics value. Under
%                   "native" it also requires the prepared source's
%                   NativeEntry, validates it for StateSize and binds every
%                   evaluation to it.
%     accel         Counted acceleration. INPUTS t double [1x1] s, R double
%                   [n x m], V double [n x m]. OUTPUT A double [n x m].
%     accelAndGradient  Counted acceleration and partials at column 1.
%                   INPUTS t, R, V. OUTPUTS A [n x m]; Gr, Gv [n x n]; Gp
%                   [n x p].
%     withBudget    A copy counting into a FRESH counter. INPUT budget
%                   gjToolbox.Budget (optional, one is made). OUTPUT dyn.
%     withPhase     A copy counting against another phase. INPUT phase
%                   (string | gjToolbox.Phase | double). OUTPUT dyn.
%     withSource    A copy bound to a replacement source, rebound.
%                   INPUT src gjToolbox.DynamicsSource [1x1]. OUTPUT
%                   dyn.
%     withBreakpointSides  A copy that evaluates on a segment's OWN side
%                   of a declared breakpoint: the closing node a few ulp
%                   back along the step, the opening node a few ulp ahead
%                   along it. One sample on the wrong side of a jump costs
%                   the whole order (D-218); on a backward arc "own side"
%                   is along the step, not along time (D-261).
%                   INPUTS tOpen, tClose double [1x1], s, NaN where the
%                   node is not a declared restart; direction double
%                   [1x1], the sign of the step (optional, default 1).
%                   OUTPUT dyn.
%     breakpointSides  What withBreakpointSides set, so the native arc
%                   nudges as accel() does (D-302). OUTPUT sides double
%                   [1x3], [tOpen, tClose, direction].
%     charge       Count evaluations made OUTSIDE this adapter - by the
%                   native stepping kernel - through the same CountMode rule
%                   accel() applies. INPUTS phase (string | gjToolbox.Phase |
%                   double); calls double [1x1], nonnegative integer; m
%                   double [1x1], the columns each evaluation served
%                   (default 1). OUTPUT none: the Budget is a handle.
%     release       Tear the source down, and rebind, so a native
%                   evaluation asked for afterwards refuses instead of
%                   following an entry the source has freed. INPUTS none.
%                   OUTPUT dyn.
%     snapshot      A value copy with no budget handle, for storing in a
%                   gjToolbox.Solution. INPUTS none. OUTPUT dyn.
%
%   ERRORS
%     gjToolbox:dynamics:snapshot         A stored snapshot was called. It
%                                         is a record of how a run was
%                                         configured, not a callable model.
%     gjToolbox:dynamics:source           SRC is neither a function handle
%                                         nor a gjToolbox.DynamicsSource.
%     gjToolbox:dynamics:budget           Budget is neither empty nor a
%                                         scalar gjToolbox.Budget (D-320).
%     gjToolbox:dynamics:binding          An unknown binding; "mex"
%                                         requested from a source that
%                                         declares no MEX entry point;
%                                         "native" requested round a
%                                         gjToolbox.EnckeSource or a
%                                         gjToolbox.VariationalSource,
%                                         whose accelerations are formed
%                                         in MATLAB around the inner model
%                                         (D-138); or "native" requested of
%                                         a source that, once prepared,
%                                         publishes no NativeEntry (D-140).
%     gjToolbox:dynamics:nativeEntry      "native" was requested and the
%                                         source's NativeEntry is
%                                         malformed. Raised by the static
%                                         checkNativeEntry of
%                                         gjToolbox.DynamicsSource, BEFORE
%                                         the kernel is looked for: a broken
%                                         entry is the caller's defect and
%                                         does not depend on the build.
%     gjToolbox:native:notBuilt           "native" was requested on a tree
%                                         whose native kernel has not been
%                                         built. Raised through
%                                         gjToolbox.nativeStepper("require"),
%                                         at construction, so a run that
%                                         asked for the C engine never
%                                         quietly becomes a MATLAB run
%                                         (D-139).
%     gjToolbox:dynamics:shapeChanged     The acceleration does not have
%                                         the shape of R, on any call.
%     gjToolbox:dynamics:nonFinite        The acceleration is NaN or Inf.
%                                         The message names t and the
%                                         offending column.
%     gjToolbox:dynamics:gradientMismatch The supplied gradient disagrees
%                                         with central differences of the
%                                         supplied acceleration beyond
%                                         GradientTolerance.
%     gjToolbox:dynamics:probeState       ProbeState is not 2n x 1.
%     gjToolbox:dynamics:notPrepared      Raised by the source; or by a
%                                         "native" dynamics asked to
%                                         evaluate before prepare() has
%                                         published its entry, or after
%                                         release().
%     gjToolbox:dynamics:noGradient       Partials were asked for, the
%                                         source supplies none, and
%                                         FiniteDifferenceFallback is false
%                                         - so there is nothing to return
%                                         and nothing was assumed. Turn the
%                                         fallback on to accept about 1e-8
%                                         relative accuracy, or give the
%                                         source an analytic gradient.
%
%   WARNINGS
%     gjToolbox:dynamics:fdGradient  Partials will be finite-differenced.
%                                    Issued ONCE per construction, with the
%                                    accuracy cost in the message.
%
%   ALGORITHM
%     The finite-difference step is h_j = cbrt(eps) * max(|x_j|, scale),
%     which balances the O(h^2) truncation of the central difference against
%     the O(eps/h) cancellation and puts the total near eps^(2/3) = 6e-11
%     relative in the best case, degrading to about 1e-8 for a force model
%     whose own evaluation is not exact to the last bit. SCALE is not
%     guessed: it is ||x|| / n, the norm of the column being differenced
%     divided by its length, so the step follows the state instead of
%     assuming metres; a step that comes out zero is replaced by cbrt(eps).
%
%     The eager gradient check compares the supplied Gr and Gv against the
%     same central differences at ONE probe state. It accepts a block when
%
%         ||G - F||_F  <=  GradientTolerance * ||F||_F  +  4 * floor
%
%     where FLOOR is the roundoff of the difference quotient itself,
%     eps * max(|A+|, |A-|) / (2h) collected in the same norm and measured
%     from the very accelerations that were differenced. The relative term
%     is what catches a wrong gradient wherever the accelerations happen to
%     be small, which for an orbit is most of the time. The absolute term
%     is what stops the check from grading its own instrument: a da/dv at
%     the relativistic level, 2.9e-12 s^-1 against an 8 m/s^2 acceleration,
%     sits one to two per cent BELOW the noise of a central difference over
%     a 0.04 m/s step, so no relative bound can describe it. A sign error
%     or a transpose moves the difference to about 2 * ||F||_F and is still
%     caught. The factor 4 assumes the force model's own evaluation is good
%     to a few units in the last place; a model that is not needs
%     GradientTolerance raised, and the error message reports the floor as
%     a relative figure so that choice is made on a number. Decision D-102.
%
%   EXAMPLE
%     mu = 3.986004418e14;
%     % A bare handle has no gradient; refusing the finite-difference
%     % fallback keeps the example free of its warning.
%     dyn = gjToolbox.Dynamics(@(t, r, v) -mu .* r ./ vecnorm(r) .^ 3, ...
%         FiniteDifferenceFallback = false);
%     dyn = dyn.prepare(struct('MaxColumns', 1));
%     a = dyn.accel(0, [6878e3; 0; 0], [0; 7.6e3; 0]);
%     dyn.Budget.summary();
%
%   REFERENCES
%     Press, W. H. et al. (2007). Numerical Recipes, 3rd ed., section 5.7,
%     for the cbrt(eps) central-difference step.
%
%   See also GJTOOLBOX.DYNAMICSSOURCE, GJTOOLBOX.BUDGET,
%   GJTOOLBOX.MODELVARIATIONAL.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-10 14:10 UTC by Claude Opus 5 (Anthropic).

    properties (SetAccess = private)
        Source
        Binding (1, 1) string = "scalar"
        Budget
        StateSize
        HasGradient (1, 1) logical = false
        GradientMode (1, 1) string = "none"
        Fused (1, 1) logical = false
        CountMode (1, 1) string = "columns"
        Phase (1, 1) double = 2
        ValidateGradient (1, 1) logical = true
        GradientTolerance (1, 1) double = 1e-6
        % The state [r; v] the prepare-time gradient check probes, 2n x 1,
        % or empty for the built-in asymmetric probe (decision D-237).
        ProbeState double = []
        % What the prepare-time gradient probe cost, in force evaluations.
        % It is deliberately NOT on the Budget (decision D-55) and just as
        % deliberately not invisible: a cost that is excluded from a number
        % has to be readable somewhere, or the exclusion is a silent one.
        GradientProbeEvals (1, 1) double = 0
    end

    properties (Access = private)
        BoundAccel                 % @(t, R, V) -> A, no mode branch inside
        SideOpen = NaN             % see withBreakpointSides
        SideClose = NaN
        SideSign = 1               % sign of the step, D-261
        BoundGradient              % @(t, r, v) -> [Gr, Gv, Gp]
    end

    methods
        function obj = Dynamics(src, opt)
            %DYNAMICS Wrap a source or a handle, and resolve the binding.
            arguments
                src
                opt.Binding (1, 1) string {mustBeMember(opt.Binding, ...
                    ["auto", "scalar", "vectorized", "mex", ...
                     "native"])} = "auto"
                opt.Budget {iMustBeBudgetOrEmpty} = []
                opt.ValidateGradient (1, 1) logical = true
                opt.GradientTolerance (1, 1) double ...
                    {mustBePositive, mustBeFinite} = 1e-6
                opt.FiniteDifferenceFallback (1, 1) logical = true
                opt.ProbeState double {mustBeFinite} = []
                opt.CountMode (1, 1) string {mustBeMember(opt.CountMode, ...
                    ["columns", "single", "none"])} = "columns"
                opt.Phase = gjToolbox.Phase.Predictor
            end
            if isa(src, 'function_handle')
                src = gjToolbox.FunctionHandleSource(src);
            elseif ~isa(src, 'gjToolbox.DynamicsSource')
                error('gjToolbox:dynamics:source', ...
                    ['A dynamics must be built from a function handle ' ...
                     '@(t, r, v) or a gjToolbox.DynamicsSource subclass; ' ...
                     'got %s.'], gjToolbox.valueSummary(src));
            end
            obj.Source = src;
            obj.StateSize = src.StateSize;
            obj.Fused = src.isFused();
            obj.Phase = gjToolbox.Budget.indexOf(opt.Phase);
            obj.CountMode = opt.CountMode;
            obj.Budget = opt.Budget;
            if isempty(obj.Budget)
                obj.Budget = gjToolbox.Budget();
            end
            obj.Binding = obj.resolveBinding(opt.Binding);
            % UNDER "native" THE ACCELERATION IS THE ENTRY'S, ALWAYS. A fused
            % evaluate() would form it in MATLAB instead, and a run that
            % evaluated two models - one per call path - would have no single
            % answer to compare anything against (D-134).
            if obj.Binding == "native"
                obj.Fused = false;
            end
            obj = obj.bind();
            obj = obj.resolveGradient(opt.FiniteDifferenceFallback);
            % FUSED MEANS evaluate() SUPPLIES THE ANALYTIC PARTIALS. A
            % fused source without them failed in accelAndGradient, which
            % asked evaluate() for partials gradient() refuses; the
            % fallback's partials come from BoundGradient (decision D-304).
            if obj.GradientMode ~= "analytic"
                obj.Fused = false;
            end
            obj.ValidateGradient = opt.ValidateGradient;
            obj.GradientTolerance = opt.GradientTolerance;
            if ~isempty(opt.ProbeState) && ...
                    numel(opt.ProbeState) ~= 2 * obj.StateSize
                error('gjToolbox:dynamics:probeState', ...
                    ['ProbeState must be the state [r; v], %d x 1 for ' ...
                     'this %d-dimensional source; got %d element(s).'], ...
                    2 * obj.StateSize, obj.StateSize, ...
                    numel(opt.ProbeState));
            end
            obj.ProbeState = reshape(opt.ProbeState, [], 1);
        end

        function obj = prepare(obj, context)
            %PREPARE Prepare the source. Exactly once per run.
            arguments
                obj (1, 1) gjToolbox.Dynamics
                context struct = struct()
            end
            obj.Source = obj.Source.prepare(context);
            if ~isempty(obj.Source.ParameterSpec)
                gjToolbox.DynamicsSource.checkSpec(obj.Source.ParameterSpec);
            end
            if obj.Binding == "native"
                iRequireEntry(obj.Source, obj.StateSize);
            end
            obj = obj.bind();
            % ONCE, NOT ONCE PER PREPARE (decision D-295). Under
            % Variational = "stm" the planner prepares this dynamics and the
            % VariationalSource wrapping it prepares it again; the second
            % probe repeated the first at the same state and left another 4n
            % evaluations neither on the Budget nor in GradientProbeEvals.
            % A nonzero GradientProbeEvals is the record that this value
            % has passed the check; the gradient it checked is code, and a
            % second context does not change it.
            if obj.ValidateGradient && obj.GradientMode == "analytic" && ...
                    obj.GradientProbeEvals == 0
                obj = obj.validateGradient(obj.GradientTolerance);
            end
        end

        function obj = withBreakpointSides(obj, tOpen, tClose, direction)
            %WITHBREAKPOINTSIDES Evaluate on the correct side of a breakpoint.
            %   A DECLARED BREAKPOINT SITS ON A NODE, and the model is asked
            %   for the acceleration AT that node with nothing to say which of
            %   the two segments is asking. It can only answer one of the
            %   one-sided limits, so one segment gets the wrong branch - the
            %   closing segment's last sample, or the opening segment's first.
            %   Either way it is a SINGLE wrong sample.
            %
            %   THAT ONE SAMPLE COSTS THE WHOLE ORDER. Measured on a 1e-3
            %   m/s^2 step at t = 1800 s in a circular LEO arc at order 8, the
            %   final position error was 69.4 m at h = 60 and fell as O(h)
            %   rather than O(h^10). Giving each segment its own branch gives
            %   2.7e-05 m, flat in h - so the entire 69 m was that sample. A
            %   wrong acceleration over one step is a velocity error
            %   proportional to h, and it then has the rest of the arc to grow
            %   in (decision D-218).
            %
            %   SO THE SEGMENT ASKS ON ITS OWN SIDE: the closing segment
            %   evaluates its final node at t - delta and the opening segment
            %   its first node at t + delta, delta being four ulp of t - about
            %   9e-13 s at t = 1800. Enough to land on the right branch of any
            %   comparison the model makes, and far below any scale the smooth
            %   part of a force model can resolve.
            %
            %   HELD AS TWO TIMES, NOT AS A WRAPPED HANDLE. A wrapper around
            %   BoundAccel would have to cache the unwrapped handle, and that
            %   cache goes stale whenever anything else rebinds the dynamics
            %   - which happens whenever a parameter window opens. Mapping t
            %   where the handle is CALLED cannot go stale, because it never
            %   holds a handle.
            %
            %   ALONG THE STEP, NOT ALONG TIME. A backward arc's closing
            %   segment lies at LATER times, so the nudge is multiplied by
            %   the sign of the step (decision D-261).
            %
            %   INPUTS   tOpen      double [1x1]  time of this segment's
            %                                     first node when that node
            %                                     is a declared restart,
            %                                     else NaN
            %            tClose     double [1x1]  likewise for its last node
            %            direction  double [1x1]  sign of the step, +1 or
            %                                     -1 (default +1)
            %   OUTPUTS  obj        gjToolbox.Dynamics [1x1]
            arguments
                obj (1, 1) gjToolbox.Dynamics
                tOpen (1, 1) double
                tClose (1, 1) double
                direction (1, 1) double {mustBeMember(direction, [-1, 1])} = 1
            end
            obj.SideOpen = tOpen;
            obj.SideClose = tClose;
            obj.SideSign = direction;
        end

        function sides = breakpointSides(obj)
            %BREAKPOINTSIDES What withBreakpointSides set, for the C arc.
            %   The native arc evaluates the model itself, so it cannot ask
            %   accel() to move a sample onto the segment's side; it is
            %   handed the same three numbers and nudges the same way
            %   (decision D-302).
            %   INPUTS   (none)
            %   OUTPUTS  sides  double [1x3]  [tOpen, tClose, direction]
            sides = [obj.SideOpen, obj.SideClose, obj.SideSign];
        end

        function A = accel(obj, t, R, V)
            %ACCEL Counted, validated acceleration.
            A = obj.BoundAccel(obj.onOwnSide(t), R, V);
            obj.countCall(size(R, 2), 1);
            obj.checkResult(A, R, t);
        end

        function [A, Gr, Gv, Gp] = accelAndGradient(obj, t, R, V)
            %ACCELANDGRADIENT Both, from one bound handle where fused.
            %   ON THE SEGMENT'S OWN SIDE, ALL FOUR (decision D-304). The
            %   fused evaluate() and the gradient are asked at the same
            %   nudged t that accel() uses, so a Dynamics with a breakpoint
            %   side set answers accel() and accelAndGradient() on one
            %   branch. The time passed to checkResult, which only names
            %   it in a message, is the raw t the caller asked for.
            ts = obj.onOwnSide(t);
            if obj.Fused
                [A, Gr, Gv, Gp] = obj.Source.evaluate(ts, R, V, "all");
            else
                A = obj.BoundAccel(ts, R, V);
                [Gr, Gv, Gp] = obj.BoundGradient(ts, R(:, 1), V(:, 1));
            end
            obj.countCall(size(R, 2), 1);
            obj.checkResult(A, R, t);
        end

        function charge(obj, phase, calls, m)
            %CHARGE Count evaluations made outside this adapter.
            %   THE NATIVE STEPPING KERNEL NEVER CALLS accel(), so without
            %   this the Budget - the one machine-independent cost this
            %   toolbox reports - would read the startup and nothing else.
            %   It goes through countCall, the SAME CountMode rule accel()
            %   applies, rather than through Budget.count directly: two
            %   places deciding what an evaluation costs would be two rules
            %   the day either changed (guide rule G1, decision D-136).
            arguments
                obj (1, 1) gjToolbox.Dynamics
                phase
                calls (1, 1) double {mustBeInteger, mustBeNonnegative}
                m (1, 1) double {mustBeInteger, mustBePositive} = 1
            end
            view = obj.withPhase(phase);
            view.countCall(m, calls);
        end

        function obj = withPhase(obj, phase)
            %WITHPHASE A copy that counts against a different phase.
            %   A COPY, not a setter: gjToolbox.Dynamics is a value class,
            %   so a kernel that switches phase cannot accidentally change
            %   the phase of the object its caller still holds. The Budget
            %   is a handle and IS shared, which is the point - one counter
            %   per run, many views of it.
            arguments
                obj (1, 1) gjToolbox.Dynamics
                phase
            end
            obj.Phase = gjToolbox.Budget.indexOf(phase);
        end

        function obj = withBudget(obj, budget)
            %WITHBUDGET A copy counting into a counter of its OWN.
            %   The opposite of withPhase, and it exists for the opposite
            %   reason. The Budget is a handle and is normally SHARED, so
            %   one run has one counter however many phase views of the
            %   dynamics the kernel makes. gjToolbox.propagateBatch runs K
            %   INDEPENDENT arcs from one model, and sharing the counter
            %   across them would make every member's force-evaluation
            %   count the running total of all the members before it -
            %   silently, and only in the serial path, where the workers
            %   are not separate processes to keep them apart.
            arguments
                obj (1, 1) gjToolbox.Dynamics
                budget (1, 1) gjToolbox.Budget = gjToolbox.Budget()
            end
            obj.Budget = budget;
        end

        function obj = withSource(obj, src)
            %WITHSOURCE A copy bound to a REPLACEMENT source.
            %   For a wrapper whose own state changes DURING a run and
            %   whose value semantics therefore hand back a new copy -
            %   gjToolbox.EnckeSource re-osculating its conic is the case
            %   this exists for. The two bound callers capture the source by
            %   value, so replacing it without rebinding would leave the
            %   kernel calling the copy from before the change; rebinding
            %   here is what makes that impossible rather than merely
            %   unlikely.
            arguments
                obj (1, 1) gjToolbox.Dynamics
                src (1, 1) gjToolbox.DynamicsSource
            end
            obj.Source = src;
            obj = obj.bind();
        end

        function obj = release(obj)
            %RELEASE Tear the source down. Called under onCleanup.
            %   REBOUND, because under "native" the bound caller holds the
            %   entry's address and the source has just been told to free
            %   what it points at. A MATLAB model evaluated after release is
            %   an error message; a native one is a read of freed memory.
            obj.Source = obj.Source.release();
            obj = obj.bind();
        end

        function obj = snapshot(obj)
            %SNAPSHOT A value copy carrying no live counter, for a Solution.
            %   gjToolbox.Solution stores the dynamics that produced it, and
            %   a stored solution still pointing at a live Budget would keep
            %   counting after the run that made it had finished.
            %
            %   The bound callers are replaced by refusals rather than
            %   emptied, so calling one says what a snapshot is instead of
            %   failing on an empty handle.
            obj.Budget = gjToolbox.Budget();
            obj.BoundAccel = @(t, R, V) iSnapshotRefusal();
            obj.BoundGradient = @(t, r, v) iSnapshotRefusal();
        end
    end

    methods (Access = private)
        function t = onOwnSide(obj, t)
            %ONOWNSIDE Move an evaluation onto this segment's side.
            %   FOUR ULP, NOT ONE: one ulp changes the value but leaves no
            %   room for a model that rounds its own comparison, and four is
            %   still eleven orders of magnitude below a second at the times
            %   an orbit run uses. SCALAR t ONLY - every kernel path evaluates
            %   one time at a time, and nudging one element of a vector would
            %   be worse than nudging none.
            %   INPUTS   t  double [1x1]  the time asked for
            %   OUTPUTS  t  double [1x1]  the time to ask the model
            if ~isscalar(t)
                return
            end
            % TOWARD THE SEGMENT, NOT TOWARD LATER TIME: a backward arc's
            % closing segment lies at later times, so a fixed -/+ put both
            % of its samples on the wrong branch (decision D-261).
            if t == obj.SideClose
                t = t - obj.SideSign * 4 * eps(max(abs(t), 1));
            elseif t == obj.SideOpen
                t = t + obj.SideSign * 4 * eps(max(abs(t), 1));
            end
        end


        function countCall(obj, m, calls)
            %COUNTCALL Charge the budget for CALLS evaluations of M columns.
            %   THE VARIATIONAL COLUMNS ARE NOT FORCE EVALUATIONS. With
            %   analytic gradients they are advanced by Gr and Gv, which is
            %   a matrix multiply, so charging m of them against the force
            %   budget would overstate a state-transition run by a factor
            %   of seven and make the one number this toolbox exists to
            %   report meaningless. gjToolbox.modelVariational therefore
            %   builds its outer adapter with CountMode = "none" and lets
            %   the inner one, which does call the model, do the counting.
            %
            %   CALLS IS AN ARGUMENT AND NOT A SECOND METHOD. The native
            %   kernel charges a whole span at once through charge(), and a
            %   second switch over CountMode written for it would be a second
            %   rule; accel() passes 1 and pays one scalar multiply for the
            %   rule staying single (decision D-136).
            switch obj.CountMode
                case "columns"
                    obj.Budget.count(obj.Phase, m * calls);
                case "single"
                    obj.Budget.count(obj.Phase, calls);
                otherwise
                    % "none": something closer to the model is counting.
            end
        end

        function binding = resolveBinding(obj, requested)
            %RESOLVEBINDING Settle the calling convention once, at build time.
            hasMex = isprop(obj.Source, 'MexEntry') && ...
                ~isempty(obj.Source.MexEntry);
            switch requested
                case "native"
                    % WHAT CONSTRUCTION CAN CHECK, IN THE ORDER A CALLER CAN
                    % ACT ON IT (decisions D-138 to D-140). A wrapping source
                    % the C arc cannot step, and an entry published early and
                    % malformed, are the caller's defects and do not depend
                    % on the build, so they outrank the kernel. The ENTRY
                    % itself is required at prepare(), where the contract
                    % builds it. And a missing kernel REFUSES: accepting the
                    % word and stepping in MATLAB would hand back the
                    % interpreter's speed under the native path's name, the
                    % one outcome a performance option must never produce
                    % (guide rule G4).
                    iRefuseNativeWrapper(obj.Source);
                    if ~isempty(obj.Source.NativeEntry)
                        gjToolbox.DynamicsSource.checkNativeEntry( ...
                            obj.Source.NativeEntry, obj.StateSize);
                    end
                    gjToolbox.nativeStepper("require");
                    binding = "native";
                case "mex"
                    if ~hasMex
                        error('gjToolbox:dynamics:binding', ...
                            ['Binding = "mex" was requested but %s ' ...
                             'declares no MexEntry property. The MEX path ' ...
                             'is opt-in from the SOURCE side, because only ' ...
                             'the source knows whether its entry point ' ...
                             'takes n-by-m natively.'], class(obj.Source));
                    end
                    binding = "mex";
                case "auto"
                    % "auto" DOES NOT PICK NATIVE, and the kernel existing
                    % does not change that. An option that silently became
                    % the default the day a source grew a property is how a
                    % run changes its arithmetic and its engine without
                    % anybody choosing (D-112, D-139).
                    if hasMex
                        binding = "mex";
                    elseif isprop(obj.Source, 'Vectorized') && ...
                            obj.Source.Vectorized
                        binding = "vectorized";
                    else
                        binding = "scalar";
                    end
                otherwise
                    binding = requested;
            end
        end

        function obj = bind(obj)
            %BIND Build the two callers. The only place the mode is read.
            src = obj.Source;
            switch obj.Binding
                case "native"
                    % BOUND ONLY TO A PREPARED SOURCE'S ENTRY. Before
                    % prepare() the entry does not exist yet, and after
                    % release() what it points at has been freed; in both
                    % cases the caller gets a refusal with a name rather
                    % than an address to follow.
                    entry = src.NativeEntry;
                    if src.IsPrepared && ~isempty(entry)
                        obj.BoundAccel = @(t, R, V) ...
                            gjToolbox.nativeStepper("accel", entry, t, R, V);
                    else
                        obj.BoundAccel = @(t, R, V) ...
                            iNativeNotPrepared(class(src));
                    end
                case "mex"
                    entry = src.MexEntry;
                    obj.BoundAccel = @(t, R, V) entry(t, R, V);
                case "vectorized"
                    obj.BoundAccel = @(t, R, V) src.accel(t, R, V);
                otherwise
                    % THE SCALAR BINDING GENUINELY CALLS PER COLUMN. Making
                    % it an alias of the vectorised one would leave the
                    % "every binding agrees bit for bit" test comparing a
                    % thing with itself, which is the shape of test that
                    % passes forever and proves nothing.
                    obj.BoundAccel = @(t, R, V) iByColumn(src, t, R, V);
            end

            % THE GRADIENT IS REBOUND HERE TOO. Both handles capture the
            % source BY VALUE, so a bind that refreshed only the
            % acceleration would leave the gradient pointing at the
            % UNPREPARED copy - which works for a source that needs no
            % preparation and fails silently for one that does.
            switch obj.GradientMode
                case "analytic"
                    obj.BoundGradient = @(t, r, v) src.gradient(t, r, v);
                case "finiteDifference"
                    obj.BoundGradient = @(t, r, v) ...
                        obj.finiteDifference(t, r, v);
                otherwise
                    obj.BoundGradient = @(t, r, v) iNoGradient(class(src));
            end
        end

        function obj = resolveGradient(obj, fallback)
            %RESOLVEGRADIENT Analytic, finite-differenced, or absent.
            %   MODE ONLY. The numeric check lives in prepare(), because it
            %   must evaluate the acceleration and the interface forbids
            %   that before the source is prepared.
            src = obj.Source;
            if src.hasGradient()
                obj.HasGradient = true;
                obj.GradientMode = "analytic";
                return
            end
            if ~fallback
                % OMISSION IS DISTINGUISHABLE FROM CHOICE (guide rule G5). A
                % caller who turned the fallback off asked for no gradient
                % at all, and gets exactly that rather than a silent
                % 1e-8 substitute.
                obj.HasGradient = false;
                obj.GradientMode = "none";
                return
            end
            obj.HasGradient = true;
            obj.GradientMode = "finiteDifference";
            warning('gjToolbox:dynamics:fdGradient', ...
                ['%s declares no analytic gradient, so partials will be ' ...
                 'central differences. Expect about 1e-8 relative ' ...
                 'accuracy, which caps the state transition matrix at the ' ...
                 'same figure - analytic gradients reach 1e-12. This is ' ...
                 'the FALLBACK path (decision Q2).'], class(src));
        end

        function obj = validateGradient(obj, tol)
            %VALIDATEGRADIENT Catch a sign error or a transpose NOW.
            n = obj.StateSize;
            % A probe state with no symmetry and no zeros: a wrong sign or a
            % transposed block survives r = [1;1;1] and does not survive
            % this.
            % A CALLER'S PROBE STATE where the source serves only part of
            % space - a drag model refuses 990 km - so the check runs at a
            % state the model is defined at (decision D-237).
            if ~isempty(obj.ProbeState)
                r = obj.ProbeState(1:n);
                v = obj.ProbeState(n + 1:2 * n);
            else
                r = 1e6 * [6.878; 1.234; -2.345];
                v = 1e3 * [0.517; 7.216; -1.083];
                r = r(1:min(n, 3));
                v = v(1:min(n, 3));
                if n > 3
                    r(n) = 0;
                    v(n) = 0;
                    r(4:n) = 1e5 * (1:(n - 3)).';
                    v(4:n) = 1e2 * (1:(n - 3)).';
                end
            end
            try
                [Gr, Gv] = obj.Source.gradient(0, r, v);
            catch err
                if strcmp(err.identifier, 'gjToolbox:dynamics:noGradient')
                    rethrow(err);
                end
                error('gjToolbox:dynamics:gradientMismatch', ...
                    ['%s declares hasGradient() = true but gradient() ' ...
                     'failed at the probe state: %s'], ...
                    class(obj.Source), err.message);
            end
            % NOT BILLED, and that is a statement about what the Budget
            % MEANS. It is this toolbox's machine-independent cost of
            % INTEGRATING an arc: force evaluations per step, which a
            % reader compares across orders, step sizes and force models.
            % The probe is 4n evaluations once, at prepare time, bounded
            % and independent of arc length - and billing it makes the
            % headline number depend on whether validation happened to be
            % on, which is the one thing it must not depend on. Decision
            % D-55. The probe is still REPORTED, by GradientProbeEvals,
            % so the number is disclosed rather than hidden (guide rule G3).
            [Fr, Fv, floorR, floorV] = obj.centralDifference( ...
                0, r, v, false);
            obj.GradientProbeEvals = 4 * n;
            iCompare(Gr, Fr, tol, floorR, 'Gr = da/dr', class(obj.Source));
            iCompare(Gv, Fv, tol, floorV, 'Gv = da/dv', class(obj.Source));
        end

        function [Gr, Gv, Gp] = finiteDifference(obj, t, r, v)
            %FINITEDIFFERENCE The fallback partials.
            [Gr, Gv] = obj.centralDifference(t, r, v);
            Gp = zeros(numel(r), 0);
        end

        function [Gr, Gv, floorR, floorV] = centralDifference( ...
                obj, t, r, v, bill)
            %CENTRALDIFFERENCE Partials by central differences, batched.
            %   ONE VECTORISED CALL PER SIDE where the binding allows it:
            %   2n scalar calls per gradient would dominate the budget of
            %   any run that used the fallback, which is exactly the run
            %   that can least afford it.
            %
            %   BILL says whether the 4n evaluations go on the budget. The
            %   fallback gradient during a run is integration work and is
            %   billed; the one-off validation probe at prepare time is
            %   not (decision D-55).
            %
            %   FLOORR and FLOORV are the ROUNDOFF FLOOR of each block: how
            %   large the difference quotient's own error is, in the same
            %   units as the block, measured from the accelerations that
            %   were actually differenced rather than assumed. A caller
            %   that compares an analytic gradient against these quotients
            %   cannot ask for agreement below this number, because below
            %   it the quotient is noise (decision D-102, issue #29).
            if nargin < 5
                bill = true;
            end
            n = numel(r);
            step = nthroot(eps, 3);
            hr = step * max(abs(r), norm(r) / max(n, 1));
            hv = step * max(abs(v), norm(v) / max(n, 1));
            hr(hr == 0) = step;
            hv(hv == 0) = step;

            Rp = repmat(r, 1, n) + diag(hr);
            Rm = repmat(r, 1, n) - diag(hr);
            Vc = repmat(v, 1, n);
            % THE SAME SIDE AS THE ACCELERATION, or the differences
            % would be taken across the discontinuity the side exists to
            % stay on.
            ts = obj.onOwnSide(t);
            Ap = obj.BoundAccel(ts, Rp, Vc);
            Am = obj.BoundAccel(ts, Rm, Vc);
            % THROUGH countCall, NOT Budget.count. Counting in two places
            % is counting by two rules: charging the budget directly would
            % bill 4n evaluations under CountMode "none", which promises
            % to charge nothing (guide rule G1).
            if bill
                obj.countCall(n, 1);
                obj.countCall(n, 1);
            end
            Gr = (Ap - Am) ./ (2 * hr.');
            floorR = iNoiseFloor(Ap, Am, hr);

            Vp = repmat(v, 1, n) + diag(hv);
            Vm = repmat(v, 1, n) - diag(hv);
            Rc = repmat(r, 1, n);
            % The same side for the velocity block (decision D-304).
            Bp = obj.BoundAccel(ts, Rc, Vp);
            Bm = obj.BoundAccel(ts, Rc, Vm);
            if bill
                obj.countCall(n, 1);
                obj.countCall(n, 1);
            end
            Gv = (Bp - Bm) ./ (2 * hv.');
            floorV = iNoiseFloor(Bp, Bm, hv);
        end

        function checkResult(~, A, R, t)
            %CHECKRESULT Shape and finiteness, on every call.
            %   EVERY CALL, NOT ONCE. Checking once and trusting would need
            %   a cache, and THIS IS A VALUE CLASS whose accel() returns only
            %   the acceleration, so there is nowhere to keep one that the
            %   next call would see - and making Dynamics a handle would put
            %   shared mutable state exactly where rule 5 of the interface
            %   forbids it. The check costs two integer comparisons, which
            %   is below the noise of the multiply that produced A.
            if size(A, 1) ~= size(R, 1) || size(A, 2) ~= size(R, 2)
                error('gjToolbox:dynamics:shapeChanged', ...
                    ['The acceleration is %s but the state is %s at ' ...
                     't = %.17g. accel() must return exactly the shape it ' ...
                     'was given: the kernel writes it straight into an ' ...
                     'n-by-m ring buffer.'], mat2str(size(A)), ...
                    mat2str(size(R)), t);
            end
            bad = find(any(~isfinite(A), 1), 1);
            if ~isempty(bad)
                error('gjToolbox:dynamics:nonFinite', ...
                    ['The acceleration is not finite at t = %.17g, ' ...
                     'column %d of %d. A NaN here becomes a NaN ' ...
                     'trajectory that no later assertion attributes back ' ...
                     'to the force model, so it is caught at the source.'], ...
                    t, bad, size(A, 2));
            end
        end
    end
end

% =========================================================================
function iMustBeBudgetOrEmpty(b)
%IMUSTBEBUDGETOREMPTY The Budget option: empty (one is made) or a counter.
%   Anything else used to be accepted here and failed at the first accel()
%   with a struct-indexing error that named neither option (D-320).
if ~(isempty(b) || (isa(b, 'gjToolbox.Budget') && isscalar(b)))
    error('gjToolbox:dynamics:budget', ...
        ['Budget must be empty, so that one is made, or a scalar ' ...
         'gjToolbox.Budget; got %s.'], gjToolbox.valueSummary(b));
end
end

% =========================================================================
function f = iNoiseFloor(Aplus, Aminus, h)
%INOISEFLOOR How large the difference quotient's OWN error is.
%   THE QUOTIENT IS A DIFFERENCE OF TWO NEARLY EQUAL NUMBERS divided by a
%   small step, so its accuracy is bounded by the accuracy of the two
%   accelerations, not by the step. Each evaluation carries at least the
%   rounding of its own result, eps * |A|; the subtraction cannot recover
%   it; dividing by 2h amplifies it by 1 / (2h). That is this number, per
%   entry, collected in the same Frobenius norm the comparison uses.
%
%   IT IS MEASURED, NOT DECLARED (guide rule G3): the accelerations are the ones
%   that were actually evaluated and H is the step that was actually taken,
%   so a model at any scale, in any units, gets its own floor.
f = norm(eps * max(abs(Aplus), abs(Aminus)) ./ (2 * h.'), 'fro');
end

% =========================================================================
function iCompare(analytic, numeric, tol, noiseFloor, name, srcName)
%ICOMPARE Agreement, or a message that says which one is wrong.
%   TWO ALLOWANCES, ADDED, because two different errors bound this
%   difference and either one of them can dominate (guide rule G6).
%
%   TOL * NORM(NUMERIC) is the relative one. An absolute comparison alone
%   would pass a wrong gradient wherever the accelerations happen to be
%   small, which for an orbit is most of the time.
%
%   NOISEFACTOR * NOISEFLOOR is the absolute one, and it is what issue #29
%   is about. A block whose entries sit at or below the roundoff of the
%   central difference itself - the relativistic da/dv of a GRACE force
%   model is 2.9e-12 s^-1 against an 8 m/s^2 acceleration, which is one to
%   two per cent of the quotient's own noise - cannot be measured by this
%   instrument at all. Demanding a relative agreement there grades the
%   FINITE DIFFERENCE, not the gradient: the analytic Gv that failed at
%   1.0e-2 relative agreed with a central difference of the relativistic
%   term alone to 7e-10. Adding the floor lets a gradient be as small as
%   it honestly is; it does not let a WRONG one through, because a sign
%   error moves the difference to 2 * norm(numeric), which is far above
%   the floor whenever the block is above the noise at all.
%
%   THE FACTOR IS 4 AND IT IS A CLAIM: that the force model's own
%   evaluation is correct to a few units in the last place. A model that
%   is not - a long unsorted sum, a badly conditioned recursion - needs
%   GradientTolerance raised instead, and the message below reports the
%   floor as a relative figure so that decision can be taken on a number.
noiseFactor = 4;
scale = max(norm(numeric, 'fro'), realmin);
err = norm(analytic - numeric, 'fro');
allowed = tol * scale + noiseFactor * noiseFloor;
if err <= allowed
    return
end
extra = '';
if norm(analytic.' - numeric, 'fro') <= allowed
    extra = ' The TRANSPOSE agrees, so the block is transposed.';
elseif norm(analytic + numeric, 'fro') <= allowed
    extra = ' The NEGATIVE agrees, so the sign is wrong.';
end
error('gjToolbox:dynamics:gradientMismatch', ...
    ['%s: %s disagrees with central differences by %.3g relative, ' ...
     'against a tolerance of %.3g and a finite-difference noise floor ' ...
     'of %.3g relative.%s A wrong gradient yields a plausible state ' ...
     'transition matrix and a biased least squares, which is why it is ' ...
     'caught at prepare(), before the first step.'], ...
    srcName, name, err / scale, tol, ...
    noiseFactor * noiseFloor / scale, extra);
end

% =========================================================================
function iRefuseNativeWrapper(src)
%IREFUSENATIVEWRAPPER A wrapping source cannot be stepped in C (D-138).
%   BOTH WRAPPERS FORM THEIR ACCELERATION IN MATLAB, AROUND THE INNER MODEL,
%   on every evaluation: gjToolbox.EnckeSource subtracts a conic and is
%   re-osculated through the per-step hook, and gjToolbox.VariationalSource
%   advances the transition columns with Gr and Gv. A native entry evaluates
%   the total force of the trajectory column and the C arc has no hook, so
%   there is nothing here the native engine could honour. The inner dynamics
%   may itself be native, and that run steps in MATLAB and says so in its
%   plan.
if isa(src, 'gjToolbox.EnckeSource')
    why = ['integrates the deviation from a conic: its acceleration is ' ...
        'the inner model minus the conic, formed in MATLAB on every ' ...
        'evaluation, and the conic is re-osculated through a per-step hook ' ...
        'the C arc does not have'];
elseif isa(src, 'gjToolbox.VariationalSource')
    % A NATIVE INNER MODEL WITH A NATIVE GRADIENT IS THE EXCEPTION (D-238):
    % csrc/gj_variational.h forms the columns in C from its entry and its
    % NativeGradient, so there is something the C arc can step.
    if src.Inner.Binding == "native" && src.Inner.Source.declaresNativeGradient()
        return
    end
    why = ['advances the transition and sensitivity columns with the ' ...
        'gradient, in MATLAB, unless its inner dynamics is bound natively ' ...
        'and declares a NativeGradient (D-238)'];
else
    return
end
error('gjToolbox:dynamics:binding', ...
    ['Binding = "native" cannot step a %s, which %s. Build the NATIVE ' ...
     'binding on the inner model instead: the run then evaluates the ' ...
     'compiled model and steps in MATLAB, and its plan says "matlab".'], ...
    class(src), why);
end

% =========================================================================
function iRequireEntry(src, n)
%IREQUIREENTRY A prepared source under "native" must have published an entry.
%   prepare() IS WHERE THE CONTRACT BUILDS IT (decision D-140), so this is the
%   first place its absence means something. The entry is then put through
%   the one rule both halves compile, for the n this run carries.
entry = src.NativeEntry;
if isempty(entry)
    error('gjToolbox:dynamics:binding', ...
        ['Binding = "native" was requested, but %s published no ' ...
         'NativeEntry when it was prepared. A native entry is built inside ' ...
         'prepare() - never in the constructor, whose value copy is what ' ...
         'parfor ships - and a source without one is reached through ' ...
         'MATLAB: use "auto".'], class(src));
end
gjToolbox.DynamicsSource.checkNativeEntry(entry, n);
end

% =========================================================================
function varargout = iNativeNotPrepared(srcName)
%INATIVENOTPREPARED A native evaluation with no entry to follow.
%   VARARGOUT BECAUSE IT STANDS IN FOR A BOUND CALLER. A handle that is
%   called with outputs must reach this body to raise its own identifier;
%   a function with no outputs would fail first with MATLAB's "too many
%   output arguments", which names neither the dynamics nor the rule.
error('gjToolbox:dynamics:notPrepared', ...
    ['This gjToolbox.Dynamics is bound natively to %s, whose NativeEntry ' ...
     'exists only between prepare() and release(). Prepare the dynamics ' ...
     'first; an evaluation outside that window would follow an address ' ...
     'that is not there.'], srcName);
varargout = {};                                                   %#ok<UNRCH>
end

% =========================================================================
function A = iByColumn(src, t, R, V)
%IBYCOLUMN The scalar binding: one call per column, no vectorisation.
%   IT DOES NOT PRE-ALLOCATE TO size(R), and that is the point. Writing
%   each column into an n-by-m array sized from the INPUT means a source
%   that returns the wrong number of rows dies inside this loop with
%   MATLAB:subsassigndimmismatch - an error that names neither the source
%   nor the rule it broke, at a line the force-model author has never
%   seen. Collected instead, the result reaches checkResult, which says
%   which shape arrived, which was asked for, and why the kernel needs it.
m = size(R, 2);
cols = cell(1, m);
for j = 1:m
    cols{j} = src.accel(t, R(:, j), V(:, j));
end
rows = cellfun(@(c) size(c, 1), cols);
wide = cellfun(@(c) size(c, 2), cols);
if any(rows ~= rows(1)) || any(wide ~= 1)
    error('gjToolbox:dynamics:shapeChanged', ...
        ['accel() returned columns that are not all n-by-1 at ' ...
         't = %.17g: sizes %s by %s across %d column(s). The scalar ' ...
         'binding calls the model once per column and stacks the ' ...
         'results, so every call must return the same single column.'], ...
        t, mat2str(rows), mat2str(wide), m);
end
A = [cols{:}];
end

% =========================================================================
function varargout = iNoGradient(srcName)
%INOGRADIENT The refusal a caller gets with the fallback switched off.
%   VARARGOUT BECAUSE IT STANDS IN FOR A BOUND CALLER. A handle that is
%   called with outputs must reach this body to raise its own identifier;
%   a function with no outputs would fail first with MATLAB's "too many
%   output arguments", which names neither the dynamics nor the rule.
error('gjToolbox:dynamics:noGradient', ...
    ['%s supplies no analytic gradient and FiniteDifferenceFallback was ' ...
     'set false, so no partials exist. Turn the fallback on to accept ' ...
     'about 1e-8 relative accuracy, or give the source a gradient.'], ...
    srcName);
varargout = {};                                                   %#ok<UNRCH>
end

% =========================================================================
function varargout = iSnapshotRefusal()
%ISNAPSHOTREFUSAL A stored snapshot is a record, not a model.
%   VARARGOUT BECAUSE IT STANDS IN FOR A BOUND CALLER. A handle that is
%   called with outputs must reach this body to raise its own identifier;
%   a function with no outputs would fail first with MATLAB's "too many
%   output arguments", which names neither the dynamics nor the rule.
error('gjToolbox:dynamics:snapshot', ...
    ['This gjToolbox.Dynamics is a SNAPSHOT stored in a ' ...
     'gjToolbox.Solution: it records how a run was configured and ' ...
     'carries no live budget or bound caller. Build a fresh ' ...
     'gjToolbox.Dynamics from the same source to evaluate anything.']);
varargout = {};                                                   %#ok<UNRCH>
end
