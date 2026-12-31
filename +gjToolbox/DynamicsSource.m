classdef (Abstract) DynamicsSource
%DYNAMICSSOURCE The frozen interface between integrator and force models.
%   THIS DEFINITION IS NORMATIVE. It is reproduced verbatim in the
%   force-model handover, and changing it is a breaking change to both
%   toolboxes. Anything a force-model toolbox wants to hand to
%   gjToolbox.propagate inherits from it. Nothing in this toolbox contains
%   physics beyond three analytic test problems (design rule R9); real
%   gravity fields, drag, radiation pressure, tides and empirical
%   accelerations live on the other side of this class.
%
%   THE THREE-PHASE LIFECYCLE, which is the part most easily got wrong:
%
%     CONSTRUCT  Once per model. Expensive and SHAREABLE across runs and
%                across parfor workers. Parse coefficient files, resolve
%                data products. (The analytic gradient is checked by
%                gjToolbox.Dynamics at PREPARE, because the check has to
%                evaluate the acceleration.) Nothing here
%                may depend on the arc, the grid or the column count,
%                because none of them exist yet.
%     PREPARE    Once per RUN, and once per parfor worker. Moderate cost,
%                NOT shareable. Everything that depends on the run but not
%                on the state: interpolants over THIS span, n-by-m
%                workspace, the parameter schedule against THIS grid, the
%                decision whether to build second-derivative tables. Returns
%                a prepared copy; IsPrepared becomes true.
%     EVALUATE   Two or three times per step. Must be ALLOCATION-FREE.
%                Physics only.
%
%   accel() on an unprepared source errors gjToolbox:dynamics:notPrepared.
%
%   LAZY INITIALISATION IS FORBIDDEN. "if isempty(obj.spline), build it" is
%   the obvious shortcut and it poisons the force-evaluation budget, makes
%   the first step mysteriously slow, corrupts the timing measurements this
%   toolbox exists to produce, and puts mutable state where parfor will find
%   it. Everything is built in prepare().
%
%   AND THE ONE THING A MODEL MUST NOT ASSUME: accel() is called
%   NON-MONOTONICALLY AND REPEATEDLY AT THE SAME t. Predictor and corrector
%   both evaluate at t_(n+1); a centred startup evaluates BACKWARDS from
%   its seed; a reseed re-walks nodes the run has already passed. A model
%   that advances an internal data cursor, or caches "last t" assuming
%   forward progress, produces silently wrong values. This is stated here
%   so it is READ rather than discovered, and tGjDynamics asserts it
%   against observed behaviour rather than against a guess.
%
%   THE FIVE RULES OF THE INTERFACE
%     1 PARAMETER VALUES NEVER CROSS IT. accel and gradient take no
%       parameter argument. Values are bound inside the source. The
%       integrator cannot see them, cannot marshal them, and cannot get them
%       wrong.
%     2 THE INTEGRATOR NEVER INTERPRETS PARAMETER IDENTITY. It uses .Count
%       to size the sensitivity columns, .ActiveFrom and .ActiveTo to drive
%       the time-windowed scheme, and .Id for the mismatch check in
%       gjToolbox.Solution. Names, units, owning terms and physical meaning
%       are opaque force-side metadata, carried through untouched.
%       DECLARING A PARAMETER IS NOT ASKING FOR A COLUMN, and an
%       always-active one (ActiveFrom = -Inf, ActiveTo = +Inf) is no
%       exception. Columns are carried only for the parameters the CALLER
%       lists, through gjToolbox.modelVariational's Windows. A source may
%       declare the 9,405 coefficients of a degree-96 field without any
%       run thereby costing 1 + 2n + 9,405 columns (I9 of issue #22).
%     3 GRADIENTS ARE OPTIONAL BUT DECLARED. hasGradient() must be honest.
%       A source that returns zeros from gradient() instead of declaring
%       their absence is a defect, because zeros are indistinguishable from
%       a forgotten implementation.
%     4 BREAKPOINTS ARE THE SOURCE'S RESPONSIBILITY. The force model knows
%       where its own discontinuities are; the integrator cannot infer them.
%       They flow into the planner with no user action. Because prepare()
%       is given the GRID, they come back ALREADY NODE-ALIGNED, and there is
%       no snapping anywhere in the pipeline. They need not lie inside the
%       arc: those outside its nodes are dropped by the planner, so a
%       source may declare a whole day's bucket edges for a shorter arc
%       (decision D-279).
%     5 SOURCES MUST BE PARFOR-SAFE. Value semantics throughout: parfor
%       ships the constructed value to each worker, and every worker
%       prepares its own copy. No shared mutable handle state crossing a
%       worker boundary; anything process-bound (a file handle, a native
%       entry) is built in prepare() and freed in release().
%
%   WHAT THE INTEGRATOR PROMISES IN RETURN - the reverse contract
%     prepare() is called exactly once per run, after the grid is built and
%     before any accel(); column 1 of R and V is always the trajectory; t
%     always lies within context.StencilSpan; release() is called under
%     onCleanup, so a failed run does not leak.
%
%     WHERE accel() IS CALLED, in time and in state. A source that
%     tabulates time-only quantities at the nodes has to know when it will
%     be asked for something else, so the list is stated here rather than
%     left to a reading of the kernel (I7 of issue #22).
%       IN TIME, off-node evaluations happen in exactly two places. The
%       startup's Runge-Kutta first guess evaluates at HALF-nodes,
%       t +/- h/2. And gjToolbox.altIrkGauss, being a collocation method,
%       evaluates at the Gauss-Legendre nodes t + c_i * h, which are
%       irrational fractions of the step. Everything else - predictor,
%       corrector, the stencil refinement, every reseed - lands on a node.
%       IN STATE, off-trajectory evaluations happen in exactly two places.
%       The finite-difference gradient fallback evaluates the 4n perturbed
%       columns around the current state. And the prepare-time gradient
%       probe of gjToolbox.Dynamics evaluates at t = 0 at a SYNTHETIC
%       state, on no trajectory at all; a source that refuses implausible
%       states must survive that probe or be constructed with
%       ValidateGradient = false.
%       NEITHER Solution.eval NOR EVENT LOCATION CALLS accel(). Both read
%       the integrator's own interpolant, so locating fifty events costs
%       no force evaluations and no data access whatsoever.
%
%     AND WHAT A NATIVE STEPPER PROMISES A NATIVE MODEL, over and above all
%     of the above, which continues to hold word for word in C:
%       THE COST IS THE SAME COST. One predictor evaluation and one per
%       corrector iteration per step, exactly as the MATLAB kernel charges,
%       and the native step returns the number it charged, which is what
%       gjToolbox.internal.coreStepNative charges to the run's Budget - phase by
%       phase, and before any refusal is raised.
%       THE ANSWER IS NOT PROMISED BITWISE against the MATLAB kernel, and
%       saying otherwise would be the easiest lie in this file. MATLAB
%       contracts the difference window with a matrix product and the C
%       kernel with a Neumaier-compensated loop; two summation orders do
%       not give one answer. What IS promised is agreement to a stated band
%       of ulps, measured at 1.00 over 200 steps on two machines and five
%       deliberately different associations (decisions D-130, D-141), and a
%       test that reports the figure rather than a tolerance that hides it.
%       THE DIAGNOSTICS ARE THE SAME DIAGNOSTICS. The native step reports
%       the predictor-corrector gap and the corrector contraction factor,
%       so a native Solution's LteMax, LteMean and Contraction mean what a
%       MATLAB one's do (decision D-135).
%       THE STARTUP STAYS IN MATLAB. gjToolbox.internal.coreStartup runs once per
%       arc and carries the subtlety - the backward Runge-Kutta seed, the
%       iterated refinement, the off-node half-steps - while the stepping
%       loop carries the cost. Porting the loop and not the startup is
%       where the whole measured gain of D-78 lives. The startup's
%       evaluations, and every reseed's, still go through this entry.
%       A NON-ZERO STATUS ABANDONS THE STEP. The model's own refusal
%       (GJ_NATIVE_EDOMAIN and friends) and a non-finite acceleration are
%       the native twins of gjToolbox:dynamics:nonFinite: both stop the
%       run at the evaluation that produced them, naming t, rather than
%       integrating a value the model disclaimed.
%
%   SYNTAX
%     classdef MySource < gjToolbox.DynamicsSource
%     obj = obj.prepare(context)
%     A   = obj.accel(t, R, V)
%     tf  = obj.hasGradient()
%     [Gr, Gv, Gp] = obj.gradient(t, r, v)
%     [A, Gr, Gv, Gp] = obj.evaluate(t, R, V, want)
%
%   PROPERTIES
%     StateSize      double  [1 x 1]  n, the state length. Abstract; a
%                                     subclass declares it at construction.
%     ParameterRule  any     [1 x 1]  How parameters are GENERATED, not how
%                                     many: a fixed count, or a rule such as
%                                     "3 per 900 s bucket" whose concrete
%                                     count depends on the arc. Abstract.
%     ParameterSpec  struct  [1 x 1]  Materialised by prepare(), because the
%                                     count can depend on the arc - a
%                                     15-minute-bucket empirical model is
%                                     288 parameters over a day and 8640
%                                     over 30. EXACTLY four fields:
%                                       .Count      double  [1 x 1]  p
%                                       .ActiveFrom double  [1 x p]  time
%                                                   from which each
%                                                   parameter influences the
%                                                   trajectory, s; -Inf for
%                                                   always active
%                                       .ActiveTo   double  [1 x p]  time
%                                                   after which it no longer
%                                                   does, s; +Inf likewise
%                                       .Id         string  [1 x 1]  a hash
%                                                   of the full parameter
%                                                   definition
%     Breakpoints    double  [1 x B]  Offsets, s, ALREADY node-aligned.
%     BreakpointKinds string [1 x B]  What each breakpoint IS, and
%                                     therefore how the integrator reseeds
%                                     across it. "restart" (the
%                                     acceleration itself is
%                                     discontinuous there: a thruster
%                                     firing, a data gap, a model switch)
%                                     re-runs the startup and costs one
%                                     startup's evaluations. "interpolate"
%                                     (the acceleration is CONTINUOUS and
%                                     only the tabulation changes: a new
%                                     AOD1B 3 h epoch, a new coefficient
%                                     set that agrees across the join)
%                                     rebuilds the stencil from the
%                                     integrator's own interpolant and
%                                     costs nothing. "kink" (the
%                                     acceleration is continuous and its
%                                     SLOPE is not, and neither jumps the
%                                     forcing of any sensitivity: the knot
%                                     of a piecewise-linear empirical
%                                     acceleration) carries the table and
%                                     corrects it with kinkChange, which the
%                                     source must implement; it costs less
%                                     than a restart and leaves no
%                                     truncation behind (D-334). EMPTY, the
%                                     default,
%                                     means "restart" for every
%                                     breakpoint - omission is
%                                     distinguishable from choice, and the
%                                     conservative reading is the one a
%                                     source gets for free. Only the
%                                     source knows which it is, which is
%                                     why the integrator refuses to guess.
%     NativeGradient struct  [1 x 1] | []  The partials of a compiled model,
%                                     beside NativeEntry: .AbiVersion,
%                                     .GradientPtr (uint64 address of a
%                                     gj_native_gradient), .StateSize,
%                                     .Parameters (D-238).
%     NativeEntry    struct  [1 x 1] | []  A COMPILED force model's entry
%                                     point, for the native stepping kernel
%                                     of decision D-74. Empty - the default
%                                     and the right answer for almost every
%                                     source - means the model is reached
%                                     through MATLAB, which is the only way
%                                     that pays unless the model itself is
%                                     compiled. Fields, all four required
%                                     and no others:
%                                       .AbiVersion double [1x1]  the
%                                         contract the model was BUILT
%                                         against; must equal
%                                         NativeAbiVersion
%                                       .EntryPtr  uint64 [1x1]  the
%                                         address of a gj_native_entry
%                                         (mex/gj_native.h). uint64 and
%                                         never double: an address above
%                                         2^53 loses its low bits in a
%                                         double without saying so
%                                       .StateSize double [1x1]  n the
%                                         model serves
%                                       .MaxColumns double [1x1]  the
%                                         widest n-by-m block it accepts
%                                     LIFETIME is the half that bites. The
%                                     entry and everything reachable from
%                                     it must be alive and must not MOVE
%                                     from the moment prepare() publishes
%                                     it until release() frees it; the
%                                     stepper allocates nothing and frees
%                                     nothing. AND IT CANNOT CROSS A WORKER
%                                     BOUNDARY: a pointer means something
%                                     only in the process that made it, so
%                                     a native entry is built inside
%                                     prepare(), on the worker, never in
%                                     the constructor whose value copy is
%                                     what parfor ships. That is rule 5
%                                     stated for native code.
%     NativeAbiVersion double [1x1]  (Constant) The contract version this
%                                     toolbox speaks. mex/gj_native.h is
%                                     its authority; the two are compared
%                                     mechanically rather than remembered.
%     NativeGradientAbiVersion double [1x1]  (Constant) The same for
%                                     NativeGradient, versioned separately
%                                     (D-238).
%     IsPrepared     logical [1 x 1]  False until prepare() has run.
%
%   METHODS
%     prepare       (Abstract) Bind to one run. INPUT context struct [1x1],
%                   built by the planner, with exactly these fields:
%                     .Grid              gjToolbox.Grid  the run's time base
%                     .Epoch             datetime [1x1]  the arc's epoch,
%                                        unzoned, read as TAI; every t is
%                                        an offset from it
%                     .Span              double [1x2]    the arc, offsets, s
%                     .StencilSpan       double [1x2]    where evaluations
%                                        may occur, offsets, s
%                     .MaxColumns        double [1x1]    m, for workspace
%                     .WantGradient      logical [1x1]   false lets a term
%                                        skip its second-derivative tables
%                     .WantParamPartials logical [1x1]   Gp will be asked for
%                     .CorrectorIters    double [1x1]    expected corrector
%                                        passes per step (evaluations per
%                                        step are 1 + this)
%                   A source called on its own may get fewer fields (the
%                   EXAMPLEs pass struct()). OUTPUT obj, a prepared copy.
%     accel         (Abstract) Acceleration. INPUTS t double [1x1] offset in
%                   s from context.Epoch, R double [n x m], V double [n x m].
%                   OUTPUT A double [n x m], m/s^2.
%     hasGradient   (Abstract) INPUTS none. OUTPUT tf logical [1x1], honest.
%     gradient      Analytic partials at the TRAJECTORY column. INPUTS t, r
%                   double [n x 1], v double [n x 1]. OUTPUTS Gr, Gv double
%                   [n x n]; Gp double [n x p]. The base class raises
%                   gjToolbox:dynamics:noGradient.
%                   GP IS ALWAYS FULL WIDTH: p is ParameterSpec.Count,
%                   every parameter the source declared, even when the run
%                   carries columns for only a handful of them. Selecting
%                   the carried ones is the integrator's job and it does
%                   it from the activation schedule; a source that
%                   pre-selected would have to know which columns the
%                   caller asked for, and rule 2 is precisely that it does
%                   not (I1 of issue #22).
%     evaluate      Fused acceleration and partials, for models that share
%                   work between them. INPUTS t, R, V, want string [1x1]
%                   ("accel" or "all", default "all"; anything else is
%                   refused). OUTPUTS A, Gr, Gv, Gp. The base class calls
%                   accel and gradient in turn.
%     isFused       Whether evaluate() is cheaper than two calls. INPUTS
%                   none. OUTPUT tf logical [1x1]. Default false.
%     declaresKinkChange  Whether kinkChange is implemented. INPUTS none.
%                   OUTPUT tf logical [1x1]. Default false.
%     kinkChange    How the force formula changes at a "kink" (D-334): the
%                   formula that holds after tKink minus the one before it,
%                   both evaluated at t, which may lie on either side. INPUTS
%                   t double [1x1], s; R, V double [n x 1]; tKink double
%                   [1x1], s. OUTPUTS dA double [n x 1], zero at t = tKink;
%                   dGp double [n x p], full width, the same difference of
%                   the partials. The base class raises
%                   gjToolbox:dynamics:noKinkChange.
%     release       Teardown, called under onCleanup. INPUTS none. OUTPUT
%                   obj. Default returns obj unchanged.
%     emptySpec     (Static) The ParameterSpec of a model with no estimated
%                   parameters. INPUTS none. OUTPUT spec struct [1x1].
%     checkSpec     (Static) Validate a ParameterSpec. INPUT spec struct
%                   [1x1]. OUTPUT none; errors on a malformed spec.
%     checkNativeGradient (Static) Validate a NativeGradient (D-238).
%                   INPUTS g struct [1x1]; n double [1x1] (optional).
%                   OUTPUT none; errors on a malformed struct.
%     declaresNativeGradient  OUTPUT tf: will prepare() publish a
%                   NativeGradient? false in the base class (D-238).
%     checkNativeEntry  (Static) Validate a NativeEntry. INPUTS entry
%                   struct [1x1]; n double [1x1] the state size the run
%                   needs (optional). OUTPUT none; errors on a malformed
%                   entry. EXPORTABLE ON PURPOSE, like the conformance
%                   harness: a force-model author runs it on the entry they
%                   just built and gets the verdict the stepper will reach.
%                   Its C twin is gj_native_check() in mex/gj_native.h.
%     requirePrepared  Guard for a subclass's accel(). INPUT obj. OUTPUT
%                   none; errors gjToolbox:dynamics:notPrepared.
%
%   ERRORS
%     gjToolbox:dynamics:nativeEntry  A NativeEntry is malformed: wrong
%                                     fields, a version skew, an EntryPtr
%                                     that is not a nonzero uint64, or a
%                                     StateSize the run cannot use.
%     gjToolbox:dynamics:nativeGradient  A NativeGradient is malformed, in
%                                     the same ways (D-238).
%     gjToolbox:dynamics:noKinkChange     kinkChange() was asked of a source
%                                     that does not implement it.
%     gjToolbox:dynamics:notPrepared      accel() was called on a source
%                                         that prepare() has not seen.
%     gjToolbox:dynamics:noGradient       gradient() was called on a source
%                                         whose hasGradient() is false.
%     gjToolbox:dynamics:spec             A ParameterSpec is missing a
%                                         field, has the wrong field count,
%                                         or its windows disagree with
%                                         .Count.
%     gjToolbox:dynamics:spanUnavailable  Raised BY A SUBCLASS from
%                                         prepare() when it cannot serve
%                                         context.StencilSpan. The message
%                                         should point at Startup =
%                                         "onesided". Declared here because
%                                         it is part of the contract even
%                                         though this class never raises it.
%
%   ALGORITHM
%     No algorithm: this class is a contract. The only executable content is
%     the working defaults for the optional methods and the two static
%     helpers that keep every implementation's ParameterSpec the same shape.
%
%   EXAMPLE
%     % A classdef body: save it as ConstantDrag.m on the path, then
%     % gjToolbox.Dynamics(ConstantDrag(), FiniteDifferenceFallback =
%     % false) wraps it (it declares no gradient).
%     classdef ConstantDrag < gjToolbox.DynamicsSource
%         properties (SetAccess = protected)
%             StateSize = 3
%             ParameterRule = "none"
%         end
%         methods
%             function obj = prepare(obj, ~)
%                 obj.ParameterSpec = ...
%                     gjToolbox.DynamicsSource.emptySpec();
%                 obj.IsPrepared = true;
%             end
%             function A = accel(obj, ~, R, ~)
%                 obj.requirePrepared();
%                 A = zeros(size(R));
%             end
%             function tf = hasGradient(~)
%                 tf = false;
%             end
%         end
%     end
%
%   REFERENCES
%     Montenbruck, O. and Gill, E. (2000). Satellite Orbits, chapter 7, for
%     the variational equations the ParameterSpec windows serve.
%
%   See also GJTOOLBOX.DYNAMICS, GJTOOLBOX.FUNCTIONHANDLESOURCE,
%   GJTOOLBOX.MODELVARIATIONAL.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-10 14:10 UTC by Claude Opus 5 (Anthropic).

    properties (Abstract, SetAccess = protected)
        StateSize
        ParameterRule
    end

    properties (Constant)
        % THE CONTRACT VERSION, and mex/gj_native.h is its authority. This
        % literal is compared against the header's #define by the Python
        % mirror, mechanically, because the failure it prevents - a header
        % bumped while this promise was not - produces a stepper that
        % refuses every conforming model (guide rule G1).
        NativeAbiVersion = 1
        % The gradient struct's version (mex/gj_native.h,
        % GJ_NATIVE_GRADIENT_ABI_VERSION), separate from the entry's so
        % that adding it changed no existing entry (D-238).
        NativeGradientAbiVersion = 1
    end

    properties (SetAccess = protected)
        ParameterSpec = []
        Breakpoints = []
        % The native entry point, or empty. EMPTY IS THE DEFAULT AND THE
        % ANSWER FOR ALMOST EVERY SOURCE: a native entry is worth declaring
        % only when the force model itself is compiled, which decision D-74
        % established is the only case where a native stepper pays at all.
        NativeEntry = []
        % THE NATIVE GRADIENT, or empty (D-238): a compiled model that can
        % also give its partials publishes, beside its entry, a struct with
        % EXACTLY .AbiVersion (NativeGradientAbiVersion), .GradientPtr
        % (uint64, the address of a gj_native_gradient), .StateSize and
        % .Parameters (the width of its Gp). With it the variational
        % columns are advanced natively (mex/gj_variational.h); without it
        % a variational run on the native binding is refused. Same lifetime
        % rule as NativeEntry.
        NativeGradient = []
        % EMPTY IS NOT "restart", IT IS "I DID NOT SAY" (guide rule G5). The
        % planner reads an empty kind list as every model breakpoint
        % restarting, which is what every source got before this property
        % existed - so omission keeps the old behaviour bit for bit, and a
        % source that WANTS the cheaper reseed has to say so.
        BreakpointKinds = strings(1, 0)
        IsPrepared (1, 1) logical = false
    end

    methods (Abstract)
        obj = prepare(obj, context)
        A = accel(obj, t, R, V)
        tf = hasGradient(obj)
    end

    methods
        function [Gr, Gv, Gp] = gradient(obj, t, r, v) %#ok<INUSD,STOUT>
            %GRADIENT Analytic partials. The base class REFUSES.
            %   t, r and v are unused here and named anyway: this is the
            %   signature a subclass overrides, and the help documents it.
            %   Rule 3: a source that returns zeros here instead of
            %   declaring the absence is a defect, because zeros are
            %   indistinguishable from a forgotten implementation and
            %   produce a plausible state transition matrix, a slowly
            %   converging least squares, and a biased answer.
            error('gjToolbox:dynamics:noGradient', ...
                ['%s declares hasGradient() = %d and supplies no ' ...
                 'gradient(). Override gradient(), or let ' ...
                 'gjToolbox.Dynamics fall back to finite differences by ' ...
                 'declaring hasGradient() = false.'], class(obj), ...
                obj.hasGradient());
            % These exist so the signature is honest about its outputs even
            % though the line above never returns.
            Gr = []; Gv = []; Gp = [];                            %#ok<UNRCH>
        end

        function [A, Gr, Gv, Gp] = evaluate(obj, t, R, V, want)
            %EVALUATE Fused form. The base class simply calls both.
            arguments
                obj (1, 1) gjToolbox.DynamicsSource
                t (1, 1) double
                R double
                V double
                want (1, 1) string {mustBeMember(want, ["accel", "all"])} = "all"
            end
            A = obj.accel(t, R, V);
            if want == "accel"
                [Gr, Gv, Gp] = deal([]);
                return
            end
            [Gr, Gv, Gp] = obj.gradient(t, R(:, 1), V(:, 1));
        end

        function tf = isFused(~)
            %ISFUSED Whether evaluate() is cheaper than two separate calls.
            tf = false;
        end

        function tf = declaresNativeGradient(~)
            %DECLARESNATIVEGRADIENT Whether prepare() will publish a NativeGradient.
            %   Asked by the planner BEFORE prepare (D-238): a variational
            %   run on the native binding needs the gradient natively, and
            %   is refused before anything is spent when the source will
            %   not publish one. The base class answers false.
            tf = false;
        end

        function tf = declaresKinkChange(~)
            %DECLARESKINKCHANGE Whether kinkChange() is implemented.
            %   Asked by the planner before the run when a breakpoint is
            %   declared "kink" (D-334). The base class answers false.
            tf = false;
        end

        function [dA, dGp] = kinkChange(obj, t, R, V, tKink) %#ok<INUSD,STOUT>
            %KINKCHANGE How the force formula changes at a "kink". REFUSES here.
            %   The formula that holds after TKINK minus the one before it,
            %   both evaluated at t - before or after TKINK - and the state
            %   given: zero at TKINK, where the force is continuous. dGp is
            %   the same difference of the partials, full width.
            error('gjToolbox:dynamics:noKinkChange', ...
                '%s declares a "kink" breakpoint and supplies no kinkChange().', ...
                class(obj));
        end

        function obj = release(obj)
            %RELEASE Teardown. Called under onCleanup, so it must not throw.
            obj.IsPrepared = false;
        end

        function requirePrepared(obj)
            %REQUIREPREPARED The guard every subclass's accel() should call.
            if ~obj.IsPrepared
                error('gjToolbox:dynamics:notPrepared', ...
                    ['%s has not been prepared. prepare(context) runs ' ...
                     'once per run, after the grid exists and before any ' ...
                     'acceleration is evaluated; it is where interpolants, ' ...
                     'workspace and the parameter schedule are built. ' ...
                     'Building them lazily on the first accel() instead ' ...
                     'is what this refusal exists to prevent.'], ...
                    class(obj));
            end
        end
    end

    methods (Static)
        function spec = emptySpec()
            %EMPTYSPEC The ParameterSpec of a model that estimates nothing.
            spec = struct('Count', 0, 'ActiveFrom', zeros(1, 0), ...
                'ActiveTo', zeros(1, 0), 'Id', "none");
        end

        function checkNativeEntry(entry, n)
            %CHECKNATIVEENTRY Is this a usable native entry point?
            %   THE FORCE-MODEL TOOLBOX RUNS THIS, which is why it is
            %   static and public: the source that just built an entry can
            %   check it before publishing it, and gets the same verdict
            %   the stepper will reach. The C half of the same rule is
            %   gj_native_check() in mex/gj_native.h, and the two are kept
            %   in step by the version comparison the mirror makes.
            %
            %   INPUTS   entry  struct [1x1]  as described in the class
            %                   help; n double [1x1] the state size the
            %                   run needs (optional, unchecked if omitted)
            %   OUTPUTS  (none) It raises or it returns.
            want = ["AbiVersion", "EntryPtr", "StateSize", "MaxColumns"];
            if ~isstruct(entry) || ~isscalar(entry)
                error('gjToolbox:dynamics:nativeEntry', ...
                    'NativeEntry must be a 1-by-1 struct; got %s.', ...
                    gjToolbox.valueSummary(entry));
            end
            got = string(fieldnames(entry)).';
            missing = setdiff(want, got);
            extra = setdiff(got, want);
            if ~isempty(missing) || ~isempty(extra)
                error('gjToolbox:dynamics:nativeEntry', ...
                    ['NativeEntry must have EXACTLY the fields %s. ' ...
                     'Missing: %s. Unexpected: %s. The field list is part ' ...
                     'of the frozen interface, so an extra field is a ' ...
                     'version skew between the two toolboxes rather than ' ...
                     'a harmless addition.'], strjoin(want, ", "), ...
                    iOrNone(missing), iOrNone(extra));
            end
            abi = gjToolbox.DynamicsSource.NativeAbiVersion;
            if ~isequal(entry.AbiVersion, abi)
                error('gjToolbox:dynamics:nativeEntry', ...
                    ['NativeEntry.AbiVersion is %s but this toolbox ' ...
                     'speaks version %d. A pointer handed across a ' ...
                     'version skew is not a compatibility problem, it is ' ...
                     'a segmentation fault three hours into an arc, so ' ...
                     'it is compared before the first call and never ' ...
                     'after.'], gjToolbox.valueSummary(entry.AbiVersion), ...
                    abi);
            end
            % UINT64 AND NOTHING ELSE. A pointer that arrived as a double
            % lost its low bits above 2^53 without saying so, and the
            % address it then names is somebody else's memory.
            if ~(isa(entry.EntryPtr, 'uint64') && ...
                    isscalar(entry.EntryPtr) && entry.EntryPtr ~= 0)
                error('gjToolbox:dynamics:nativeEntry', ...
                    ['NativeEntry.EntryPtr must be a nonzero uint64 ' ...
                     'scalar, the address of a gj_native_entry; got %s. ' ...
                     'A double cannot carry an address above 2^53 and ' ...
                     'loses the low bits silently.'], ...
                    gjToolbox.valueSummary(entry.EntryPtr));
            end
            iPositiveInteger(entry.StateSize, "NativeEntry.StateSize", ...
                'gjToolbox:dynamics:nativeEntry');
            iPositiveInteger(entry.MaxColumns, "NativeEntry.MaxColumns", ...
                'gjToolbox:dynamics:nativeEntry');
            if nargin > 1 && ~isempty(n) && entry.StateSize ~= n
                error('gjToolbox:dynamics:nativeEntry', ...
                    ['NativeEntry.StateSize is %d but the run needs %d. ' ...
                     'The native model serves one state size and the ' ...
                     'stepper writes n-by-m blocks into memory it ' ...
                     'declared, so a disagreement here is an overrun ' ...
                     'rather than a resizing.'], entry.StateSize, n);
            end
        end

        function checkNativeGradient(g, n)
            %CHECKNATIVEGRADIENT Is this a usable NativeGradient (D-238)?
            %   INPUTS   g struct [1x1]; n double [1x1] the state size
            %            (optional). OUTPUTS (none). It raises or returns.
            want = ["AbiVersion", "GradientPtr", "StateSize", "Parameters"];
            if ~isstruct(g) || ~isscalar(g) || ...
                    ~isempty(setxor(want, string(fieldnames(g)).'))
                error('gjToolbox:dynamics:nativeGradient', ...
                    ['NativeGradient must be a 1-by-1 struct with EXACTLY ' ...
                     'the fields %s; got %s.'], strjoin(want, ", "), ...
                    gjToolbox.valueSummary(g));
            end
            if ~isequal(g.AbiVersion, ...
                    gjToolbox.DynamicsSource.NativeGradientAbiVersion)
                error('gjToolbox:dynamics:nativeGradient', ...
                    ['NativeGradient.AbiVersion is %s and this toolbox ' ...
                     'speaks version %d.'], gjToolbox.valueSummary(g.AbiVersion), ...
                    gjToolbox.DynamicsSource.NativeGradientAbiVersion);
            end
            if ~(isa(g.GradientPtr, 'uint64') && isscalar(g.GradientPtr) && ...
                    g.GradientPtr ~= 0)
                error('gjToolbox:dynamics:nativeGradient', ...
                    'NativeGradient.GradientPtr must be a nonzero uint64 scalar.');
            end
            iPositiveInteger(g.StateSize, "NativeGradient.StateSize", ...
                'gjToolbox:dynamics:nativeGradient');
            if ~(isnumeric(g.Parameters) && isscalar(g.Parameters) && ...
                    g.Parameters >= 0 && g.Parameters == fix(g.Parameters))
                error('gjToolbox:dynamics:nativeGradient', ...
                    'NativeGradient.Parameters must be a non-negative integer.');
            end
            if nargin > 1 && ~isempty(n) && g.StateSize ~= n
                error('gjToolbox:dynamics:nativeGradient', ...
                    'NativeGradient.StateSize is %d but the run needs %d.', ...
                    g.StateSize, n);
            end
        end

        function checkSpec(spec)
            %CHECKSPEC Exactly four fields, and windows that match .Count.
            %   Checked mechanically because the planner sizes columns from
            %   it: a spec whose windows disagree with its count produces a
            %   column layout that is wrong in a way no later assertion
            %   would attribute back to here.
            want = ["Count", "ActiveFrom", "ActiveTo", "Id"];
            if ~isstruct(spec) || ~isscalar(spec)
                error('gjToolbox:dynamics:spec', ...
                    'ParameterSpec must be a 1-by-1 struct; got %s.', ...
                    gjToolbox.valueSummary(spec));
            end
            got = string(fieldnames(spec)).';
            missing = setdiff(want, got);
            extra = setdiff(got, want);
            if ~isempty(missing) || ~isempty(extra)
                error('gjToolbox:dynamics:spec', ...
                    ['ParameterSpec must have EXACTLY the fields %s. ' ...
                     'Missing: %s. Unexpected: %s. The field list is part ' ...
                     'of the frozen interface, so an extra field is a ' ...
                     'version skew between the two toolboxes rather than ' ...
                     'a harmless addition.'], strjoin(want, ", "), ...
                    iOrNone(missing), iOrNone(extra));
            end
            p = spec.Count;
            if ~(isnumeric(p) && isscalar(p) && isfinite(p) && ...
                    p == fix(p) && p >= 0)
                error('gjToolbox:dynamics:spec', ...
                    'ParameterSpec.Count must be a nonnegative integer; got %s.', ...
                    gjToolbox.valueSummary(p));
            end
            if numel(spec.ActiveFrom) ~= p || numel(spec.ActiveTo) ~= p
                error('gjToolbox:dynamics:spec', ...
                    ['ParameterSpec.Count is %d but ActiveFrom has %d ' ...
                     'entries and ActiveTo has %d. The planner sizes the ' ...
                     'sensitivity columns from Count and windows them from ' ...
                     'the other two, so a disagreement here becomes a ' ...
                     'wrong column layout with no later symptom.'], ...
                    p, numel(spec.ActiveFrom), numel(spec.ActiveTo));
            end
            if any(spec.ActiveTo < spec.ActiveFrom)
                k = find(spec.ActiveTo < spec.ActiveFrom, 1);
                error('gjToolbox:dynamics:spec', ...
                    ['Parameter %d closes before it opens: ActiveFrom ' ...
                     '%g, ActiveTo %g.'], k, spec.ActiveFrom(k), ...
                    spec.ActiveTo(k));
            end
            if ~(isstring(spec.Id) && isscalar(spec.Id))
                error('gjToolbox:dynamics:spec', ...
                    'ParameterSpec.Id must be a scalar string; got %s.', ...
                    gjToolbox.valueSummary(spec.Id));
            end
        end
    end
end

% =========================================================================
function iPositiveInteger(value, name, id)
%IPOSITIVEINTEGER One rule for every shape field of a native struct.
%   NAME is the field as the caller wrote it ("NativeEntry.StateSize") and
%   ID the identifier of the struct it came from, so a malformed
%   NativeGradient is reported as one (decision D-317).
if ~(isnumeric(value) && isscalar(value) && isfinite(value) && ...
        value == fix(value) && value >= 1)
    error(id, '%s must be a positive integer; got %s.', ...
        name, gjToolbox.valueSummary(value));
end
end

% =========================================================================
function s = iOrNone(list)
%IORNONE A readable rendering of a possibly empty name list.
if isempty(list)
    s = '(none)';
else
    s = char(strjoin(list, ", "));
end
end
