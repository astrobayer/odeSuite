classdef Dynamics < handle
%DYNAMICS The adapter between a DynamicsSource and the kernels.
%   gjToolbox.Dynamics is NOT a force model and contains no physics. It adds
%   exactly the four things the frozen interface leaves out (handover L3.1):
%     1. BUDGET COUNTING (R6): every accel passes through gjToolbox.Budget,
%        m columns of one vectorised call counted as m.
%     2. BINDING RESOLUTION (Q1): "scalar" | "vectorized" | "mex" and fused
%        versus unfused are resolved ONCE, at prepare, into stored function
%        handles; there is no mode branch in the stepping loop.
%     3. VALIDATION: the output shape is checked against the input on every
%        call (one comparison), NaN/Inf on every call (cheap against any
%        real force model, and it turns a silent divergence into a
%        diagnosable one), and a declared gradient is checked EAGERLY at
%        prepare against central differences at context.ProbeState.
%     4. THE FINITE-DIFFERENCE FALLBACK for sources without a gradient:
%        central differences with step cbrt(eps) * max(||x||, floor) on
%        every component, 4n accel calls per gradient, ~1e-8 relative accuracy,
%        which caps the STM accuracy correspondingly (decision Q2: analytic
%        gradients are the primary path). One warning at construction.
%
%   A Dynamics is a HANDLE so that the kernels, the planner and the
%   diagnostics share one budget and one prepared source without passing
%   them back out of every call. It is therefore NOT parfor-safe by copying:
%   each worker constructs its own (gjToolbox.propagateBatch, L6). The
%   SOURCE inside stays a value object.
%
%   WHERE m > 1 MATTERS. With analytic gradients the variational columns
%   are advanced by Gr and Gv, not by the force model; the n-by-m accel
%   serves ensembles, batch members and multi-satellite arcs, not the STM.
%
%   SYNTAX
%     dyn = gjToolbox.Dynamics(@(t, r, v) -mu * r / norm(r)^3)
%     dyn = gjToolbox.Dynamics(source)
%     dyn = gjToolbox.Dynamics(source, Binding = "vectorized", Budget = b)
%     dyn.prepare(context)
%     A = dyn.accel(t, R, V)
%     A = dyn.accel(t, R, V, phase)
%     [Gr, Gv, Gp] = dyn.gradient(t, r, v)
%     [A, Gr, Gv, Gp] = dyn.evaluate(t, R, V, want, phase)
%     dyn.release()
%
%   PROPERTIES
%     Source        gjToolbox.DynamicsSource [1 x 1]  The source; the
%                                       PREPARED copy after prepare.
%     Binding       string  [1 x 1]     "scalar" | "vectorized" | "mex"
%                                       as resolved ("auto" resolves from
%                                       Source.isVectorized).
%     Budget        gjToolbox.Budget [1 x 1]  The shared counter.
%     HasGradient   logical [1 x 1]     Source.hasGradient(), read once.
%     IsFused       logical [1 x 1]     Source.isFused(), read once.
%     CountsColumns logical [1 x 1]     Source.countsColumns(), read once:
%                                       m per call when true, 1 when false.
%     IsPrepared    logical [1 x 1]     True after prepare, false after
%                                       release.
%     StateSize     double  [1 x 1]     n, from the context at prepare.
%     FdFloor       double  [1 x 1]     Floor of the finite-difference step
%                                       scale, m and m/s. Default 1.
%     Bound         struct  [1 x 1]     After prepare: .accel @(t, R, V) and
%                                       .gradient @(t, r, v), the two bound
%                                       callers THE STEPPING LOOP USES
%                                       (L3.1: "the stepper picks between
%                                       two handles"). They carry no
%                                       counting and no validation: the
%                                       kernel counts once per step through
%                                       Budget and checks finiteness itself.
%                                       For a vectorized handle source
%                                       .accel IS the user's handle. [] when
%                                       not prepared.
%     ParameterSpec, Breakpoints, BreakpointKinds   The prepared source's.
%
%   METHODS
%     Dynamics    Constructor. INPUTS source (gjToolbox.DynamicsSource, or a
%                 function_handle @(t, r, v) wrapped in
%                 gjToolbox.FunctionHandleSource). OPTIONS Binding string
%                 ("auto"); Budget gjToolbox.Budget (a new one); FdFloor
%                 double (1).
%     prepare     INPUT context (gjToolbox.DynamicsSource.context). Prepares
%                 the source, validates the result and a declared gradient,
%                 binds the callers. OUTPUT none (handle).
%     accel       INPUTS t double [1x1], R and V double [n x m], phase
%                 (gjToolbox.Phase | index | name, default "user"). OUTPUT A
%                 double [n x m], counted, finite. The VALIDATED path, for
%                 startup, events, interpolation and users; its cost over
%                 the bare handle (measured, section 5c) is why the stepping
%                 loop uses Bound instead.
%     gradient    INPUTS t, r, v [n x 1], phase (default "user", counted only
%                 for the finite-difference path: 4n evaluations). OUTPUTS
%                 Gr, Gv [n x n], Gp [n x pA] (D-37 I1).
%     evaluate    INPUTS t, R, V, want logical [1 x 3], phase. OUTPUTS A,
%                 Gr, Gv, Gp; fused when the source is, else composed.
%     needsRestart  INPUTS t, R, V. OUTPUT logical, from the source.
%     swapSource  INPUT src, an updated copy of the current source (same
%                 class; prepared if the adapter is). Rebinds the callers.
%                 For value sources that change at a restart (Encke).
%     release     Tears the source down; IsPrepared becomes false.
%
%   ERRORS
%     gjToolbox:dynamics:notPrepared       accel, gradient or evaluate
%                                          before prepare (or after release);
%                                          also a source whose prepare did
%                                          not return a prepared copy.
%     gjToolbox:dynamics:shapeChanged      A is not the size of R, or R and
%                                          V disagree, or n differs from the
%                                          context's StateSize.
%     gjToolbox:dynamics:nonFinite         A holds NaN or Inf; the message
%                                          names t and the first offending
%                                          column.
%     gjToolbox:dynamics:gradientMismatch  A declared gradient differs from
%                                          central differences at the probe
%                                          state by more than 1e-6 relative.
%     gjToolbox:dynamics:paramColumns      Gp has other than pA columns, pA
%                                          the parameters active at t.
%     gjToolbox:dynamics:binding           Binding is not one of the four
%                                          names, or "scalar" was asked of a
%                                          source that is not a
%                                          FunctionHandleSource.
%     gjToolbox:validator:dynamics         source is neither a
%                                          DynamicsSource nor a handle.
%     gjToolbox:dynamics:swapSource        The replacement is another class,
%                                          or unprepared while the adapter
%                                          is prepared.
%   Warnings:
%     gjToolbox:dynamics:fdGradient        Once, at construction, when the
%                                          source has no gradient.
%
%   ALGORITHM
%     Column loop for "scalar": A(:, j) = f(t, R(:, j), V(:, j)). Finite
%     differences: for each component i, x +- d e_i with d = cbrt(eps) *
%     max(||x||, FdFloor) - the vector's norm, so that a component near
%     zero keeps a step that clears roundoff (D-58) - and G(:, i) = (a+ -
%     a-) / (2 d); truncation error
%     ~ d^2 |a'''|/6 and roundoff ~ eps |a| / d balance at cbrt(eps), the
%     standard choice (Nocedal and Wright 2006, sec. 8.1). Gradient check:
%     ||Gr - Gr_fd|| / max(||Gr||, tiny) < 1e-6, likewise Gv.
%
%   EXAMPLE
%     mu  = 3.986004418e14;
%     dyn = gjToolbox.Dynamics(@(t, r, v) -mu * r / norm(r)^3);
%     g   = gjToolbox.Grid(0, 60, 100);
%     dyn.prepare(gjToolbox.DynamicsSource.context(g, StateSize = 3));
%     a   = dyn.accel(0, [7e6; 0; 0], [0; 7.5e3; 0], gjToolbox.Phase.Predictor);
%     dyn.Budget.total     % 1
%
%   REFERENCES
%     Nocedal, J. and Wright, S. J. (2006). Numerical Optimization, 2nd ed.,
%     Springer, section 8.1 (finite-difference derivative approximations).
%
%   See also GJTOOLBOX.DYNAMICSSOURCE, GJTOOLBOX.FUNCTIONHANDLESOURCE,
%   GJTOOLBOX.BUDGET, GJTOOLBOX.CHECKSOURCE.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-09-14 09:00 UTC by Claude Fable 5.1 (Anthropic).

    properties (SetAccess = private)
        Source
        Binding (1, 1) string = "auto"
        Budget
        HasGradient (1, 1) logical = false
        IsFused (1, 1) logical = false
        CountsColumns (1, 1) logical = true
        IsPrepared (1, 1) logical = false
        StateSize = []
        FdFloor (1, 1) double = 1
        Bound = []
    end

    properties (Dependent, SetAccess = private)
        ParameterSpec
        Breakpoints
        BreakpointKinds
    end

    properties (Access = private)
        accelFcn = []      % bound @(t, R, V) -> A, resolved at prepare
        gradFcn = []       % bound @(t, r, v) -> [Gr, Gv, Gp]
    end

    methods
        function obj = Dynamics(source, options)
            %DYNAMICS Bind a source (or a handle) to a budget.
            arguments
                source
                options.Binding (1, 1) string = "auto"
                options.Budget = []
                options.FdFloor (1, 1) double {mustBePositive} = 1
            end
            if isa(source, 'function_handle')
                source = gjToolbox.FunctionHandleSource(source);
            elseif ~isa(source, 'gjToolbox.DynamicsSource')
                error('gjToolbox:validator:dynamics', ...
                    ['The source must be a gjToolbox.DynamicsSource or a ' ...
                     '@(t, r, v) handle; got %s.'], gjToolbox.valueSummary(source));
            end
            if ~any(options.Binding == ["auto", "scalar", "vectorized", "mex"])
                error('gjToolbox:dynamics:binding', ...
                    ['Binding must be "auto", "scalar", "vectorized" or "mex"; ' ...
                     'got "%s".'], options.Binding);
            end
            binding = options.Binding;
            if binding == "auto"
                if source.isVectorized()
                    binding = "vectorized";
                else
                    binding = "scalar";
                end
            end
            if binding == "scalar" && ~isa(source, 'gjToolbox.FunctionHandleSource')
                error('gjToolbox:dynamics:binding', ...
                    ['Binding "scalar" (a column loop) is for plain handles; ' ...
                     'a %s implements the n-by-m interface itself.'], class(source));
            end
            if isempty(options.Budget)
                options.Budget = gjToolbox.Budget();
            end
            obj.Source = source;
            obj.Binding = binding;
            obj.Budget = options.Budget;
            obj.FdFloor = options.FdFloor;
            obj.HasGradient = logical(source.hasGradient());
            obj.IsFused = logical(source.isFused());
            obj.CountsColumns = logical(source.countsColumns());
            if ~obj.HasGradient
                warning('gjToolbox:dynamics:fdGradient', ...
                    ['%s declares no analytic gradient; gradients will be central ' ...
                     'differences (4n force evaluations each, ~1e-8 relative), ' ...
                     'which caps the accuracy of any state transition matrix.'], ...
                    class(source));
            end
        end

        function prepare(obj, context)
            %PREPARE Prepare the source, validate it, bind the callers.
            src = obj.Source.prepare(context);
            if ~isa(src, 'gjToolbox.DynamicsSource') || ~src.IsPrepared
                error('gjToolbox:dynamics:notPrepared', ...
                    '%s.prepare must return a prepared copy (IsPrepared true).', ...
                    class(obj.Source));
            end
            iCheckSpec(src.ParameterSpec, class(src));
            obj.Source = src;
            obj.StateSize = context.StateSize;
            obj.IsPrepared = true;
            obj.bindCallers();

            % ---- eager gradient validation at the probe state -------------
            ps = context.ProbeState;
            if obj.HasGradient && ~isempty(ps)
                [Gr, Gv] = src.gradient(ps.t, ps.r, ps.v);
                [Fr, Fv] = iFdGradient(obj.accelFcn, ps.t, ps.r, ps.v, obj.FdFloor);
                er = norm(Gr - Fr, 'fro') / max(norm(Fr, 'fro'), realmin);
                ev = norm(Gv - Fv, 'fro') / ...
                    max(norm(Fv, 'fro'), 1e-300 + norm(Gv, 'fro'));
                % 1e-6 relative: two orders above the ~1e-8 accuracy of the
                % central difference, so only a real defect (sign, transpose,
                % missing term) can reach it (L3.1 prompt).
                if er > 1e-6 || ev > 1e-6
                    error('gjToolbox:dynamics:gradientMismatch', ...
                        ['%s.gradient disagrees with central differences of its ' ...
                         'own accel at the probe state: Gr %.2e, Gv %.2e relative ' ...
                         '(limit 1e-6). A sign error or a transpose yields a ' ...
                         'plausible STM and a biased answer - fix it here.'], ...
                        class(src), er, ev);
                end
            end
        end

        function A = accel(obj, t, R, V, phase)
            %ACCEL One counted, validated force evaluation over m columns.
            %   Hot path: no arguments block.
            if ~obj.IsPrepared
                error('gjToolbox:dynamics:notPrepared', ...
                    'accel before prepare: call dyn.prepare(context) first.');
            end
            if nargin < 5
                phase = 6;                      % gjToolbox.Phase.User
            end
            [n, m] = size(R);
            if n ~= obj.StateSize || ~isequal(size(V), [n, m])
                error('gjToolbox:dynamics:shapeChanged', ...
                    'R is %dx%d and V is %dx%d; the state size is %d.', ...
                    n, m, size(V, 1), size(V, 2), obj.StateSize);
            end
            A = obj.accelFcn(t, R, V);
            if obj.CountsColumns
                obj.Budget.count(phase, m);
            else
                obj.Budget.count(phase, 1);
            end
            if ~isequal(size(A), [n, m])
                error('gjToolbox:dynamics:shapeChanged', ...
                    'accel returned %dx%d for an %dx%d state.', ...
                    size(A, 1), size(A, 2), n, m);
            end
            if ~all(isfinite(A), 'all')
                bad = find(~all(isfinite(A), 1), 1);
                error('gjToolbox:dynamics:nonFinite', ...
                    'accel returned a non-finite value at t = %.17g s, column %d.', ...
                    t, bad);
            end
        end

        function [Gr, Gv, Gp] = gradient(obj, t, r, v, phase)
            %GRADIENT Analytic gradient, or the finite-difference fallback.
            if ~obj.IsPrepared
                error('gjToolbox:dynamics:notPrepared', ...
                    'gradient before prepare: call dyn.prepare(context) first.');
            end
            if nargin < 5
                phase = 6;
            end
            [Gr, Gv, Gp] = obj.gradFcn(t, r, v);
            if ~obj.HasGradient
                obj.Budget.count(phase, 4 * numel(r));
            end
            obj.checkParamColumns(Gp, t);
        end

        function [A, Gr, Gv, Gp] = evaluate(obj, t, R, V, want, phase)
            %EVALUATE Fused accel + gradient when the source offers it.
            if ~obj.IsPrepared
                error('gjToolbox:dynamics:notPrepared', ...
                    'evaluate before prepare: call dyn.prepare(context) first.');
            end
            if nargin < 6
                phase = 6;
            end
            if obj.IsFused
                [A, Gr, Gv, Gp] = obj.Source.evaluate(t, R, V, want);
                if want(1)
                    if obj.CountsColumns
                        obj.Budget.count(phase, size(R, 2));
                    else
                        obj.Budget.count(phase, 1);
                    end
                    if ~all(isfinite(A), 'all')
                        bad = find(~all(isfinite(A), 1), 1);
                        error('gjToolbox:dynamics:nonFinite', ...
                            ['evaluate returned a non-finite value at t = %.17g s, ' ...
                             'column %d.'], t, bad);
                    end
                end
                if want(3)
                    obj.checkParamColumns(Gp, t);
                end
                return
            end
            A = []; Gr = []; Gv = []; Gp = [];
            if want(1)
                A = obj.accel(t, R, V, phase);
            end
            if want(2) || want(3)
                [Gr, Gv, Gp] = obj.gradient(t, R(:, 1), V(:, 1), phase);
                if ~want(2)
                    Gr = []; Gv = [];
                end
                if ~want(3)
                    Gp = [];
                end
            end
        end

        function tf = needsRestart(obj, t, R, V)
            %NEEDSRESTART The source's run-time breakpoint predicate.
            tf = obj.Source.needsRestart(t, R, V);
        end

        function swapSource(obj, src)
            %SWAPSOURCE Replace the source with an updated copy of itself.
            %   For value-class sources that change at a restart (an Encke
            %   re-osculation): the copy must be the same class and, if the
            %   adapter is prepared, prepared too; the callers are rebound.
            if ~isa(src, class(obj.Source))
                error('gjToolbox:dynamics:swapSource', ...
                    'swapSource needs a %s; got %s.', class(obj.Source), class(src));
            end
            if obj.IsPrepared && ~src.IsPrepared
                error('gjToolbox:dynamics:swapSource', ...
                    'The adapter is prepared; the replacement source must be too.');
            end
            obj.Source = src;
            if obj.IsPrepared
                obj.bindCallers();
            end
        end

        function release(obj)
            %RELEASE Tear the source down.
            if obj.IsPrepared
                obj.Source = obj.Source.release();
            end
            obj.IsPrepared = false;
            obj.accelFcn = [];
            obj.gradFcn = [];
            obj.Bound = [];
        end

        function s = get.ParameterSpec(obj)
            s = obj.Source.ParameterSpec;
        end

        function b = get.Breakpoints(obj)
            b = obj.Source.Breakpoints;
        end

        function k = get.BreakpointKinds(obj)
            k = obj.Source.BreakpointKinds;
            if isempty(k) && ~isempty(obj.Source.Breakpoints)
                k = repmat("discontinuity", size(obj.Source.Breakpoints));
            end
        end
    end

    methods (Access = private)
        function bindCallers(obj)
            %BINDCALLERS Binding, resolved once into two handles.
            %   A vectorized handle source binds to the handle ITSELF (no
            %   extra call layer); the column loop and a general source's
            %   accel method each cost one layer.
            src = obj.Source;
            switch obj.Binding
                case "scalar"
                    f = src.Accel;
                    obj.accelFcn = @(t, R, V) iColumnLoop(f, t, R, V);
                otherwise
                    if isa(src, 'gjToolbox.FunctionHandleSource')
                        obj.accelFcn = src.Accel;
                    else
                        obj.accelFcn = @(t, R, V) src.accel(t, R, V);
                    end
            end
            if obj.HasGradient
                obj.gradFcn = @(t, r, v) src.gradient(t, r, v);
            else
                floorScale = obj.FdFloor;
                a = obj.accelFcn;
                obj.gradFcn = @(t, r, v) iFdGradient(a, t, r, v, floorScale);
            end
            obj.Bound = struct('accel', obj.accelFcn, 'gradient', obj.gradFcn);
        end

        function checkParamColumns(obj, Gp, t)
            %CHECKPARAMCOLUMNS Gp must have one column per ACTIVE parameter.
            spec = obj.Source.ParameterSpec;
            pA = nnz(gjToolbox.DynamicsSource.activeAt(spec, t));
            if size(Gp, 2) ~= pA
                error('gjToolbox:dynamics:paramColumns', ...
                    ['gradient returned Gp with %d columns at t = %.17g s; %d ' ...
                     'parameters are active there (D-37 I1: active columns only).'], ...
                    size(Gp, 2), t, pA);
            end
        end
    end
end

% =========================================================================
function A = iColumnLoop(f, t, R, V)
%ICOLUMNLOOP Binding "scalar": one handle call per column.
m = size(R, 2);
if m == 1                       % the trajectory-only case: no loop, no copy
    A = f(t, R, V);
    return
end
A = zeros(size(R));
for j = 1:m
    A(:, j) = f(t, R(:, j), V(:, j));
end
end

% -------------------------------------------------------------------------
function [Gr, Gv, Gp] = iFdGradient(a, t, r, v, floorScale)
%IFDGRADIENT Central differences of a bound accel, 4n evaluations.
n = numel(r);
Gr = zeros(n, n);
Gv = zeros(n, n);
c = eps^(1/3);                                  % cbrt(eps): see ALGORITHM
% one step per vector, scaled by its NORM: a component near zero (a state
% on an axis) would otherwise get a step that leaves the difference in
% roundoff (measured 2.2e-6 relative at r = [7e6 100 100], section 5f)
dr = c * max(norm(r), floorScale);
dv = c * max(norm(v), floorScale);
for i = 1:n
    e = zeros(n, 1); e(i) = dr;
    Gr(:, i) = (a(t, r + e, v) - a(t, r - e, v)) / (2 * dr);
    e(i) = dv;
    Gv(:, i) = (a(t, r, v + e) - a(t, r, v - e)) / (2 * dv);
end
Gp = zeros(n, 0);
end

% -------------------------------------------------------------------------
function iCheckSpec(spec, name)
%ICHECKSPEC The five-field ParameterSpec contract, after prepare.
want = {'Count', 'ActiveFrom', 'ActiveTo', 'Id', 'Meta'};
if ~isstruct(spec) || ~isscalar(spec) || ~isequal(sort(fieldnames(spec)), sort(want(:)))
    error('gjToolbox:dynamics:notPrepared', ...
        ['%s.prepare must materialise ParameterSpec with exactly the fields ' ...
         'Count, ActiveFrom, ActiveTo, Id, Meta ' ...
         '(gjToolbox.DynamicsSource.parameterSpec).'], ...
        name);
end
if spec.Count ~= numel(spec.ActiveFrom) || spec.Count ~= numel(spec.ActiveTo)
    error('gjToolbox:dynamics:notPrepared', ...
        '%s: ParameterSpec.Count (%d) disagrees with its windows (%d, %d).', ...
        name, spec.Count, numel(spec.ActiveFrom), numel(spec.ActiveTo));
end
end
