classdef (Abstract) DynamicsSource
%DYNAMICSSOURCE The frozen interface between the integrator and a force model.
%   Any object a force-model toolbox hands to the integrator inherits from
%   this class. THIS DEFINITION IS NORMATIVE (handover L3.1, D-37, D-39): it
%   is what lets force models be written, extended and replaced in a
%   separate toolbox without touching the integrator. Changing it is a
%   breaking change to both toolboxes.
%
%   THE THREE-PHASE LIFECYCLE
%     CONSTRUCT  once per model, expensive, shareable across runs and parfor
%                workers; nothing here may depend on the arc, the grid or
%                the column count.
%     PREPARE    once per RUN: prepare(obj, context) returns a prepared
%                COPY with IsPrepared true, ParameterSpec materialised
%                against THIS grid and Breakpoints node-aligned. Build
%                interpolants over context.StencilSpan, allocate workspace
%                for context.MaxColumns.
%     EVALUATE   2-3 times per step, allocation-free, physics only.
%   accel on an unprepared source must error gjToolbox:dynamics:notPrepared
%   (gjToolbox.Dynamics enforces it; a source may too). Lazy initialisation
%   on the first accel is FORBIDDEN: it poisons the budget, slows the first
%   step and puts mutable state where parfor finds it.
%
%   THE FIVE RULES
%     1. PARAMETER VALUES NEVER CROSS THE INTERFACE. accel and gradient take
%        no parameter argument; values are bound inside the source.
%     2. THE INTEGRATOR NEVER INTERPRETS PARAMETER IDENTITY. It uses
%        ParameterSpec.Count to size columns, .ActiveFrom/.ActiveTo to drive
%        the time-windowed scheme and .Id for the mismatch check; .Meta is
%        opaque and handed back untouched.
%     3. GRADIENTS ARE OPTIONAL BUT DECLARED. hasGradient must be honest: a
%        gradient that returns zeros instead of declaring absence is a
%        defect, because zeros are indistinguishable from a forgotten one.
%     4. BREAKPOINTS ARE THE SOURCE'S RESPONSIBILITY: it knows where its
%        discontinuities are; they flow into the planner automatically.
%     5. SOURCES ARE PARFOR-SAFE: value semantics throughout, no shared
%        handle state (gjToolbox.checkSource tests it).
%
%   WHAT THE INTEGRATOR PROMISES IN RETURN
%     prepare is called exactly once per run, after the grid exists and
%     before any accel; column 1 of R and V is the trajectory; t lies within
%     context.StencilSpan; release runs under onCleanup, so a failed run does
%     not leak; t is a node offset except in the startup's initial guess (RK
%     stage times) and in event refinement (fractional sigma), and
%     context.OffNodeEvaluations says whether either can occur (D-37 I7).
%
%   THE ONE THING A SOURCE MUST NOT ASSUME: accel is called
%   NON-MONOTONICALLY and REPEATEDLY AT THE SAME t. Predictor and corrector
%   both evaluate at t(n+1); event bisection runs backwards and forwards
%   within a step; the interpolant re-evaluates anywhere. A source that
%   advances a data cursor or caches "last t" assuming forward progress
%   produces silently wrong values during event location.
%
%   SYNTAX
%     classdef MySource < gjToolbox.DynamicsSource
%     obj = obj.prepare(context)
%     A = obj.accel(t, R, V)
%     [Gr, Gv, Gp] = obj.gradient(t, r, v)
%     [A, Gr, Gv, Gp] = obj.evaluate(t, R, V, want)
%     ctx = gjToolbox.DynamicsSource.context(grid, Name = Value)
%     spec = gjToolbox.DynamicsSource.parameterSpec(activeFrom, activeTo, id, meta)
%
%   PROPERTIES
%     StateSize        double  [1 x 1]  Abstract. n, the state length.
%     ParameterRule    any              Abstract. How parameters are
%                                       GENERATED, not how many: a fixed
%                                       count, or a rule such as "3 per 900 s
%                                       bucket" whose count depends on the
%                                       arc. Opaque to the integrator.
%     ParameterSpec    struct  [1 x 1]  Materialised by prepare. Exactly the
%                                       fields .Count (p), .ActiveFrom and
%                                       .ActiveTo (1 x p, offsets s, -Inf /
%                                       +Inf for always), .Id (string, a
%                                       hash of the definition) and .Meta
%                                       (opaque). Empty [] before prepare.
%                                       A parameter with -Inf AND +Inf is
%                                       GLOBAL and never an integrator
%                                       column (D-37 I9).
%     Breakpoints      double  [1 x B]  Node-aligned offsets, s, at which
%                                       the difference table must restart.
%     BreakpointKinds  string  [1 x B]  "discontinuity" (-> restart) or
%                                       "marker" (-> carry); default all
%                                       "discontinuity" when empty.
%     IsPrepared       logical [1 x 1]  True on the copy prepare returns.
%
%   METHODS
%     prepare        Abstract. INPUTS context struct (see context). OUTPUT
%                    the prepared copy.
%     accel          Abstract. INPUTS t double [1x1] offset s, R and V
%                    double [n x m]. OUTPUT A double [n x m], m/s^2.
%     hasGradient    Abstract. OUTPUT logical [1x1], honest.
%     gradient       INPUTS t, r and v [n x 1] (the trajectory column).
%                    OUTPUTS Gr, Gv double [n x n] (da/dr, da/dv), Gp
%                    double [n x pA] for the pA parameters ACTIVE at t
%                    under [ActiveFrom, ActiveTo), in ParameterSpec order,
%                    never the inactive ones. Default errors
%                    gjToolbox:dynamics:noGradient.
%     evaluate       Fused form. INPUTS t, R, V, want logical [1 x 3] =
%                    [accel, gradient, params]. OUTPUTS A, Gr, Gv, Gp; what
%                    is not wanted is []. Default calls accel and gradient.
%     isFused        OUTPUT logical: evaluate is cheaper than accel plus
%                    gradient. Default false.
%     isVectorized   OUTPUT logical: accel accepts n-by-m. Default true.
%     countsColumns  OUTPUT logical: each column of a call is one force
%                    evaluation (default true); false means one per call,
%                    for wrappers whose extra columns are linear algebra.
%     needsRestart   INPUTS t, R, V after an ACCEPTED step. OUTPUT logical:
%                    restart the table at this node (D-37 I6). Default
%                    false. Allocation-free, no force evaluation.
%     release        Teardown, called under onCleanup. OUTPUT the object.
%     context        (Static) Build the context struct for prepare. INPUTS
%                    grid gjToolbox.Grid; options StencilSpan [1x2] (default
%                    the grid span), StateSize (default 3), MaxColumns
%                    (default 1), WantGradient (false), WantParamPartials
%                    (false), CorrectorIters (1), OffNodeEvaluations
%                    (false), ProbeState (struct .t .r .v, default []).
%                    OUTPUT struct with those fields plus .Grid, .Epoch
%                    (the grid's Epoch), .Span.
%     parameterSpec  (Static) Build and validate a ParameterSpec. INPUTS
%                    activeFrom, activeTo double [1 x p], id string, meta
%                    (any, default struct()). OUTPUT the struct; .Count = p.
%     isGlobal       (Static) INPUT spec. OUTPUT logical [1 x p], true for
%                    global parameters.
%     activeAt       (Static) INPUTS spec, t. OUTPUT logical [1 x p], the
%                    parameters active at t: ActiveFrom <= t < ActiveTo and
%                    not global.
%
%   ERRORS
%     gjToolbox:dynamics:noGradient      gradient called on a source that
%                                        does not override it.
%     gjToolbox:dynamics:parameterSpec   parameterSpec: sizes disagree,
%                                        ActiveTo < ActiveFrom, or a NaN.
%     gjToolbox:dynamics:context         context: StencilSpan does not
%                                        cover the grid span, or ProbeState
%                                        lacks .t .r .v.
%
%   ALGORITHM
%     None: an interface. The defaults are the smallest honest behaviour.
%
%   EXAMPLE
%     classdef Kepler < gjToolbox.DynamicsSource
%         properties (SetAccess = protected)
%             StateSize = 3; ParameterRule = "none";
%         end
%         methods
%             function obj = prepare(obj, ~)
%                 obj.ParameterSpec = gjToolbox.DynamicsSource.parameterSpec( ...
%                     zeros(1, 0), zeros(1, 0), "none");
%                 obj.IsPrepared = true;
%             end
%             function A = accel(~, ~, R, ~)
%                 A = -3.986004418e14 * R ./ vecnorm(R).^3;
%             end
%             function tf = hasGradient(~), tf = false; end
%         end
%     end
%
%   See also GJTOOLBOX.DYNAMICS, GJTOOLBOX.FUNCTIONHANDLESOURCE,
%   GJTOOLBOX.CHECKSOURCE, GJTOOLBOX.GRID.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-09-14 09:00 UTC by Claude Fable 5.1 (Anthropic).

    properties (Abstract, SetAccess = protected)
        StateSize
        ParameterRule
    end

    properties (SetAccess = protected)
        ParameterSpec = []
        Breakpoints (1, :) double = zeros(1, 0)
        BreakpointKinds (1, :) string = strings(1, 0)
        IsPrepared (1, 1) logical = false
    end

    methods (Abstract)
        obj = prepare(obj, context)
        A = accel(obj, t, R, V)
        tf = hasGradient(obj)
    end

    methods
        function [Gr, Gv, Gp] = gradient(obj, t, r, v)          %#ok<INUSD>
            %GRADIENT Default: this source declares no analytic gradient.
            error('gjToolbox:dynamics:noGradient', ...
                ['%s does not implement gradient(); hasGradient() must ' ...
                 'return false, and gjToolbox.Dynamics then falls back to ' ...
                 'finite differences.'], class(obj));
        end

        function [A, Gr, Gv, Gp] = evaluate(obj, t, R, V, want)
            %EVALUATE Fused form: accel and gradient in one call.
            A = []; Gr = []; Gv = []; Gp = [];
            if want(1)
                A = obj.accel(t, R, V);
            end
            if want(2) || want(3)
                [Gr, Gv, Gp] = obj.gradient(t, R(:, 1), V(:, 1));
                if ~want(2)
                    Gr = []; Gv = [];
                end
                if ~want(3)
                    Gp = [];
                end
            end
        end

        function tf = isFused(~)
            %ISFUSED Default: evaluate is not cheaper than accel + gradient.
            tf = false;
        end

        function tf = isVectorized(~)
            %ISVECTORIZED Default: accel takes n-by-m, as the interface says.
            tf = true;
        end

        function tf = countsColumns(~)
            %COUNTSCOLUMNS Default: every column of a call is a force evaluation.
            %   A wrapper whose extra columns are linear algebra on one
            %   evaluation (gjToolbox.VariationalSource) answers false, and
            %   gjToolbox.Dynamics then counts one per call (D-40).
            tf = true;
        end

        function tf = needsRestart(~, ~, ~, ~)
            %NEEDSRESTART Default: no run-time breakpoints.
            tf = false;
        end

        function obj = release(obj)
            %RELEASE Default teardown: nothing to release.
        end
    end

    methods (Static)
        function ctx = context(grid, options)
            %CONTEXT The struct prepare receives: one authority for its fields.
            arguments
                grid (1, 1) gjToolbox.Grid
                options.StencilSpan (1, 2) double = grid.span()
                options.StateSize (1, 1) double {mustBePositive, mustBeInteger} = 3
                options.MaxColumns (1, 1) double {mustBePositive, mustBeInteger} = 1
                options.WantGradient (1, 1) logical = false
                options.WantParamPartials (1, 1) logical = false
                options.CorrectorIters (1, 1) double {mustBeNonnegative} = 1
                options.OffNodeEvaluations (1, 1) logical = false
                options.ProbeState = []
            end
            sp = grid.span();
            st = options.StencilSpan;
            if min(st) > min(sp) || max(st) < max(sp)
                error('gjToolbox:dynamics:context', ...
                    'StencilSpan [%g %g] must cover the grid span [%g %g].', ...
                    st(1), st(2), sp(1), sp(2));
            end
            ps = options.ProbeState;
            if ~isempty(ps) && ~(isstruct(ps) && all(isfield(ps, {'t', 'r', 'v'})))
                error('gjToolbox:dynamics:context', ...
                    'ProbeState must be a struct with fields t, r and v, or [].');
            end
            ctx = struct('Grid', grid, 'Epoch', grid.Epoch, 'Span', sp, ...
                'StencilSpan', st, 'StateSize', options.StateSize, ...
                'MaxColumns', options.MaxColumns, ...
                'WantGradient', options.WantGradient, ...
                'WantParamPartials', options.WantParamPartials, ...
                'CorrectorIters', options.CorrectorIters, ...
                'OffNodeEvaluations', options.OffNodeEvaluations, ...
                'ProbeState', ps);
        end

        function spec = parameterSpec(activeFrom, activeTo, id, meta)
            %PARAMETERSPEC Build and validate the five-field parameter spec.
            arguments
                activeFrom (1, :) double
                activeTo (1, :) double
                id (1, 1) string
                meta = struct()
            end
            p = numel(activeFrom);
            if numel(activeTo) ~= p
                error('gjToolbox:dynamics:parameterSpec', ...
                    ['ActiveFrom (%d) and ActiveTo (%d) must have one entry per ' ...
                     'parameter.'], p, numel(activeTo));
            end
            if any(isnan(activeFrom)) || any(isnan(activeTo)) ...
                    || any(activeTo < activeFrom)
                error('gjToolbox:dynamics:parameterSpec', ...
                    'Every window needs ActiveFrom <= ActiveTo and no NaN.');
            end
            spec = struct('Count', p, 'ActiveFrom', activeFrom, ...
                'ActiveTo', activeTo, 'Id', id, 'Meta', meta);
        end

        function tf = isGlobal(spec)
            %ISGLOBAL True for parameters active over (-Inf, +Inf): never columns.
            tf = isinf(spec.ActiveFrom) & spec.ActiveFrom < 0 & ...
                 isinf(spec.ActiveTo) & spec.ActiveTo > 0;
        end

        function tf = activeAt(spec, t)
            %ACTIVEAT The windowed parameters active at offset t.
            tf = spec.ActiveFrom <= t & t < spec.ActiveTo & ...
                ~gjToolbox.DynamicsSource.isGlobal(spec);
        end
    end
end
