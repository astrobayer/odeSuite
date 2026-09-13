classdef FunctionHandleSource < gjToolbox.DynamicsSource
%FUNCTIONHANDLESOURCE Wrap a plain @(t, r, v) acceleration handle as a source.
%   The one concrete gjToolbox.DynamicsSource the integrator ships: it makes
%   the minimal call work with zero ceremony and is the reference example for
%   force-model authors. A bare handle knows nothing about the arc, so its
%   prepare only records the state size the context carries; it declares no
%   parameters and no breakpoints.
%
%   SYNTAX
%     src = gjToolbox.FunctionHandleSource(f)
%     src = gjToolbox.FunctionHandleSource(f, Gradient = g, Vectorized = tf)
%
%   PROPERTIES
%     StateSize      double  [1 x 1]  n; [] until prepare, or given.
%     ParameterRule  string  [1 x 1]  "none".
%     Accel          function_handle  @(t, r, v) -> a.
%     Gradient       function_handle  @(t, r, v) -> [Gr, Gv], or [].
%     (inherited)    ParameterSpec, Breakpoints, BreakpointKinds, IsPrepared.
%
%   METHODS
%     FunctionHandleSource  INPUTS f function_handle of arity 3
%                           (gjToolbox.mustBeFiniteHandle). OPTIONS Gradient
%                           function_handle of arity 3 returning [Gr, Gv]
%                           (default [], no gradient); Vectorized logical
%                           (default false: the handle is called one column
%                           at a time by gjToolbox.Dynamics); StateSize
%                           double (default [], taken from the context).
%     prepare               Records context.StateSize when none was given,
%                           materialises an empty ParameterSpec, sets
%                           IsPrepared. OUTPUT the prepared copy.
%     accel                 INPUTS t, R, V. OUTPUT the handle's value.
%     gradient              INPUTS t, r, v. OUTPUTS Gr, Gv from the
%                           Gradient handle, Gp = zeros(n, 0).
%     hasGradient           OUTPUT ~isempty(Gradient).
%     isVectorized          OUTPUT the Vectorized option.
%
%   ERRORS
%     gjToolbox:dynamics:noGradient   gradient called with no Gradient
%                                     handle (hasGradient is false).
%     gjToolbox:validator:finiteHandle   f or Gradient is not a resolvable
%                                     handle of arity 3.
%
%   ALGORITHM
%     Pure delegation; the column loop for a non-vectorized handle lives in
%     gjToolbox.Dynamics, so this class stays a value object with no logic.
%
%   EXAMPLE
%     mu  = 3.986004418e14;
%     src = gjToolbox.FunctionHandleSource(@(t, r, v) -mu * r / norm(r)^3);
%     ctx = gjToolbox.DynamicsSource.context(gjToolbox.Grid(0, 60, 10));
%     src = src.prepare(ctx);
%     a   = src.accel(0, [7e6; 0; 0], [0; 7.5e3; 0]);
%
%   See also GJTOOLBOX.DYNAMICSSOURCE, GJTOOLBOX.DYNAMICS.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-09-14 09:00 UTC by Claude Fable 5.1 (Anthropic).

    properties (SetAccess = protected)
        StateSize = []
        ParameterRule = "none"
        Accel
        Gradient = []
        Vectorized (1, 1) logical = false
    end

    methods
        function obj = FunctionHandleSource(f, options)
            %FUNCTIONHANDLESOURCE Wrap a handle.
            arguments
                f (1, 1) function_handle {gjToolbox.mustBeFiniteHandle(f, 3)}
                options.Gradient = []
                options.Vectorized (1, 1) logical = false
                options.StateSize double = []
            end
            if ~isempty(options.Gradient)
                gjToolbox.mustBeFiniteHandle(options.Gradient, 3);
            end
            obj.Accel = f;
            obj.Gradient = options.Gradient;
            obj.Vectorized = options.Vectorized;
            obj.StateSize = options.StateSize;
        end

        function obj = prepare(obj, context)
            %PREPARE Record the state size; nothing else depends on the arc.
            if isempty(obj.StateSize)
                obj.StateSize = context.StateSize;
            end
            obj.ParameterSpec = gjToolbox.DynamicsSource.parameterSpec( ...
                zeros(1, 0), zeros(1, 0), "none");
            obj.IsPrepared = true;
        end

        function A = accel(obj, t, R, V)
            %ACCEL Delegate to the handle.
            A = obj.Accel(t, R, V);
        end

        function [Gr, Gv, Gp] = gradient(obj, t, r, v)
            %GRADIENT Delegate to the Gradient handle.
            if isempty(obj.Gradient)
                error('gjToolbox:dynamics:noGradient', ...
                    ['This FunctionHandleSource has no Gradient handle; ' ...
                     'gjToolbox.Dynamics falls back to finite differences.']);
            end
            [Gr, Gv] = obj.Gradient(t, r, v);
            Gp = zeros(numel(r), 0);
        end

        function tf = hasGradient(obj)
            %HASGRADIENT Honest: true only with a Gradient handle.
            tf = ~isempty(obj.Gradient);
        end

        function tf = isVectorized(obj)
            %ISVECTORIZED As declared at construction.
            tf = obj.Vectorized;
        end
    end
end
