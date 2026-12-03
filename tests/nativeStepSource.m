classdef nativeStepSource < gjToolbox.DynamicsSource
%NATIVESTEPSOURCE A native source with a step force at a declared restart.
%   The native twin of tGjPropagate.stepSource, for tNative (decision D-302):
%   x'' = -w^2 x + F H(t - TStep), y'' = -w^2 y, z'' = -w^2 z, with w = 2 pi
%   / 5400 s, F = 1e-3 m/s^2 and H(0) = 1, the step DECLARED as a restart.
%   The model is the gateway's step fixture, gj_model_step in
%   csrc/gj_model.h, the one fixture there that reads t, and it reads it in
%   a comparison: a sample asked exactly at TStep answers one branch only,
%   which is what makes the side a native arc asks on measurable.
%
%   ONE MODEL FROM EVERY CALL PATH, as in nativeJ2Source: accel() evaluates
%   the entry prepare() published, so the same source bound "auto" steps in
%   MATLAB and bound "native" steps in C, evaluating one model bitwise.
%
%   It is not discovered as a test class: the runner keeps tests/t*.m.
%
%   SYNTAX
%     src = nativeStepSource()
%
%   PROPERTIES
%     StateSize      double  [1 x 1]  n, always 3.
%     ParameterRule  string  [1 x 1]  "none".
%     Vectorized     logical [1 x 1]  true.
%     TStep          double  [1 x 1]  s, the step and the declared restart.
%
%   METHODS
%     nativeStepSource  Constructor. No inputs. Builds no entry.
%     prepare           Publish the entry. INPUT context struct [1x1],
%                       unread. OUTPUT obj, prepared.
%     accel             Evaluate the published entry. INPUTS t double
%                       [1x1], R, V double [3 x m]. OUTPUT A double [3 x m].
%     hasGradient       OUTPUT tf, true: the exact gradient is -w^2 I.
%     gradient          INPUTS t, r, v. OUTPUTS Gr = -w^2 I, Gv = 0 [3x3],
%                       Gp [3x0].
%     release           Let go of the entry. OUTPUT obj, unprepared.
%
%   ERRORS
%     gjToolbox:native:notBuilt       prepare() on a tree without the
%                                     kernel, raised through
%                                     gjToolbox.nativeStepper.
%     gjToolbox:dynamics:notPrepared  accel() before prepare().
%
%   ALGORITHM
%     None. This is a fixture.
%
%   EXAMPLE
%     if gjToolbox.nativeStepper("available")
%         dyn = gjToolbox.Dynamics(nativeStepSource(), Binding = "native");
%     end
%
%   See also NATIVEJ2SOURCE, TNATIVE, TGJPROPAGATE.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-12-03 18:00 UTC by Claude Opus 5.5 (Anthropic).

    properties (SetAccess = protected)
        StateSize = 3
        ParameterRule = "none"
    end

    properties (Constant)
        W = 2 * pi / 5400
        Force = 1e-3
        TStep = 1800
    end

    properties (SetAccess = private)
        Vectorized = true
    end

    methods
        function obj = nativeStepSource()
            obj.Breakpoints = nativeStepSource.TStep;
            obj.BreakpointKinds = "restart";
        end

        function obj = prepare(obj, context)                      %#ok<INUSD>
            % Built here and nowhere earlier, as nativeJ2Source says why.
            obj.NativeEntry = gjToolbox.nativeStepper("modelStep", ...
                nativeStepSource.W ^ 2, nativeStepSource.Force, ...
                nativeStepSource.TStep);
            obj.ParameterSpec = gjToolbox.DynamicsSource.emptySpec();
            obj.IsPrepared = true;
        end

        function A = accel(obj, t, R, V)
            obj.requirePrepared();
            A = gjToolbox.nativeStepper("accel", obj.NativeEntry, t, R, V);
        end

        function tf = hasGradient(~)
            tf = true;
        end

        function [Gr, Gv, Gp] = gradient(~, t, r, v)                %#ok<INUSD>
            Gr = -nativeStepSource.W ^ 2 * eye(3);
            Gv = zeros(3);
            Gp = zeros(3, 0);
        end

        function obj = release(obj)
            obj.NativeEntry = [];
            obj.IsPrepared = false;
        end
    end
end
