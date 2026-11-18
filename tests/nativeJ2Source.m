classdef nativeJ2Source < gjToolbox.DynamicsSource
%NATIVEJ2SOURCE A DynamicsSource that publishes a NATIVE entry, for tNative.
%   The MATLAB face of a compiled force model, written the way the frozen
%   interface says one must be: the entry is built inside prepare() and never
%   in the constructor, and release() lets go of it. The model behind the
%   entry is the gateway's own J2 fixture, csrc/gj_model.h, so this needs no
%   force-model toolbox and no second compiled file.
%
%   ONE MODEL FROM EVERY CALL PATH, which is what makes it an instrument.
%   accel() evaluates the SAME entry prepare() published, through
%   gjToolbox.nativeStepper("accel"). A run bound "vectorized" therefore
%   steps in MATLAB and evaluates the C model; a run bound "native" steps in
%   C and evaluates the same C model; and the two differ in exactly one
%   thing, the summation order of the stepping kernel (decision D-125).
%
%   It is not discovered as a test class: the runner keeps tests/t*.m, and
%   this file does not start with a t.
%
%   SYNTAX
%     src = nativeJ2Source()
%     src = nativeJ2Source(ServedUntil = tEnd)
%     src = nativeJ2Source(Gradient = true)    % publishes a NativeGradient (D-238)
%
%   PROPERTIES
%     StateSize      double  [1 x 1]  n, always 3.
%     ParameterRule  string  [1 x 1]  "none".
%     Vectorized     logical [1 x 1]  true: accel() takes n-by-m blocks, so
%                                     Binding "auto" resolves to
%                                     "vectorized".
%     ServedUntil    double  [1 x 1]  s. The model refuses every evaluation
%                                     at a later t with the "domain" status,
%                                     as a real model does past the end of
%                                     its data. Inf, the default, serves
%                                     every t.
%
%   METHODS
%     nativeJ2Source  Constructor. INPUT ServedUntil double [1x1], default
%                     Inf. OUTPUT src. Builds no entry.
%     prepare         Publish the entry. INPUT context struct [1x1],
%                     unread. OUTPUT obj, prepared, with NativeEntry set.
%     accel           Evaluate the published entry. INPUTS t double [1x1],
%                     R, V double [3 x m]. OUTPUT A double [3 x m].
%     hasGradient     OUTPUT tf: true with Gradient = true, else false.
%     declaresNativeGradient  OUTPUT tf: as hasGradient (D-238).
%     gradient        The C model's analytic partials through
%                     gjToolbox.nativeStepper("gradient"). INPUTS t double
%                     [1x1], r, v double [3x1]. OUTPUTS Gr, Gv double [3x3],
%                     Gp double [3x0]. Without Gradient = true the base
%                     class's refusal.
%     release         Let go of the entry. OUTPUT obj, unprepared.
%
%   ERRORS
%     gjToolbox:native:notBuilt       prepare() on a tree without the kernel,
%                                     raised through gjToolbox.nativeStepper.
%     gjToolbox:native:accel          accel() past ServedUntil, raised by the
%                                     gateway.
%     gjToolbox:dynamics:notPrepared  accel() or gradient() before
%                                     prepare().
%     gjToolbox:dynamics:noGradient   gradient() without Gradient = true.
%
%   ALGORITHM
%     None. This is a fixture.
%
%   EXAMPLE
%     if gjToolbox.nativeStepper("available")
%         dyn = gjToolbox.Dynamics(nativeJ2Source(), Binding = "native", ...
%             FiniteDifferenceFallback = false);
%         dyn = dyn.prepare(struct());
%         a = dyn.accel(0, [6878e3; 0; 0], [0; 7613; 0]);
%     end
%
%   See also GJTOOLBOX.NATIVESTEPPER, GJTOOLBOX.DYNAMICSSOURCE, TNATIVE.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-14 23:10 UTC by Claude (Anthropic).

    properties (SetAccess = protected)
        StateSize = 3
        ParameterRule = "none"
    end

    properties (SetAccess = private)
        Vectorized = true
        ServedUntil = Inf
        % Publish the fixture's NativeGradient too (D-238): its analytic
        % partials, csrc/gj_model.h's gj_model_j2_gradient.
        WithGradient (1, 1) logical = false
    end

    methods
        function obj = nativeJ2Source(opt)
            arguments
                opt.ServedUntil (1, 1) double {mustBeNonNan} = Inf
                opt.Gradient (1, 1) logical = false
            end
            obj.ServedUntil = opt.ServedUntil;
            obj.WithGradient = opt.Gradient;
        end

        function obj = prepare(obj, context)                      %#ok<INUSD>
            % THE ENTRY IS BUILT HERE AND NOWHERE EARLIER, because the
            % contract says a pointer means something only in the process
            % that made it, and a constructor's value copy is what parfor
            % ships (decision D-111, D-140).
            if isfinite(obj.ServedUntil)
                obj.NativeEntry = gjToolbox.nativeStepper("model", ...
                    obj.ServedUntil);
            else
                obj.NativeEntry = gjToolbox.nativeStepper("model");
            end
            if obj.WithGradient
                obj.NativeGradient = gjToolbox.nativeStepper("modelGradient");
            end
            obj.ParameterSpec = gjToolbox.DynamicsSource.emptySpec();
            obj.IsPrepared = true;
        end

        function A = accel(obj, t, R, V)
            obj.requirePrepared();
            A = gjToolbox.nativeStepper("accel", obj.NativeEntry, t, R, V);
        end

        function tf = hasGradient(obj)
            % With Gradient = true the fixture has the C model's analytic
            % partials, so a MATLAB-stepped variational run compares
            % against the native one on the same gradient (D-238).
            tf = obj.WithGradient;
        end

        function tf = declaresNativeGradient(obj)
            tf = obj.WithGradient;
        end

        function [Gr, Gv, Gp] = gradient(obj, t, r, v)
            obj.requirePrepared();
            if ~obj.WithGradient
                [Gr, Gv, Gp] = gradient@gjToolbox.DynamicsSource(obj, t, r, v);
                return
            end
            [Gr, Gv, Gp] = gjToolbox.nativeStepper("gradient", ...
                obj.NativeGradient, t, r, v);
        end

        function obj = release(obj)
            % The fixture's memory is static in the MEX and there is nothing
            % to free; emptying the property is what a real model does after
            % freeing, and what makes a native Dynamics rebind to a refusal.
            obj.NativeEntry = [];
            obj.IsPrepared = false;
        end
    end
end
