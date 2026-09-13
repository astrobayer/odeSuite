classdef OscillatorSource < gjToolbox.DynamicsSource
%OSCILLATORSOURCE Test double: a conforming source with plantable defects.
%   a = -diag(omega.^2) r + C r + sum_j p_j e_c(j), a coupled oscillator
%   with a non-symmetric coupling C (so a transposed Gr is detectable) and
%   optional bucketed empirical parameters (3 per BucketSeconds, values 0).
%   Every defect the conformance harness must catch can be planted through
%   an option, so tGjDynamics proves each check fires. Not shipped.
%
%   SYNTAX
%     s = gjTestSupport.OscillatorSource(Name = Value)
%
%   OPTIONS
%     Omega          (1,3) double   default [1e-3 2e-3 3e-3]
%     Coupling       (1,1) double   c in C = [0 c 0; 0 0 0; 0 0 0], 1e-7
%     Gradient       string  "analytic" | "none" | "zeros" | "sign" |
%                            "transpose" | "allColumns"
%     BucketSeconds  double  [] for no parameters, else 3 per bucket
%     Breakpoints    (1,:) double, BreakpointKinds (1,:) string
%     ValidUntil     double  [] or the last offset data exist for
%     Cursor         logical plant a forward-only cursor (handle counter)
%     HandleProperty logical plant a handle in a public property
%     RestartAt      double  [] or the offset from which needsRestart is true
%     RefuseOffNode  logical error offNodeUnsupported when the context says
%                            off-node evaluations can occur
%
%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-09-14 09:30 UTC by Claude Fable 5.1 (Anthropic).

    properties (SetAccess = protected)
        StateSize = 3
        ParameterRule = "none"
        Omega (1, 3) double = [1e-3 2e-3 3e-3]
        Coupling (1, 1) double = 1e-7
        GradientMode (1, 1) string = "analytic"
        BucketSeconds = []
        BucketOffset (1, 1) double = 0
        BucketCount = []
        ValidUntil = []
        RestartAt = []
        RefuseOffNode (1, 1) logical = false
        CursorFcn = []          % a closure over a handle counter (the defect)
        PlantedHandle = []      % a gjToolbox.Budget when HandleProperty is on
    end

    methods
        function obj = OscillatorSource(options)
            arguments
                options.Omega (1, 3) double = [1e-3 2e-3 3e-3]
                options.Coupling (1, 1) double = 1e-7
                options.Gradient (1, 1) string = "analytic"
                options.BucketSeconds = []
                options.BucketOffset (1, 1) double = 0
                options.BucketCount = []
                options.Breakpoints (1, :) double = zeros(1, 0)
                options.BreakpointKinds (1, :) string = strings(1, 0)
                options.ValidUntil = []
                options.Cursor (1, 1) logical = false
                options.HandleProperty (1, 1) logical = false
                options.RestartAt = []
                options.RefuseOffNode (1, 1) logical = false
            end
            obj.Omega = options.Omega;
            obj.Coupling = options.Coupling;
            obj.GradientMode = options.Gradient;
            obj.BucketSeconds = options.BucketSeconds;
            obj.BucketOffset = options.BucketOffset;
            obj.BucketCount = options.BucketCount;
            if ~isempty(obj.BucketSeconds)
                obj.ParameterRule = struct('perBucket', 3, ...
                    'bucketSeconds', obj.BucketSeconds);
            end
            obj.Breakpoints = options.Breakpoints;
            obj.BreakpointKinds = options.BreakpointKinds;
            obj.ValidUntil = options.ValidUntil;
            obj.RestartAt = options.RestartAt;
            obj.RefuseOffNode = options.RefuseOffNode;
            if options.Cursor
                counter = containers.Map('KeyType', 'char', 'ValueType', 'double');
                counter('n') = 0;
                obj.CursorFcn = @() iTick(counter);
            end
            if options.HandleProperty
                obj.PlantedHandle = gjToolbox.Budget();
            end
        end

        function obj = prepare(obj, context)
            if ~isempty(obj.ValidUntil) && max(context.StencilSpan) > obj.ValidUntil
                error('gjToolbox:dynamics:spanUnavailable', ...
                    ['Data end at %g s; the stencil span reaches %g s. Use ' ...
                     'Startup = "onesided" or a shorter arc.'], ...
                    obj.ValidUntil, max(context.StencilSpan));
            end
            if obj.RefuseOffNode && context.OffNodeEvaluations
                error('gjToolbox:dynamics:offNodeUnsupported', ...
                    'This source tabulates at nodes only.');
            end
            if isempty(obj.BucketSeconds)
                obj.ParameterSpec = gjToolbox.DynamicsSource.parameterSpec( ...
                    zeros(1, 0), zeros(1, 0), "none");
            else
                span = context.Span;
                covered = abs(span(2) - span(1)) - obj.BucketOffset;
                nb = ceil(covered / obj.BucketSeconds);
                if ~isempty(obj.BucketCount)
                    nb = min(nb, obj.BucketCount);
                end
                from = repelem((0:nb - 1) * obj.BucketSeconds, 3) + min(span) ...
                    + obj.BucketOffset;
                to = from + obj.BucketSeconds;
                meta = struct('names', "emp" + string(1:3 * nb), 'units', "m/s^2");
                obj.ParameterSpec = gjToolbox.DynamicsSource.parameterSpec(from, to, ...
                    "oscillator-buckets-" + nb, meta);
            end
            obj.IsPrepared = true;
        end

        function A = accel(obj, t, R, ~)
            C = [0 obj.Coupling 0; 0 0 0; 0 0 0];
            A = -(obj.Omega.^2).' .* R + C * R;
            if ~isempty(obj.CursorFcn)
                A = A * (1 + 1e-9 * obj.CursorFcn());   % changes with every call
            end
            if t < 0                                    % keep t used (no warning)
                A = A + 0;
            end
        end

        function tf = hasGradient(obj)
            tf = obj.GradientMode ~= "none";
        end

        function [Gr, Gv, Gp] = gradient(obj, t, r, ~)
            n = numel(r);
            C = [0 obj.Coupling 0; 0 0 0; 0 0 0];
            Gr = -diag(obj.Omega.^2) + C;
            Gv = zeros(n);
            switch obj.GradientMode
                case "none"
                    error('gjToolbox:dynamics:noGradient', 'no gradient');
                case "zeros"
                    Gr = zeros(n);
                case "sign"
                    Gr = -Gr;
                case "transpose"
                    Gr = Gr.';
            end
            spec = obj.ParameterSpec;
            active = gjToolbox.DynamicsSource.activeAt(spec, t);
            if obj.GradientMode == "allColumns"
                active = true(1, spec.Count);
            end
            idx = find(active);
            Gp = zeros(n, numel(idx));
            for j = 1:numel(idx)
                Gp(mod(idx(j) - 1, 3) + 1, j) = 1;      % unit direction of component
            end
        end

        function tf = needsRestart(obj, t, ~, ~)
            tf = ~isempty(obj.RestartAt) && t >= obj.RestartAt;
        end
    end
end

function k = iTick(counter)
%ITICK Advance the planted cursor.
k = counter('n') + 1;
counter('n') = k;
end
