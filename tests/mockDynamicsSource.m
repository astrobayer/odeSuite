classdef mockDynamicsSource < gjToolbox.DynamicsSource
%MOCKDYNAMICSSOURCE A configurable DynamicsSource that RECORDS what happened.
%   The instrument behind every lifecycle and contract test in tGjDynamics,
%   and the reason those tests assert against OBSERVED behaviour rather than
%   against a reading of the interface. It counts prepare, accel and release
%   calls, records every time it was evaluated at, and can be told to refuse
%   a stencil span or to declare a span-dependent parameter count.
%
%   IT IS A HANDLE FOR THE RECORDING ONLY. The interface requires value
%   semantics (rule 5), so the source itself is a value class and the
%   recorder is a separate handle object it carries. That way a test can
%   read what happened without the source ever having handle semantics of
%   its own - which is the exact thing rule 5 forbids and which
%   tParforSafety checks for.
%
%   It is not discovered as a test class: the runner keeps tests/t*.m, and
%   this file does not start with a t.
%
%   SYNTAX
%     src = mockDynamicsSource()
%     src = mockDynamicsSource(Accel = @(t, R, V) -R)
%     src = mockDynamicsSource(ParametersPerBucket = 3, BucketSeconds = 900)
%     src = mockDynamicsSource(AvailableFrom = 0)
%     src = mockDynamicsSource(Gp = @(t, r, v) eye(3, 5))
%     src = mockDynamicsSource(EnforceSpan = true)
%
%   PROPERTIES
%     StateSize      double  [1 x 1]  n, default 3.
%     ParameterRule  string  [1 x 1]  A readable description of the rule.
%     Log            handle  [1 x 1]  The recorder. Fields Prepares, Accels,
%                                     Releases, Times, Columns.
%     AvailableFrom  double  [1 x 1]  The earliest time this source can
%                                     serve. -Inf by default.
%     EnforceSpan    logical [1 x 1]  Refuse, in accel(), any t outside the
%                                     StencilSpan the source was prepared
%                                     for - the integrator's side of the
%                                     contract, checked where a real
%                                     tabulating model would fail (D-159).
%                                     False by default.
%
%   METHODS
%     mockDynamicsSource  Constructor.
%     prepare       Materialise the spec against the run's span.
%     accel         Record and evaluate.
%     hasGradient   Configurable, and deliberately allowed to LIE.
%     gradient      The configured gradient.
%     release       Record the teardown.
%
%   ERRORS
%     gjToolbox:dynamics:spanUnavailable  The context's StencilSpan starts
%                                         before AvailableFrom; or, with
%                                         EnforceSpan, accel() was asked for
%                                         a t outside that span.
%
%   ALGORITHM
%     None. This is a fixture.
%
%   EXAMPLE
%     src = mockDynamicsSource();
%     src = src.prepare(struct('Span', [0 86400], 'StencilSpan', [0 86400]));
%     src.Log.Accels
%
%   See also GJTOOLBOX.DYNAMICSSOURCE, TGJDYNAMICS.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-10 15:30 UTC by Claude Opus 5 (Anthropic).

    properties (SetAccess = protected)
        StateSize = 3
        ParameterRule = "none"
    end

    properties (SetAccess = private)
        Log
        AvailableFrom = -Inf
        AccelFcn
        GradientFcn = []
        GpFcn = []
        ClaimsGradient (1, 1) logical = false
        ParametersPerBucket = 0
        BucketSeconds = 900
        EnforceSpan (1, 1) logical = false
        Served (1, 2) double = [-Inf Inf]
    end

    methods
        function obj = mockDynamicsSource(opt)
            arguments
                opt.StateSize (1, 1) double = 3
                opt.Accel = []
                opt.Gradient = []
                opt.Gp = []
                opt.ClaimsGradient = []
                opt.AvailableFrom (1, 1) double = -Inf
                opt.ParametersPerBucket (1, 1) double = 0
                opt.BucketSeconds (1, 1) double = 900
                opt.Breakpoints (1, :) double = []
                opt.BreakpointKinds (1, :) string = strings(1, 0)
                opt.NativeEntry = []
                opt.EnforceSpan (1, 1) logical = false
            end
            obj.EnforceSpan = opt.EnforceSpan;
            obj.StateSize = opt.StateSize;
            obj.AccelFcn = opt.Accel;
            if isempty(obj.AccelFcn)
                obj.AccelFcn = @(t, R, V) -R;
            end
            obj.GradientFcn = opt.Gradient;
            obj.GpFcn = opt.Gp;
            obj.ClaimsGradient = ~isempty(opt.Gradient);
            if ~isempty(opt.ClaimsGradient)
                obj.ClaimsGradient = opt.ClaimsGradient;
            end
            obj.AvailableFrom = opt.AvailableFrom;
            obj.ParametersPerBucket = opt.ParametersPerBucket;
            obj.BucketSeconds = opt.BucketSeconds;
            obj.Breakpoints = opt.Breakpoints;
            obj.BreakpointKinds = opt.BreakpointKinds;
            obj.NativeEntry = opt.NativeEntry;
            if obj.ParametersPerBucket > 0
                obj.ParameterRule = sprintf("%d per %g s bucket", ...
                    obj.ParametersPerBucket, obj.BucketSeconds);
            end
            obj.Log = mockDynamicsLog();
        end

        function obj = prepare(obj, context)
            if isfield(context, 'StencilSpan') && ...
                    min(context.StencilSpan) < obj.AvailableFrom
                error('gjToolbox:dynamics:spanUnavailable', ...
                    ['This source has data from t = %g and the stencil ' ...
                     'span starts at %g. A centred startup evaluates ' ...
                     'before the arc begins; use Startup = "onesided".'], ...
                    obj.AvailableFrom, min(context.StencilSpan));
            end
            obj.Log.Prepares = obj.Log.Prepares + 1;
            obj.ParameterSpec = obj.buildSpec(context);
            if isfield(context, 'StencilSpan')
                obj.Served = sort(context.StencilSpan);
            end
            obj.IsPrepared = true;
        end

        function A = accel(obj, t, R, V)
            obj.requirePrepared();
            % THE STENCIL SPAN IS A PROMISE ABOUT t, and a model that
            % tabulates over it fails exactly here when the promise is broken.
            % The slack is the roundoff of a node time, not a margin.
            slack = 4 * eps * max(abs(obj.Served));
            if obj.EnforceSpan && (t < obj.Served(1) - slack || ...
                    t > obj.Served(2) + slack)
                error('gjToolbox:dynamics:spanUnavailable', ...
                    ['accel() was called at t = %.17g, outside the stencil ' ...
                     'span [%.17g %.17g] this source was prepared for.'], ...
                    t, obj.Served(1), obj.Served(2));
            end
            obj.Log.Accels = obj.Log.Accels + 1;
            obj.Log.Times(end + 1) = t;
            obj.Log.Columns(end + 1) = size(R, 2);
            % RECORDED, NOT REFUSED. A mock that threw on a non-finite
            % argument would turn a contract violation into a stack trace
            % from inside the fixture, which reads like a broken test rather
            % than a broken caller. The count is what the test asserts on.
            if ~all(isfinite(t)) || ~all(isfinite(R), 'all') || ...
                    ~all(isfinite(V), 'all')
                obj.Log.NonFinite = obj.Log.NonFinite + 1;
            end
            A = obj.AccelFcn(t, R, V);
        end

        function tf = hasGradient(obj)
            tf = obj.ClaimsGradient;
        end

        function [Gr, Gv, Gp] = gradient(obj, t, r, v)
            if isempty(obj.GradientFcn)
                % A DISHONEST hasGradient() looks exactly like this, which
                % is the point: the adapter's eager validation is what turns
                % it into a failure instead of a wrong answer.
                Gr = zeros(numel(r));
                Gv = zeros(numel(r));
                Gp = zeros(numel(r), 0);
                return
            end
            [Gr, Gv] = obj.GradientFcn(t, r, v);
            if isempty(obj.GpFcn)
                Gp = zeros(numel(r), 0);
            else
                Gp = obj.GpFcn(t, r, v);
            end
        end

        function obj = release(obj)
            obj.Log.Releases = obj.Log.Releases + 1;
            obj.IsPrepared = false;
        end
    end

    methods (Access = private)
        function spec = buildSpec(obj, context)
            %BUILDSPEC The span-dependent parameter count, materialised.
            if obj.ParametersPerBucket == 0
                spec = gjToolbox.DynamicsSource.emptySpec();
                return
            end
            span = context.Span;
            buckets = ceil(abs(span(2) - span(1)) / obj.BucketSeconds);
            p = buckets * obj.ParametersPerBucket;
            from = zeros(1, p);
            to = zeros(1, p);
            for b = 1:buckets
                idx = (b - 1) * obj.ParametersPerBucket + ...
                    (1:obj.ParametersPerBucket);
                from(idx) = span(1) + (b - 1) * obj.BucketSeconds;
                to(idx) = span(1) + b * obj.BucketSeconds;
            end
            spec = struct('Count', p, 'ActiveFrom', from, 'ActiveTo', to, ...
                'Id', sprintf("mock:%d:%g", p, obj.BucketSeconds));
        end
    end
end
