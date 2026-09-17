classdef bucketDynamicsSource < gjToolbox.DynamicsSource
%BUCKETDYNAMICSSOURCE Two-body motion plus three empirical accelerations per bucket.
%   The fixture behind L3.3's time-windowed sensitivity tests (decision
%   D-187). Parameters 3b-2, 3b-1 and 3b are the three components of bucket
%   b's empirical acceleration, active over [t0 + (b-1)*Seconds,
%   t0 + b*Seconds] with t0 the start of the span it is prepared for. Their
%   partial Gp is the identity in the bucket holding t and zero in every
%   other, so a correct scheme forces each parameter in its own bucket and
%   nowhere else, and a scheme that forces the wrong one is visible in the
%   answer.
%
%   THE ACCELERATION VALUES ARE ZERO, so the trajectory is two-body motion
%   and does not depend on what is declared. Every interior bucket edge is a
%   declared "restart" breakpoint, as a bucketed model declares its own.
%
%   ONLY = b DECLARES BUCKET b ALONE: three parameters, one window, no
%   column reused. That run is the reference the windowed scheme is compared
%   against - the same forcing rule, carried rather than reconstructed.
%
%   It is not discovered as a test class: the runner keeps tests/t*.m, and
%   this file does not start with a t.
%
%   SYNTAX
%     src = bucketDynamicsSource()
%     src = bucketDynamicsSource(Buckets = 4, Seconds = 900)
%     src = bucketDynamicsSource(Only = 2)
%
%   PROPERTIES
%     StateSize      double  [1 x 1]  3.
%     ParameterRule  string  [1 x 1]  "3 per bucket", readable.
%     Mu             double  [1 x 1]  m^3/s^2, the central body.
%     Buckets        double  [1 x 1]  How many buckets the span is cut into.
%     Seconds        double  [1 x 1]  s, the length of one bucket.
%     Only           double  [1 x 1]  0 for every bucket, or the one bucket
%                                     declared.
%
%   METHODS
%     bucketDynamicsSource  Constructor. INPUTS name-value Buckets, Seconds,
%                   Only, Mu. OUTPUT src.
%     prepare       Declare the windows and the breakpoints against the
%                   span. INPUT context struct [1x1] with .Span. OUTPUT src.
%     accel         Two-body acceleration, m/s^2. INPUTS t, R double [n x m],
%                   V double [n x m]. OUTPUT A double [n x m].
%     hasGradient   INPUTS none. OUTPUT tf logical [1x1], true.
%     gradient      Analytic Gr, zero Gv, and the bucketed Gp. INPUTS t, r,
%                   v double [n x 1]. OUTPUTS Gr, Gv double [n x n]; Gp
%                   double [n x p].
%
%   ERRORS
%     (none) This fixture raises no errors of its own.
%
%   ALGORITHM
%     None. This is a fixture.
%
%   EXAMPLE
%     src = bucketDynamicsSource(Buckets = 4, Seconds = 900);
%     dyn = gjToolbox.Dynamics(src, ValidateGradient = false);
%
%   See also GJTOOLBOX.DYNAMICSSOURCE, MOCKDYNAMICSSOURCE, TVARIATIONAL.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-15 21:00 UTC by Claude (Anthropic).

    properties (SetAccess = protected)
        StateSize = 3
        % DERIVED FROM PerBucket, never a literal. This string is read back
        % as the source's own description of what it declares, so writing
        % "3 per bucket" beside a PerBucket that is 6 would be a statement
        % the object contradicts (rule R3).
        ParameterRule = "3 per bucket"
    end

    properties (SetAccess = private)
        Mu = 3.986004418e14
        Buckets = 4
        Seconds = 900
        Only = 0
        Start = 0
        PerBucket = 3
    end

    methods
        function obj = bucketDynamicsSource(opt)
            arguments
                opt.Buckets (1, 1) double = 4
                opt.Seconds (1, 1) double = 900
                opt.Only (1, 1) double = 0
                opt.Mu (1, 1) double = 3.986004418e14
                % HOW MANY PARAMETERS EACH BUCKET DECLARES, and so how many
                % columns are carried at once, since a bucket's parameters
                % are active only inside its own window. THREE IS THE
                % DEFAULT, so every existing caller is unchanged; L9.3's
                % shape contract asks for m = 13, which is one nominal
                % column, six for the state transition matrix, and six of
                % these.
                opt.PerBucket (1, 1) double {mustBePositive, ...
                    mustBeInteger} = 3
            end
            obj.Buckets = opt.Buckets;
            obj.Seconds = opt.Seconds;
            obj.Only = opt.Only;
            obj.Mu = opt.Mu;
            obj.PerBucket = opt.PerBucket;
            obj.ParameterRule = sprintf("%d per bucket", opt.PerBucket);
        end

        function obj = prepare(obj, context)
            obj.Start = context.Span(1);
            edges = obj.Start + obj.Seconds * (0:obj.Buckets);
            if obj.Only == 0
                declared = 1:obj.Buckets;
            else
                declared = obj.Only;
            end
            bucket = repelem(declared, obj.PerBucket);
            obj.ParameterSpec = struct('Count', numel(bucket), ...
                'ActiveFrom', edges(bucket), 'ActiveTo', edges(bucket + 1), ...
                'Id', sprintf("bucket:%d:%g:%d:%d", obj.Buckets, ...
                obj.Seconds, obj.Only, obj.PerBucket));
            obj.Breakpoints = edges(2:end - 1);
            obj.BreakpointKinds = repmat("restart", 1, obj.Buckets - 1);
            obj.IsPrepared = true;
        end

        function A = accel(obj, ~, R, ~)
            A = -obj.Mu .* R ./ vecnorm(R) .^ 3;
        end

        function tf = hasGradient(~)
            tf = true;
        end

        function [Gr, Gv, Gp] = gradient(obj, t, r, ~)
            nr = norm(r);
            Gr = obj.Mu * (3 * (r * r.') / nr ^ 5 - eye(3) / nr ^ 3);
            Gv = zeros(3);
            % THE BUCKET HOLDING t, with a bucket's edge belonging to the
            % bucket it opens: the one convention a source can have when it
            % is told only t.
            here = min(floor((t - obj.Start) / obj.Seconds), obj.Buckets - 1) + 1;
            % WIDTH COMES FROM PerBucket, and eye(3, PerBucket) is exactly
            % eye(3) at the default of three - so the shipped behaviour of
            % every existing caller is unchanged to the bit, and a wider
            % bucket simply carries more columns. Gp is FULL WIDTH over every
            % declared parameter whatever the run carries, which is the
            % contract VariationalSource checks.
            p = obj.PerBucket;
            if obj.Only == 0
                Gp = zeros(3, p * obj.Buckets);
                Gp(:, p * (here - 1) + (1:p)) = eye(3, p);
            else
                Gp = zeros(3, p);
                if here == obj.Only
                    Gp = eye(3, p);
                end
            end
        end
    end
end
