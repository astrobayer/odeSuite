classdef hatDynamicsSource < gjToolbox.DynamicsSource
%HATDYNAMICSSOURCE Two-body motion plus piecewise-linear empirical accelerations.
%   The fixture behind the "kink" breakpoint (decision D-334). Knots lie at
%   t0 + (0:Knots-1)*Seconds; parameters 3q-2, 3q-1 and 3q are the three
%   components of the acceleration at knot q. A parameter's partial is its
%   hat: 1 at its knot, falling linearly to 0 at the two neighbours, which
%   bound its window. So neither the force nor any sensitivity's forcing
%   jumps at a knot; their slopes do.
%
%   KIND names what every interior knot is declared as, so that one physical
%   model can be run with its table carried ("kink") and rebuilt ("restart").
%
%   ONLY = q DECLARES THE HAT OF KNOT q ALONE: no column is reused. That run
%   is what a column shared by several hats is compared against.
%
%   It is not discovered as a test class: the runner keeps tests/t*.m, and
%   this file does not start with a t.
%
%   SYNTAX
%     src = hatDynamicsSource()
%     src = hatDynamicsSource(Knots = 5, Seconds = 900, Amplitude = 1e-6)
%     src = hatDynamicsSource(Kind = "restart", Only = 2)
%
%   PROPERTIES
%     StateSize      double  [1 x 1]  3.
%     ParameterRule  string  [1 x 1]  "3 per knot".
%     Mu             double  [1 x 1]  m^3/s^2, the central body.
%     Knots          double  [1 x 1]  How many knots, the arc's ends included.
%     Seconds        double  [1 x 1]  s, the knots' spacing.
%     Amplitude      double  [1 x 1]  m/s^2: knot q has Amplitude * (-1)^q
%                                     on every axis.
%     Kind           string  [1 x 1]  The interior knots' BreakpointKinds.
%     Only           double  [1 x 1]  0 for every hat, or the one declared.
%     Jump           double  [1 x 1]  m/s^2 that kinkChange reports at the
%                                     knot itself; not 0 is a false claim.
%
%   METHODS
%     hatDynamicsSource  Constructor. INPUTS name-value Knots, Seconds,
%                   Amplitude, Kind, Only, Jump. OUTPUT src.
%     prepare       Declare the windows and the knots against the span.
%                   INPUT context struct [1x1] with .Span. OUTPUT src.
%     accel         Two-body plus the interpolated acceleration, m/s^2.
%                   INPUTS t, R double [n x m], V double [n x m]. OUTPUT A
%                   double [n x m].
%     hasGradient   INPUTS none. OUTPUT tf logical [1x1], true.
%     gradient      Analytic Gr, zero Gv, and the hats as Gp. INPUTS t, r,
%                   v double [n x 1]. OUTPUTS Gr, Gv double [n x n]; Gp
%                   double [n x p].
%
%     declaresKinkChange  INPUTS none. OUTPUT tf logical [1x1], true.
%     kinkChange    The hats' formulas after an interior knot minus those
%                   before it. INPUTS t, tKink double [1x1]; the state is not
%                   read. OUTPUTS dA double [n x 1], dGp double [n x p].
%
%   ERRORS
%     (none) This fixture raises no errors of its own.
%
%   ALGORITHM
%     None. This is a fixture.
%
%   EXAMPLE
%     src = hatDynamicsSource(Knots = 5, Seconds = 900);
%     dyn = gjToolbox.Dynamics(src, ValidateGradient = false);
%
%   See also GJTOOLBOX.DYNAMICSSOURCE, BUCKETDYNAMICSSOURCE, TVARIATIONAL.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-12-31 01:55 UTC by Claude Opus 5.6 (Anthropic).

    properties (SetAccess = protected)
        StateSize = 3
        ParameterRule = "3 per knot"
    end

    properties (SetAccess = private)
        Mu = 3.986004418e14
        Knots = 5
        Seconds = 900
        Amplitude = 0
        Kind = "kink"
        Only = 0
        Jump = 0
        Start = 0
    end

    methods
        function obj = hatDynamicsSource(opt)
            arguments
                opt.Knots (1, 1) double = 5
                opt.Seconds (1, 1) double = 900
                opt.Amplitude (1, 1) double = 0
                opt.Kind (1, 1) string = "kink"
                opt.Only (1, 1) double = 0
                opt.Jump (1, 1) double = 0
            end
            obj.Knots = opt.Knots;
            obj.Seconds = opt.Seconds;
            obj.Amplitude = opt.Amplitude;
            obj.Kind = opt.Kind;
            obj.Only = opt.Only;
            obj.Jump = opt.Jump;
        end

        function obj = prepare(obj, context)
            obj.Start = min(context.Span);                 % a backward arc too
            at = obj.Start + obj.Seconds * (0:obj.Knots - 1);
            q = repelem(obj.declared(), 3);
            obj.ParameterSpec = struct('Count', numel(q), ...
                'ActiveFrom', at(max(q - 1, 1)), ...
                'ActiveTo', at(min(q + 1, obj.Knots)), ...
                'Id', sprintf("hat:%d:%g:%d", obj.Knots, obj.Seconds, obj.Only));
            obj.Breakpoints = at(2:end - 1);
            obj.BreakpointKinds = repmat(obj.Kind, 1, obj.Knots - 2);
            obj.IsPrepared = true;
        end

        function A = accel(obj, t, R, ~)
            w = obj.hats(t);
            A = -obj.Mu .* R ./ vecnorm(R) .^ 3 + ...
                obj.Amplitude * sum(w .* (-1) .^ (1:obj.Knots));
        end

        function tf = hasGradient(~)
            tf = true;
        end

        function [Gr, Gv, Gp] = gradient(obj, t, r, ~)
            nr = norm(r);
            Gr = obj.Mu * (3 * (r * r.') / nr ^ 5 - eye(3) / nr ^ 3);
            Gv = zeros(3);
            w = obj.hats(t);
            Gp = kron(w(obj.declared()), eye(3));
        end
    end

    methods
        function tf = declaresKinkChange(~)
            tf = true;
        end

        function [dA, dGp] = kinkChange(obj, t, ~, ~, tKink)
            % The hats of the segments either side of the knot, both
            % continued to t: only the three about the knot change.
            k = round((tKink - obj.Start) / obj.Seconds) + 1;
            x = (t - tKink) / obj.Seconds;
            dw = zeros(1, obj.Knots);
            dw(k - 1:k + 1) = [x, -2 * x, x];
            dA = obj.Jump + ...
                obj.Amplitude * sum(dw .* (-1) .^ (1:obj.Knots)) * ones(3, 1);
            dGp = kron(dw(obj.declared()), eye(3));
        end
    end

    methods (Access = private)
        function q = declared(obj)
            if obj.Only == 0
                q = 1:obj.Knots;
            else
                q = obj.Only;
            end
        end

        function w = hats(obj, t)
            x = (t - obj.Start) / obj.Seconds + 1;
            w = max(0, 1 - abs(x - (1:obj.Knots)));
        end
    end
end
