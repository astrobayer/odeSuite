classdef EnckeSource < gjToolbox.DynamicsSource
%ENCKESOURCE The Encke formulation behind gjToolbox.modelEncke.
%   Integrates the DEVIATION d = r - r_ref from an osculating reference
%   conic propagated analytically, instead of r itself (handover L3.4).
%   With rho = r_ref = r - d and |rho|^2 = |r|^2 (1 + q),
%     q = d . (d - 2 r) / |r|^2,
%     mu (r/|r|^3 - rho/|rho|^3) = mu/|rho|^3 (d + f(q) r),
%     f(q) = (1+q)^(3/2) - 1 = q (3 + 3q + q^2) / (1 + (1+q)^(3/2)),
%   so  d'' = [a_total(r) + mu r/|r|^3] - mu/|rho|^3 (d + f(q) r).
%   The second form of f(q) is the well-conditioned one (Battin 1999,
%   section 10.2): it avoids the catastrophic cancellation in
%   mu (r/|r|^3 - rho/|rho|^3) and in (1+q)^(3/2) - 1 for small q. The
%   first bracket is the perturbing acceleration, taken from the wrapped
%   dynamics as the total minus the two-body part. Every column of the
%   state is a deviation from the SAME reference, so column 1 is the
%   trajectory and further columns are variational or ensemble members near
%   it. The gradient of the Encke system with respect to d is the total
%   gradient at r (r_ref does not depend on d).
%
%   RECTIFICATION. When |d|/|r_ref| exceeds Threshold the reference must be
%   re-osculated; that is a DISCONTINUITY in the integrated variable, so
%   needsRestart reports it (D-37 I6) and the driver calls rectify, which
%   moves the reference to the current total state and zeroes column 1's
%   deviation; the difference table restarts there (coreReseed "restart").
%
%   SYNTAX
%     src = gjToolbox.EnckeSource(inner, mu, Threshold = 1e-3)
%     src = src.osculate(t, r, v)
%     [src, D, Dd] = src.rectify(t, D, Dd)
%     [R, V] = src.total(t, D, Dd)
%     f = gjToolbox.EnckeSource.fq(q)
%
%   PROPERTIES
%     Inner       gjToolbox.Dynamics [1 x 1]  The wrapped total dynamics.
%     Mu          double  [1 x 1]  GM of the reference conic, m^3/s^2.
%     Threshold   double  [1 x 1]  |d|/|r_ref| that triggers rectification.
%     RefEpoch    double  [1 x 1]  Offset s of the osculation.
%     RefR, RefV  double  [3 x 1]  The osculating state; [] until osculate.
%     StateSize   double  [1 x 1]  3.
%     ParameterRule                The inner source's.
%
%   METHODS
%     EnckeSource   INPUTS inner gjToolbox.Dynamics, mu > 0. OPTIONS
%                   Threshold (1e-3).
%     prepare       Prepares Inner, copies its spec and breakpoints.
%     osculate      INPUTS t, r, v: set the reference conic. OUTPUT the copy.
%     accel         INPUTS t, D, Dd [3 x m] deviations. OUTPUT d'' [3 x m].
%     gradient      INPUTS t, d, dd [3 x 1]. OUTPUTS the inner gradient at
%                   the total state.
%     hasGradient   The inner's.
%     needsRestart  INPUTS t, D, Dd. OUTPUT |D(:,1)| / |r_ref(t)| > Threshold.
%     rectify       INPUTS t, D, Dd. OUTPUTS the re-osculated copy and the
%                   columns with D(:,1) = Dd(:,1) = 0.
%     total         INPUTS t, D, Dd. OUTPUTS R, V [3 x m] = reference +
%                   deviation (every column).
%     reference     INPUT t. OUTPUTS r_ref, v_ref [3 x 1].
%     fq            (Static) INPUT q double [any]. OUTPUT f(q) = (1+q)^(3/2)
%                   - 1, exact to roundoff for q down to eps (no
%                   cancellation).
%
%   ERRORS
%     gjToolbox:encke:noReference   accel, needsRestart, rectify or total
%                                   before osculate.
%     gjToolbox:encke:notPrepared   accel before prepare.
%
%   ALGORITHM
%     Reference by gjToolbox.ReferenceProblem.kepler (universal variables)
%     per call; q and f(q) per column; the perturbation as a_total + mu
%     R/|R|^3 (its two-body part cancels at the 1e-15 |a| level, the same
%     roundoff Cowell carries; the gain of the formulation is in the
%     truncation error, which scales with |d|).
%
%   EXAMPLE
%     See gjToolbox.modelEncke.
%
%   REFERENCES
%     Battin, R. H. (1999). An Introduction to the Mathematics and Methods
%     of Astrodynamics, revised ed., AIAA, section 10.2.
%
%   See also GJTOOLBOX.MODELENCKE, GJTOOLBOX.REFERENCEPROBLEM.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-09-14 11:30 UTC by Claude Fable 5.1 (Anthropic).

    properties (SetAccess = protected)
        StateSize = 3
        ParameterRule = "none"
        Inner
        Mu (1, 1) double = 1
        Threshold (1, 1) double = 1e-3
        RefEpoch (1, 1) double = 0
        RefR = []
        RefV = []
    end

    methods
        function obj = EnckeSource(inner, mu, options)
            %ENCKESOURCE Wrap a total dynamics.
            arguments
                inner (1, 1) gjToolbox.Dynamics
                mu (1, 1) double {mustBePositive}
                options.Threshold (1, 1) double {mustBePositive} = 1e-3
            end
            obj.Inner = inner;
            obj.Mu = mu;
            obj.Threshold = options.Threshold;
            obj.ParameterRule = inner.Source.ParameterRule;
        end

        function obj = prepare(obj, context)
            %PREPARE Prepare the inner adapter and take over its spec.
            obj.Inner.prepare(context);
            obj.ParameterSpec = obj.Inner.ParameterSpec;
            obj.Breakpoints = obj.Inner.Breakpoints;
            obj.BreakpointKinds = obj.Inner.BreakpointKinds;
            obj.IsPrepared = true;
        end

        function obj = osculate(obj, t, r, v)
            %OSCULATE Set the reference conic through (t, r, v).
            arguments
                obj
                t (1, 1) double
                r (3, 1) double
                v (3, 1) double
            end
            obj.RefEpoch = t;
            obj.RefR = r;
            obj.RefV = v;
        end

        function [rr, vr] = reference(obj, t)
            %REFERENCE The osculating conic at offset t.
            if isempty(obj.RefR)
                error('gjToolbox:encke:noReference', ...
                    'No reference conic: call osculate(t, r, v) first.');
            end
            [rr, vr] = gjToolbox.ReferenceProblem.kepler(obj.Mu, obj.RefR, obj.RefV, ...
                t - obj.RefEpoch);
        end

        function A = accel(obj, t, D, Dd)
            %ACCEL The Encke right-hand side, every column a deviation.
            if ~obj.IsPrepared
                error('gjToolbox:encke:notPrepared', ...
                    'accel before prepare: build through gjToolbox.modelEncke.');
            end
            [rr, vr] = obj.reference(t);
            R = rr + D;
            V = vr + Dd;
            r2 = sum(R.^2, 1);
            aTotal = obj.Inner.Bound.accel(t, R, V);
            aPert = aTotal + obj.Mu * R ./ r2.^1.5;
            % rho = r - d, rho^2 = r^2 (1 + q):  mu (r/r^3 - rho/rho^3) =
            % mu/rho^3 (d + f r) with f = (1+q)^(3/2) - 1  (see help)
            q = sum(D .* (D - 2 * R), 1) ./ r2;
            f = gjToolbox.EnckeSource.fq(q);
            A = aPert - obj.Mu / norm(rr)^3 * (D + f .* R);
        end

        function [Gr, Gv, Gp] = gradient(obj, t, d, dd)
            %GRADIENT The total gradient at the total state.
            [rr, vr] = obj.reference(t);
            [Gr, Gv, Gp] = obj.Inner.gradient(t, rr + d, vr + dd);
        end

        function tf = hasGradient(obj)
            %HASGRADIENT The inner's.
            tf = obj.Inner.HasGradient;
        end

        function tf = needsRestart(obj, t, D, ~)
            %NEEDSRESTART Rectify when the deviation grows past Threshold.
            rr = obj.reference(t);
            tf = norm(D(:, 1)) / norm(rr) > obj.Threshold;
        end

        function [obj, D, Dd] = rectify(obj, t, D, Dd)
            %RECTIFY Re-osculate at the current total state of column 1.
            [rr, vr] = obj.reference(t);
            obj = obj.osculate(t, rr + D(:, 1), vr + Dd(:, 1));
            D(:, 1) = 0;
            Dd(:, 1) = 0;
        end

        function [R, V] = total(obj, t, D, Dd)
            %TOTAL Reference plus deviation, every column.
            [rr, vr] = obj.reference(t);
            R = rr + D;
            V = vr + Dd;
        end

        function obj = release(obj)
            %RELEASE Release the inner adapter.
            obj.Inner.release();
            obj.IsPrepared = false;
        end
    end

    methods (Static)
        function f = fq(q)
            %FQ f(q) = (1 + q)^(3/2) - 1 without cancellation (Battin 10.2).
            f = q .* (3 + 3 * q + q.^2) ./ (1 + (1 + q).^1.5);
        end
    end
end
