classdef fusedStepSource < gjToolbox.DynamicsSource
%FUSEDSTEPSOURCE A fused source whose force AND gradient jump at a restart.
%   The fixture behind decision D-304: the only DynamicsSource that
%   overrides evaluate() and declares isFused() = true, so the fused path of
%   gjToolbox.Dynamics.accelAndGradient is exercised at all. The model is
%   linear and piecewise constant in time, so its exact solution and its
%   exact transition matrix are two matrix exponentials:
%
%     t <  TStep   a = -w^2 r
%     t >= TStep   a = -K2 r - C v + [F; 0; 0]
%
%   with w = 2 pi / 5400 s, K2 = 1.002 w^2, C = 1e-5 1/s and F = 1e-3
%   m/s^2, the jump DECLARED as a restart at TStep = 1800 s. Gr = -w^2 I
%   becomes -K2 I and Gv = 0 becomes -C I there, so a gradient asked on
%   the wrong side of the restart is as visible as an acceleration asked
%   on the wrong side.
%
%   FUSED, UNFUSED OR WITHOUT A GRADIENT from the same numbers: Fused =
%   false answers isFused() = false (the separate accel and gradient
%   calls), and Gradient = false answers hasGradient() = false (the
%   finite-difference fallback). evaluate() computes exactly what accel()
%   and gradient() compute, so the three agree to the bit wherever they are
%   asked at the same time.
%
%   It is not discovered as a test class: the runner keeps tests/t*.m.
%
%   SYNTAX
%     src = fusedStepSource()
%     src = fusedStepSource(Fused = false)
%     src = fusedStepSource(Gradient = false)
%     [r, v, Phi] = fusedStepSource.truth(t, r0, v0)
%
%   PROPERTIES
%     StateSize      double  [1 x 1]  n, always 3.
%     ParameterRule  string  [1 x 1]  "none".
%     FusedPath      logical [1 x 1]  What isFused() answers. Default true.
%     GradientPath   logical [1 x 1]  What hasGradient() answers. Default
%                                     true.
%     W, K2, C, F, TStep  double [1 x 1]  The model's constants, above.
%
%   METHODS
%     fusedStepSource  Constructor. Options Fused, Gradient (logical).
%     prepare          INPUT context struct [1x1], unread. OUTPUT obj.
%     accel            INPUTS t double [1x1], R, V double [3 x m]. OUTPUT
%                      A double [3 x m].
%     hasGradient      OUTPUT tf, GradientPath.
%     gradient         INPUTS t, r, v. OUTPUTS Gr, Gv [3x3], Gp [3x0].
%     evaluate         The fused form. INPUTS t, R, V, want. OUTPUTS A,
%                      Gr, Gv, Gp.
%     isFused          OUTPUT tf, FusedPath.
%     truth            (Static) The exact state and transition matrix at
%                      times T [1 x N] from r0, v0 at t = 0. OUTPUTS r, v
%                      [3 x N]; Phi [6 x 6 x N], d[r; v](t) / d[r0; v0].
%
%   ERRORS
%     None raised here. gradient() on GradientPath = false is answered by
%     the base class with gjToolbox:dynamics:noGradient.
%
%   ALGORITHM
%     None. This is a fixture. truth() uses the matrix exponential of the
%     augmented 7 x 7 system [M b; 0 0] on each side of TStep.
%
%   EXAMPLE
%     dyn = gjToolbox.Dynamics(fusedStepSource());
%     dyn.Fused
%
%   See also TGJDYNAMICS, TVARIATIONAL, NATIVESTEPSOURCE.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-12-03 20:00 UTC by Claude Opus 5.5 (Anthropic).

    properties (SetAccess = protected)
        StateSize = 3
        ParameterRule = "none"
    end

    properties (Constant)
        W = 2 * pi / 5400
        K2 = 1.002 * (2 * pi / 5400) ^ 2
        C = 1e-5
        F = 1e-3
        TStep = 1800
    end

    properties (SetAccess = private)
        FusedPath (1, 1) logical = true
        GradientPath (1, 1) logical = true
    end

    methods
        function obj = fusedStepSource(opt)
            arguments
                opt.Fused (1, 1) logical = true
                opt.Gradient (1, 1) logical = true
            end
            obj.FusedPath = opt.Fused;
            obj.GradientPath = opt.Gradient;
            obj.Breakpoints = fusedStepSource.TStep;
            obj.BreakpointKinds = "restart";
        end

        function obj = prepare(obj, context)                      %#ok<INUSD>
            obj.ParameterSpec = gjToolbox.DynamicsSource.emptySpec();
            obj.IsPrepared = true;
        end

        function A = accel(~, t, R, V)
            [k, c, f] = fusedStepSource.branch(t);
            A = -k * R - c * V + [f; 0; 0];
        end

        function tf = hasGradient(obj)
            tf = obj.GradientPath;
        end

        function [Gr, Gv, Gp] = gradient(obj, t, r, v)
            if ~obj.GradientPath
                [Gr, Gv, Gp] = gradient@gjToolbox.DynamicsSource(obj, t, r, v);
                return
            end
            [k, c] = fusedStepSource.branch(t);
            Gr = -k * eye(3);
            Gv = -c * eye(3);
            Gp = zeros(3, 0);
        end

        function [A, Gr, Gv, Gp] = evaluate(obj, t, R, V, want)
            arguments
                obj (1, 1) fusedStepSource
                t (1, 1) double
                R double
                V double
                want (1, 1) string = "all"
            end
            % ONE BRANCH DECISION for the force and its partials: what a
            % real fused model shares, and what makes the side it is asked
            % on decide all four outputs at once.
            [k, c, f] = fusedStepSource.branch(t);
            A = -k * R - c * V + [f; 0; 0];
            [Gr, Gv, Gp] = deal([]);
            if want == "accel"
                return
            end
            Gr = -k * eye(3);
            Gv = -c * eye(3);
            Gp = zeros(3, 0);
            if ~obj.GradientPath
                [Gr, Gv, Gp] = obj.gradient(t, R(:, 1), V(:, 1));
            end
        end

        function tf = isFused(obj)
            tf = obj.FusedPath;
        end
    end

    methods (Static)
        function [k, c, f] = branch(t)
            %BRANCH The model's constants on the side of TStep that t is on.
            if t >= fusedStepSource.TStep
                k = fusedStepSource.K2;
                c = fusedStepSource.C;
                f = fusedStepSource.F;
            else
                k = fusedStepSource.W ^ 2;
                c = 0;
                f = 0;
            end
        end

        function [r, v, Phi] = truth(t, r0, v0)
            %TRUTH Exact state and transition matrix, by matrix exponential.
            I = eye(3);
            Z = zeros(3);
            ts = fusedStepSource.TStep;
            before = [Z, I, zeros(3, 1); -fusedStepSource.W ^ 2 * I, Z, ...
                zeros(3, 1); zeros(1, 7)];
            after = [Z, I, zeros(3, 1); -fusedStepSource.K2 * I, ...
                -fusedStepSource.C * I, [fusedStepSource.F; 0; 0]; ...
                zeros(1, 7)];
            t = reshape(t, 1, []);
            r = zeros(3, numel(t));
            v = zeros(3, numel(t));
            Phi = zeros(6, 6, numel(t));
            y0 = [r0; v0; 1];
            for j = 1:numel(t)
                if t(j) < ts
                    E = expm(before * t(j));
                else
                    E = expm(after * (t(j) - ts)) * expm(before * ts);
                end
                y = E * y0;
                r(:, j) = y(1:3);
                v(:, j) = y(4:6);
                Phi(:, :, j) = E(1:6, 1:6);
            end
        end
    end
end
