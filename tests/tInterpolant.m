classdef tInterpolant < matlab.unittest.TestCase
%TINTERPOLANT Tests for dense output on the integrator's own polynomial.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    an identity that must hold for all inputs in a set
%     [CONTRACT]    the documented interface: shapes, identifiers, gate rules
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [SPEED]       cost, in force evaluations first and seconds second
%     [REGRESSION]  frozen fixture comparison
%
%   TWO OF THESE TESTS ARE REGRESSIONS FOR NAMED DEFECTS, and both are
%   written to FAIL against the v1.8 algorithm rather than merely to pass
%   against this one:
%     F-01, epoch invariance. v1.8 scaled a snapping tolerance by abs(t0)
%     and, at a real epoch, silently moved any query within 75 ms of a node
%     onto that node - up to 375 m of error, with no symptom.
%     F-02, the boundary intervals. v1.8 clipped its 16-point window
%     one-sided at the first and last intervals, where the Lebesgue constant
%     reaches 374 against 1.72 in the interior. That is a 200x accuracy loss
%     exactly where precise orbit determination stitches arcs together.
%
%   SYNTAX
%     results = runtests('tInterpolant')
%
%   INPUTS
%     (none) A test class takes no arguments.
%
%   OUTPUTS
%     (none) Results are reported through the MATLAB unit-test framework.
%
%   ERRORS
%     (none) This class raises no errors of its own.
%
%   ALGORITHM
%     The consistency test is asserted on the COEFFICIENTS, not by finite
%     differences. v is dr/dt by construction here, so differencing would
%     measure the differencing: the optimal central-difference step gives
%     about 1e-11 relative and the identity is exact. The interpolant
%     computes the integrals by Gauss quadrature rather than from those
%     coefficients (decision D-264), so a second test ties the two: the
%     quadrature reproduces the tables to the tables' own roundoff.
%
%   EXAMPLE
%     runtests('tInterpolant', 'Tag', 'precision')
%
%   See also GJTOOLBOX.INTERNAL.COREINTERPOLANT, GJTOOLBOX.COEFFTABLES.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-10 18:10 UTC by Claude Opus 5 (Anthropic).

    properties (Constant)
        Mu = 3.986004418e14;
        R0 = [6.878e6; 0; 0];
    end

    properties (TestParameter)
        anyOrder = num2cell(2:14);
        % [order, step in s]: a step per order at which truncation, not
        % roundoff, sets the interpolant's interior error (D-263).
        truncationCase = struct('order4', [4 60], 'order8', [8 60], ...
            'order12', [12 180]);
    end

    methods (TestClassSetup)
        function addPaths(tc)
            import matlab.unittest.fixtures.PathFixture
            here = fileparts(mfilename('fullpath'));
            tc.applyFixture(PathFixture(fullfile(fileparts(here), ...
                'toolbox')));
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'property'})

        function tVelocityIsExactlyTheDerivative(tc, anyOrder)
            % [PROPERTY] Asserted on the coefficients, not by differencing.
            %   d/ds of the double integral must be the single integral:
            %   that identity is what makes r and v CONSISTENT, which is
            %   what an observable built from both - range-rate, KBR -
            %   depends on. Differencing instead would measure the
            %   differencing.
            C = gjToolbox.coeffTables(anyOrder);
            for k = 1:C.M
                dQ = polyder(fliplr(C.interpA(k, :)));
                P = C.interpB(k, :);
                got = fliplr(dQ);
                got(end + 1:numel(P)) = 0;
                tc.verifyEqual(got(1:numel(P)), P, 'AbsTol', 1e-15, ...
                    sprintf('order %d, row %d', anyOrder, k));
            end
        end

        function tExactForPolynomialAccelerations(tc)
            % [PROPERTY] Degree <= order is reproduced to roundoff.
            order = 8;
            h = 0.5;
            [state, C] = tInterpolant.polynomialState(order, h, 5);
            for sigma = [-1 -0.75 -0.5 -0.25 0]
                [R, V] = gjToolbox.internal.coreInterpolant(state, C, sigma);
                t = state.T + sigma * h;
                tc.verifyEqual(R(1), tInterpolant.truthR(t, 5), ...
                    'RelTol', 1e-12, sprintf('sigma = %g', sigma));
                tc.verifyEqual(V(1), tInterpolant.truthV(t, 5), ...
                    'RelTol', 1e-12, sprintf('sigma = %g', sigma));
            end
        end

        function tQuadratureIsTheExactTables(tc, anyOrder)
            % [PROPERTY] The Gauss quadrature computes the frozen integrals.
            %   ORACLE: the exact-rational interpolant tables of
            %   gjToolbox.coeffTables, evaluated here by Horner. With the
            %   window set to the identity, r and v at a query ARE the double
            %   and single integrals of each basis polynomial from the base,
            %   so the quadrature of decision D-264 must agree with the tables
            %   to within the tables' OWN evaluation roundoff, bounded as
            %   8 * eps * (number of coefficients) * sum |c_d| |x|^d at the
            %   two ends. A wrong node, weight or point count misses by the
            %   quadrature's truncation, which is O(1) of the integral.
            C = gjToolbox.coeffTables(anyOrder);
            M = C.M;
            for j = [0, C.nodes(end)]
                sigma = (C.nodes(1) - j):0.37:(C.nodes(end) - j);
                state = struct('Aw', eye(M), 'Slot', M, 'n', M, 'm', 1, ...
                    'M', M, 'h', 1, 'R', zeros(M, 1), 'V', zeros(M, 1));
                [R, V] = gjToolbox.internal.coreInterpolant(state, C, sigma, ...
                    Base = j);
                for q = 1:numel(sigma)
                    x = j + sigma(q);
                    [Px, bPx] = tInterpolant.horner(C.interpB, x);
                    [Pj, bPj] = tInterpolant.horner(C.interpB, j);
                    [Qx, bQx] = tInterpolant.horner(C.interpA, x);
                    [Qj, bQj] = tInterpolant.horner(C.interpA, j);
                    D = size(C.interpA, 2);
                    tolP = 8 * eps * D * (bPx + bPj);
                    tolQ = 8 * eps * D * (bQx + bQj + abs(sigma(q)) * bPj);
                    tc.verifyLessThanOrEqual(abs(V(:, 1, q) - (Px - Pj)), tolP, ...
                        sprintf('order %d, base %d, sigma %g: v', anyOrder, j, ...
                        sigma(q)));
                    tc.verifyLessThanOrEqual( ...
                        abs(R(:, 1, q) - (Qx - Qj - sigma(q) * Pj)), tolQ, ...
                        sprintf('order %d, base %d, sigma %g: r', anyOrder, j, ...
                        sigma(q)));
                end
            end
        end

        function tNodesAreReproducedExactly(tc)
            % [PROPERTY] At sigma = 0, to the BIT, with no snapping.
            [state, C] = tInterpolant.keplerState(8, 60, 20);
            [R, V] = gjToolbox.internal.coreInterpolant(state, C, 0);
            tc.verifyEqual(R(:, :, 1), state.R, 'AbsTol', 0);
            tc.verifyEqual(V(:, :, 1), state.V, 'AbsTol', 0);
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'precision'})

        function tEpochInvariance(tc)
            % [PRECISION] The direct regression for defect F-01.
            %   ABSOLUTE TIME MUST NOT REACH THIS FUNCTION AT ALL. v1.8
            %   scaled a snapping tolerance by abs(t0) and, at a real
            %   epoch, silently moved any query within 75 ms of a node onto
            %   that node - up to 375 m, with no symptom anywhere.
            %
            %   The state DOES carry an epoch, for diagnostics. This test
            %   proves that carrying it changes nothing: two states
            %   differing only in their epoch - by twenty-six years, where
            %   eps(t0) is 1.2e-7 s - must give BIT-IDENTICAL answers, and
            %   so must one whose epoch is absent altogether.
            [stateA, C] = tInterpolant.keplerState(8, 60, 20);
            [stateB, ~] = tInterpolant.keplerState(8, 60, 20, ...
                datetime(2026, 3, 1));
            stateC = stateA;
            stateC.Epoch = datetime(2000, 1, 1);

            [Ra, Va] = gjToolbox.internal.coreInterpolant(stateA, C, -0.37);
            [Rb, Vb] = gjToolbox.internal.coreInterpolant(stateB, C, -0.37);
            [Rc, Vc] = gjToolbox.internal.coreInterpolant(stateC, C, -0.37);

            tc.verifyEqual(Rb, Ra, 'AbsTol', 0, ...
                'a 2026 epoch changed the interpolated position');
            tc.verifyEqual(Vb, Va, 'AbsTol', 0);
            tc.verifyEqual(Rc, Ra, 'AbsTol', 0);
            tc.verifyEqual(Vc, Va, 'AbsTol', 0);
        end

        function tExactForPolynomialsToRoundoffAtEveryOrder(tc, anyOrder)
            % [PRECISION] Exact node data on a polynomial the method
            %   reproduces exactly (degree order - 1), so every bit of error
            %   is roundoff. ORACLE: the closed-form double integral.
            %   Measured at most 2.5 eps relative in r and 3.9 eps in v over
            %   orders 2 to 14 with the quadrature of decision D-264; the
            %   monomial tables it replaced measured 12 to 656 eps in r and
            %   111 to 1540 eps in v at orders 11 to 14. The bound, 16 eps,
            %   is four times the worst measured value; the old evaluation
            %   exceeded it in v at every order from 11 to 14.
            [er, ev] = tInterpolant.polynomialError(anyOrder);
            tc.verifyLessThan(er, 16 * eps, sprintf('r: %.1f eps', er / eps));
            tc.verifyLessThan(ev, 16 * eps, sprintf('v: %.1f eps', ev / eps));
        end

        function tArcFirstIntervalIsWithinTwiceTheInterior(tc, truncationCase)
            % [PRECISION] P-15 at the arc's FIRST interval, through the code
            %   eval and Options.OutputTimes share. ORACLE: a circular
            %   oscillator's exact node data, so the error is the
            %   interpolant's alone. Steps where truncation, not roundoff,
            %   sets the interior error. Measured first/interior: 0.72 at
            %   order 4 (h 60 s), 0.65 at order 8 (h 60 s), 0.56 at order 12
            %   (h 180 s); before decision D-263 integrated from the far end
            %   of the window, 5.8, 12 and 20. The bound is P-15's own 2.
            order = truncationCase(1);
            [first, interior] = tInterpolant.oscillatorIntervalErrors(order, ...
                truncationCase(2));
            tc.verifyLessThan(first, 2 * interior, sprintf( ...
                'order %d: first %.3g m, interior %.3g m', order, first, interior));
        end

        function tBoundaryIntervalIsWithinTwiceTheInterior(tc)
            % [PRECISION] The direct regression for defect F-02, at the
            %   ARC'S OWN first and last intervals (decision D-265).
            %   ORACLE: exact Kepler node data (e = 0.1) on a step that
            %   divides the period, so the interval one period later or
            %   earlier sits at the SAME orbital phase, in the interior: the
            %   comparison removes the phase dependence an eccentric orbit
            %   has, and what remains is the stencil's position. Order 8.
            %   Measured first/same-phase 0.60 (3.2e-13 relative) and
            %   last/same-phase 1.00; before decision D-263, 12 at the first.
            %   The bound is P-15's own 2.
            mu = tInterpolant.Mu;
            r0 = tInterpolant.R0;
            v0 = tInterpolant.velocity();
            a = 1 / (2 / norm(r0) - dot(v0, v0) / mu);
            period = 2 * pi * sqrt(a ^ 3 / mu);
            perPeriod = 110;
            h = period / perPeriod;
            N = 2 * perPeriod;
            C = gjToolbox.coeffTables(8);
            g = gjToolbox.Grid.fromSeconds(h, N);
            [R, V] = gjToolbox.referenceKepler(r0, v0, (0:N) * h, mu);
            A = -mu * R ./ vecnorm(R) .^ 3;
            s = [0.1 0.3 0.5 0.7 0.9];
            interval = @(i) (i - 1 + s) * h;          % i-th interval, 1-based
            worst = @(i) max(vecnorm(gjToolbox.Solution.interpolateRows(g, C, ...
                (0:N).', R.', V.', A.', interval(i), 0, N).' - ...
                gjToolbox.referenceKepler(r0, v0, interval(i), mu))) / norm(r0);
            first = worst(1);
            last = worst(N);
            tc.verifyLessThan(first, 2 * worst(1 + perPeriod), sprintf( ...
                'first interval %.3e against %.3e one period on', first, ...
                worst(1 + perPeriod)));
            tc.verifyLessThan(last, 2 * worst(N - perPeriod), sprintf( ...
                'last interval %.3e against %.3e one period back', last, ...
                worst(N - perPeriod)));
        end

        function tWindowEdgeIsWithinTwiceItsCentre(tc)
            % [PRECISION] Two positions of ONE window, inside an arc.
            %   Measured on the Python mirror: 8.7e-13 at the window's edge
            %   against 6.7e-13 in its centre, a ratio of 1.29 against
            %   P-15's 2 and v1.8's 200. It says nothing about the arc's
            %   first interval, which tBoundaryIntervalIsWithinTwiceTheInterior
            %   reads (decision D-265).
            order = 8;
            h = 60;
            [state, C] = tInterpolant.keplerState(order, h, 20);
            top = C.nodes(end);
            worst = zeros(1, 2);
            bases = [0, top - 1];
            for b = 1:2
                for s = [0.1 0.3 0.5 0.7 0.9]
                    x = bases(b) + s;
                    R = gjToolbox.internal.coreInterpolant(state, C, x - top);
                    t = state.T + (x - top) * h;
                    truth = gjToolbox.referenceKepler(tInterpolant.R0, ...
                        tInterpolant.velocity(), t, tInterpolant.Mu);
                    worst(b) = max(worst(b), norm(R(:, :, 1) - truth) / ...
                        norm(tInterpolant.R0));
                end
            end
            tc.verifyLessThan(worst(2), 2 * worst(1), sprintf( ...
                'edge %.3e against interior %.3e', worst(2), worst(1)));
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'contract'})

        function tOutputsAreOnlyComputedWhenAsked(tc)
            % [CONTRACT] One, two or three outputs, all consistent.
            [state, C] = tInterpolant.keplerState(8, 60, 20);
            R1 = gjToolbox.internal.coreInterpolant(state, C, -0.5);
            [R2, V2] = gjToolbox.internal.coreInterpolant(state, C, -0.5);
            [R3, V3, A3] = gjToolbox.internal.coreInterpolant(state, C, -0.5);
            tc.verifyEqual(R2, R1, 'AbsTol', 0);
            tc.verifyEqual(R3, R1, 'AbsTol', 0);
            tc.verifyEqual(V3, V2, 'AbsTol', 0);
            tc.verifySize(A3, [3 1 1]);
        end

        function tManyQueriesAtOnce(tc)
            % [CONTRACT] Vectorised, and identical to one call each.
            [state, C] = tInterpolant.keplerState(8, 60, 20);
            sigma = linspace(-1, 0, 17);
            [Rb, Vb] = gjToolbox.internal.coreInterpolant(state, C, sigma);
            tc.verifySize(Rb, [3 1 17]);
            for k = 1:numel(sigma)
                [Rs, Vs] = gjToolbox.internal.coreInterpolant(state, C, sigma(k));
                tc.verifyEqual(Rb(:, :, k), Rs, 'AbsTol', 0);
                tc.verifyEqual(Vb(:, :, k), Vs, 'AbsTol', 0);
            end
        end

        function tExtrapolationWarnsThenRefuses(tc)
            % [CONTRACT] One step out is allowed for event refinement; two
            %   is the polynomial being read where it says nothing.
            [state, C] = tInterpolant.keplerState(8, 60, 20);
            top = C.nodes(end);
            % CAPTURED WITH EVALC, NOT ASSERTED WITH verifyWarning.
            % verifyWarning observes the warning and MATLAB still PRINTS
            % it, and the gate harvests warning identifiers from the
            % console text - so a PASSING verifyWarning here turns the
            % whole run not green. evalc keeps the text, which is also
            % where the identifier is under verbose warnings. Same
            % reasoning, and the same repair, as
            % tGjDynamics/tFallbackWarnsExactlyOnce.
            text = evalc('gjToolbox.internal.coreInterpolant(state, C, 0.5);');
            tc.verifyTrue( ...
                contains(text, 'gjToolbox:interpolant:extrapolating'), ...
                'one step outside the window did not warn');
            span = C.nodes(end) - C.nodes(1);
            tc.verifyError(@() gjToolbox.internal.coreInterpolant(state, C, ...
                -(span + 2)), 'gjToolbox:interpolant:range');
            tc.verifyError(@() gjToolbox.internal.coreInterpolant(state, C, 2.5), ...
                'gjToolbox:interpolant:range');
            tc.verifyGreaterThan(top, 0);
        end
    end

    % =====================================================================
    methods (Static)

        function v0 = velocity()
            v0 = [0; sqrt(tInterpolant.Mu / 6.878e6 * 1.1); 0];
        end

        function [state, C] = keplerState(order, h, steps, epoch)
            %KEPLERSTATE A two-body state well inside an arc.
            if nargin < 4
                epoch = NaT;
            end
            mu = tInterpolant.Mu;
            src = gjToolbox.FunctionHandleSource( ...
                @(t, R, V) -mu .* R ./ vecnorm(R) .^ 3, ...
                StateSize = 3, Vectorized = "on");
            dyn = gjToolbox.Dynamics(src, ValidateGradient = false, ...
                FiniteDifferenceFallback = false);
            dyn = dyn.prepare(struct());
            g = gjToolbox.Grid(epoch, h, steps + order + 5);
            C = gjToolbox.coeffTables(order);
            state = gjToolbox.internal.coreStartup(dyn, g, tInterpolant.R0, ...
                tInterpolant.velocity(), C);
            state = gjToolbox.internal.coreStep(dyn, g, state, C, ...
                LastNode = steps, Collect = false);
            state.T = g.offset(state.Node);
        end

        function [state, C] = polynomialState(order, h, degree)
            %POLYNOMIALSTATE A state on a polynomial acceleration.
            acc = @(t, R, V) t .^ degree .* ones(size(R));
            src = gjToolbox.FunctionHandleSource(acc, StateSize = 1, ...
                Vectorized = "on");
            dyn = gjToolbox.Dynamics(src, ValidateGradient = false, ...
                FiniteDifferenceFallback = false);
            dyn = dyn.prepare(struct());
            g = gjToolbox.Grid.fromSeconds(h, 40);
            C = gjToolbox.coeffTables(order);
            state = gjToolbox.internal.coreStartup(dyn, g, 0, 0, C, ...
                Mode = "onesided");
            state = gjToolbox.internal.coreStep(dyn, g, state, C, LastNode = 25, ...
                Collect = false);
            state.T = g.offset(state.Node);
        end

        function [y, bound] = horner(rows, x)
            %HORNER Every row of ROWS (ascending) at X, and sum |c_d| |x|^d.
            y = zeros(size(rows, 1), 1);
            bound = y;
            for d = size(rows, 2):-1:1
                y = y * x + rows(:, d);
                bound = bound * abs(x) + abs(rows(:, d));
            end
        end

        function [first, interior, last] = oscillatorIntervalErrors(order, h)
            %OSCILLATORINTERVALERRORS Worst position error per interval of a
            %   one-period circular oscillator, from EXACT node data, at five
            %   points in every interval: the first, the median interior
            %   (more than M intervals from either end) and the last.
            w = 2 * pi / 5400;
            x0 = 7e6;
            C = gjToolbox.coeffTables(order);
            N = round(5400 / h);
            g = gjToolbox.Grid.fromSeconds(h, N);
            tn = (0:N).' * h;
            R = x0 * [cos(w * tn), sin(w * tn)];
            V = x0 * w * [-sin(w * tn), cos(w * tn)];
            tq = reshape(((0:N - 1).' + [0.1 0.25 0.5 0.75 0.9]).' * h, 1, []);
            r = gjToolbox.Solution.interpolateRows(g, C, (0:N).', R, V, ...
                -w ^ 2 * R, tq, 0, N);
            er = vecnorm(r - x0 * [cos(w * tq.'), sin(w * tq.')], 2, 2);
            worst = accumarray(floor(tq / h).' + 1, er, [N 1], @max);
            first = worst(1);
            last = worst(end);
            interior = median(worst(C.M + 1:N - C.M));
        end

        function [er, ev] = polynomialError(order)
            %POLYNOMIALERROR Worst relative error of dense output on a
            %   polynomial acceleration of degree ORDER - 1, from EXACT node
            %   data, at three points in every interval of a 3M-step arc.
            C = gjToolbox.coeffTables(order);
            h = 60;
            N = 3 * C.M;
            g = gjToolbox.Grid.fromSeconds(h, N);
            c = 1 ./ (1:order);
            T = N * h;
            [Rn, Vn, An] = tInterpolant.polynomial((0:N).' * h, c, T);
            tq = ((0:N - 1).' + [0.1 0.5 0.9]).';
            tq = tq(:).' * h;
            [r, v] = gjToolbox.Solution.interpolateRows(g, C, (0:N).', ...
                Rn, Vn, An, tq, 0, N);
            [Rt, Vt] = tInterpolant.polynomial(tq.', c, T);
            er = max(abs(r - Rt)) / max(abs(Rt));
            ev = max(abs(v - Vt)) / max(abs(Vt));
        end

        function [R, V, A] = polynomial(t, c, T)
            %POLYNOMIAL a = sum c_j (t/T)^(j-1), and its exact integrals.
            A = zeros(numel(t), 1);
            V = A;
            R = A;
            for j = 1:numel(c)
                p = j - 1;
                A = A + c(j) * (t / T) .^ p;
                V = V + c(j) * T * (t / T) .^ (p + 1) / (p + 1);
                R = R + c(j) * T ^ 2 * (t / T) .^ (p + 2) / ((p + 1) * (p + 2));
            end
        end

        function r = truthR(t, degree)
            r = t ^ (degree + 2) / ((degree + 1) * (degree + 2));
        end

        function v = truthV(t, degree)
            v = t ^ (degree + 1) / (degree + 1);
        end
    end
end
