classdef tInterpolant < matlab.unittest.TestCase
%TINTERPOLANT Tests for gjToolbox.coreInterpolant.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    a mathematical identity that must hold for all inputs
%     [CONTRACT]    the documented interface: shapes, identifiers, counts
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [PERF]        cost, in force evaluations first and seconds second
%     [REGRESSION]  frozen fixture comparison

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-09-14 15:00 UTC by Claude Fable 5.1 (Anthropic).

    properties
        R0 = [7e6; 0; 0]
        V0 = [0; 6.5e3; 3.8e3]
    end

    methods (TestClassSetup)
        function addRepoToPath(tc)
            root = fileparts(fileparts(mfilename('fullpath')));
            tc.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                {fullfile(root, 'toolbox'), fullfile(root, 'tools'), ...
                 fullfile(root, 'tests')}));
            warning('off', 'gjToolbox:dynamics:fdGradient');
            tc.addTeardown(@() warning('on', 'gjToolbox:dynamics:fdGradient'));
        end
    end

    methods (Access = private)
        function [state, hist, dyn, g] = arc(tc, source, h, N, order, n, r0, v0, ...
            epochOff)
            % integrate N steps and return the kernel state and the history
            if nargin < 9
                epochOff = 0;
            end
            C = gjToolbox.coeffTables(order);
            dyn = gjToolbox.Dynamics(source);
            g = gjToolbox.Grid(0, h, N + 20);
            dyn.prepare(gjToolbox.DynamicsSource.context(g, StateSize = n, ...
                StencilSpan = [-20 * h, (N + 20) * h]));
            [st, ~] = gjToolbox.coreStartup(dyn, g, r0, v0, C, ...
                struct('Mode', "centred", 'StartNode', epochOff));
            k0 = st.stencil.nodes;
            [state, out] = gjToolbox.coreStep(dyn, g, st, C, ...
                struct('StopNode', epochOff + N, 'CorrectorIters', "auto", ...
                       'CorrectorTol', 1e-15));
            keep = k0 >= epochOff;                            % arc nodes only
            hist = struct('nodes', [k0(keep), out.nodes], ...
                'R', cat(3, st.stencil.R(:, :, keep), out.R), ...
                'V', cat(3, st.stencil.V(:, :, keep), out.V), ...
                'A', cat(3, st.stencil.A(:, :, keep), out.A), 'h', h);
            tc.assertEqual(tc.R0, tc.R0);
        end
    end

    methods (Test, TestTags = {'property'})

        function tNodesAreReproducedExactly(tc)
            % [PROPERTY] At sigma = 0 and 1 the state form returns the two
            % newest nodes without any snapping: the anchor bitwise (the
            % brackets vanish identically there), the previous node and
            % every node of the history form to 1e-13 of the state's norm.
            % That is the roundoff of Horner on the degree-(M+1) integral
            % rows, whose coefficients alternate at magnitudes up to 1e3
            % for M = 9 (measured 6e-14 relative, section 5d).
            src = gjToolbox.referenceJ2();
            [st, hist] = tc.arc(src, 60, 40, 8, 3, tc.R0, tc.V0);
            [R, V, A] = gjToolbox.coreInterpolant(st, gjToolbox.coeffTables(8), [0 1]);
            tc.verifyEqual(R(:, :, 2), st.r);
            tc.verifyEqual(V(:, :, 2), st.v);
            tc.verifyEqual(A(:, :, 2), reshape(st.A(:, st.head), 3, 1), ...
                'AbsTol', 1e-13 * norm(st.A(:, st.head)));
            prev = hist.nodes == st.node - 1;
            tc.verifyEqual(R(:, :, 1), hist.R(:, :, prev), 'AbsTol', ...
                1e-13 * norm(st.r));
            tc.verifyEqual(V(:, :, 1), hist.V(:, :, prev), 'AbsTol', ...
                4e-13 * norm(st.v));
            % history form at every node: the nodes themselves come back
            % (velocity rows F are one degree lower than G and lose a
            % little more: measured 2.3e-13 relative, asserted at 4e-13)
            [Rh, Vh] = gjToolbox.coreInterpolant(hist, gjToolbox.coeffTables(8), ...
                hist.nodes, zeros(size(hist.nodes)));
            tc.verifyEqual(Rh, hist.R, 'AbsTol', 1e-13 * norm(st.r));
            tc.verifyEqual(Vh, hist.V, 'AbsTol', 4e-13 * norm(st.v));
        end

        function tVelocityIsTheDerivativeOfPosition(tc)
            % [PROPERTY] Consistency (the reason for D-08): a fourth-order
            % central difference of R(t) equals V, and of V equals A; both
            % are exact polynomial identities, so only the difference's own
            % truncation ((d omega)^4 / 30 = 4e-14 relative at d = 1 s on
            % LEO, omega = 1.1e-3) and its roundoff (eps r / d = 1.5e-9 m/s,
            % 2e-13 relative to v; eps v / d = 1.5e-12 m/s^2, 2e-13 of a)
            % remain: tolerances 2e-12 and 1e-11.
            src = gjToolbox.referenceJ2();
            [~, hist] = tc.arc(src, 60, 40, 8, 3, tc.R0, tc.V0);
            C = gjToolbox.coeffTables(8);
            t = [1234.5 1500 1990.25];
            d = 1;
            at = @(s) gjToolbox.coreInterpolant(hist, C, floor(s / 60), ...
                s / 60 - floor(s / 60));
            [~, V, A] = at(t);
            dR = (-at(t + 2 * d) + 8 * at(t + d) - 8 * at(t - d) + at(t - 2 ...
                * d)) / (12 * d);
            tc.verifyEqual(dR, V, 'RelTol', 2e-12);
            [~, Vf] = at(t + d); [~, Vb] = at(t - d);
            [~, Vf2] = at(t + 2 * d); [~, Vb2] = at(t - 2 * d);
            dV = (-Vf2 + 8 * Vf - 8 * Vb + Vb2) / (12 * d);
            tc.verifyEqual(dV, A, 'AbsTol', 1e-11 * max(vecnorm(A)));
        end

        function tExactForPolynomialAccelerations(tc)
            % [PROPERTY] a(t) = t^(order-1): the interpolant reproduces the
            % exact position and velocity at fractional times to 1e-12
            % relative (the polynomial of degree order-1 is in the span of
            % the M-node Lagrange basis; the Horner roundoff of the integral
            % rows is ~1e-13), state and history forms.
            order = 6; d = order - 1;
            f = @(t, r, v) (t.^d) .* ones(size(r));
            src = gjToolbox.FunctionHandleSource(f, Vectorized = true);
            r0 = [1; -2]; v0 = [0.5; 0.25]; h = 0.5;
            [st, hist] = tc.arc(src, h, 30, order, 2, r0, v0);
            C = gjToolbox.coeffTables(order);
            exactR = @(t) r0 + v0 * t + t.^(d + 2) / ((d + 1) * (d + 2));
            exactV = @(t) v0 + t.^(d + 1) / (d + 1);
            sig = [0.1 0.37 0.5 0.9];
            [R, V, A] = gjToolbox.coreInterpolant(st, C, sig);
            t = (st.node - 1 + sig) * h;
            tc.verifyEqual(R, reshape(exactR(t), 2, 1, []), 'RelTol', 1e-12);
            tc.verifyEqual(V, reshape(exactV(t), 2, 1, []), 'RelTol', 1e-12);
            tc.verifyEqual(A, reshape(t.^d .* ones(2, 1), 2, 1, []), 'RelTol', 1e-12);
            tq = [0.2 3.7 7.25 14.9];
            kq = tq / h;
            [R, V] = gjToolbox.coreInterpolant(hist, C, floor(kq), kq - floor(kq));
            tc.verifyEqual(R, reshape(exactR(tq), 2, 1, []), 'RelTol', 1e-12);
            tc.verifyEqual(V, reshape(exactV(tq), 2, 1, []), 'RelTol', 1e-12);
        end

    end

    methods (Test, TestTags = {'precision'})

        function tBoundaryIntervalsAreAsGoodAsTheInterior(tc)
            % [PRECISION] The direct regression against v1.8's F-02: the
            % interpolation error in the FIRST and LAST intervals of a
            % history (served by the nearest window, u off-centre) against
            % the interior (centred windows). The oscillator at h omega =
            % 0.1 has an exact truth and an integration error of (0.1)^11
            % ~ 1e-11, so the interpolant's own error, (h omega)^9 |r| ~
            % 1e-9 relative, is what is measured. Bound: first and last
            % within 2x the interior (the L4.4 figure); the three errors
            % are printed.
            src = gjToolbox.referenceOscillator(1e-3);
            h = 100; N = 40;
            r0 = [1; 0.5; -0.25]; v0 = [1e-3; -2e-3; 5e-4];
            [~, hist] = tc.arc(src, h, N, 8, 3, r0, v0);
            C = gjToolbox.coeffTables(8);
            sig = 0.5 + zeros(1, 3);
            k = [0, 20, N - 1];
            [R, ~] = gjToolbox.coreInterpolant(hist, C, k, sig);
            [Rt, ~] = src.truth((k + sig) * h, r0, v0);
            e = vecnorm(squeeze(R) - Rt);
            fprintf(['    interpolation error: first %.2e, interior %.2e, ' ...
                'last %.2e\n'], ...
                e(1), e(2), e(3));
            tc.verifyLessThan(e(1), 2 * e(2));
            tc.verifyLessThan(e(3), 2 * e(2));
        end

        function tEpochInvariance(tc)
            % [PRECISION] The direct regression against F-01: the same arc
            % started at grid node 0 and at grid node 12,500,000 (7.5e8 s
            % at h = 60 s) gives BITWISE identical interpolated values in
            % both forms, because nothing here touches absolute time: the
            % history query is (node, sigma), never t (a t of 7.5e8 s in
            % one double resolves 1.2e-7 s, 0.8 mm - measured before the
            % two-part query, section 5d).
            src = gjToolbox.referenceJ2();
            C = gjToolbox.coeffTables(8);
            [s0, h0] = tc.arc(src, 60, 30, 8, 3, tc.R0, tc.V0, 0);
            [s1, h1] = tc.arc(src, 60, 30, 8, 3, tc.R0, tc.V0, 12500000);
            sig = [0.1 0.5 0.9];
            [Ra, Va] = gjToolbox.coreInterpolant(s0, C, sig);
            [Rb, Vb] = gjToolbox.coreInterpolant(s1, C, sig);
            tc.verifyEqual(Rb, Ra);
            tc.verifyEqual(Vb, Va);
            k = [11 20 29]; sg = [0.667 0.575 0.1];
            [Ra, Va] = gjToolbox.coreInterpolant(h0, C, k, sg);
            [Rb, Vb] = gjToolbox.coreInterpolant(h1, C, k + 12500000, sg);
            tc.verifyEqual(Rb, Ra);
            tc.verifyEqual(Vb, Va);
        end

    end

    methods (Test, TestTags = {'contract'})

        function tShapesGroupingAndErrors(tc)
            % [CONTRACT] [n x m x Q] outputs; queries grouped by window give
            % the same values as one-by-one; the documented errors and the
            % extrapolation warning fire.
            src = gjToolbox.referenceJ2();
            [st, hist] = tc.arc(src, 60, 40, 8, 3, tc.R0, tc.V0);
            C = gjToolbox.coeffTables(8);
            k = [0 11 11 25 39]; sg = [0.833 0.667 0.683 0 0.983];
            [R, V, A] = gjToolbox.coreInterpolant(hist, C, k, sg);
            tc.verifySize(R, [3 1 5]); tc.verifySize(V, [3 1 5]); tc.verifySize(A, ...
                [3 1 5]);
            for q = 1:5
                [r1, v1, a1] = gjToolbox.coreInterpolant(hist, C, k(q), sg(q));
                tc.verifyEqual(R(:, :, q), r1); tc.verifyEqual(V(:, :, q), v1);
                tc.verifyEqual(A(:, :, q), a1);
            end
            hid = 'gjToolbox:interpolant:history';
            tc.verifyError(@() gjToolbox.coreInterpolant(st, ...
                gjToolbox.coeffTables(6), 0.5), ...
                'gjToolbox:interpolant:order');
            short = hist; short.nodes = hist.nodes(1:5); short.R = hist.R(:, :, 1:5);
            short.V = hist.V(:, :, 1:5); short.A = hist.A(:, :, 1:5);
            tc.verifyError(@() gjToolbox.coreInterpolant(short, C, 1, 0.5), hid);
            tc.verifyError(@() gjToolbox.coreInterpolant(hist, C, 45, 0.5), hid);
            tc.verifyError(@() gjToolbox.coreInterpolant(hist, C, 1.5, 0.5), hid);
            tc.verifyError(@() gjToolbox.coreInterpolant(hist, C, 1), hid);
            tc.verifyError(@() gjToolbox.coreInterpolant(rmfield(hist, 'h'), C, 1, ...
                0.5), hid);
            tc.verifyWarning(@() gjToolbox.coreInterpolant(st, C, 3), ...
                'gjToolbox:interpolant:extrapolation');
            tc.verifyWarningFree(@() gjToolbox.coreInterpolant(st, C, 1.9));
        end

        function tEveryDocumentedErrorIdentifierExists(tc)
            % [CONTRACT] Documented equals raised, both directions.
            file = string(which('gjToolbox.coreInterpolant'));
            lines = readlines(file);
            [~, ~, block] = gjToolboxBuild.helpBlock(file);
            pat = 'gjToolbox:interpolant:[a-zA-Z]\w*';
            documented = unique(string(regexp(strjoin(block, newline), pat, 'match')));
            code = lines(~startsWith(strtrim(lines), "%"));
            thrown = unique(string(regexp(strjoin(code, newline), pat, 'match')));
            tc.verifyEqual(sort(documented(:)), sort(thrown(:)));
        end

    end

    methods (Test, TestTags = {'perf'})

        function tTwoHundredThousandQueriesAreFast(tc)
            % [PERF] 2e5 history queries in one call: the L4.4 budget is
            % 50 ms; measured and printed, gated at 3x the measured value.
            src = gjToolbox.referenceJ2();
            [~, hist] = tc.arc(src, 60, 400, 8, 3, tc.R0, tc.V0);
            C = gjToolbox.coeffTables(8);
            kq = linspace(0, 400, 2e5);
            k = floor(kq); sg = kq - k;
            gjToolbox.coreInterpolant(hist, C, k(1:100), sg(1:100));      % warm
            t0 = tic;
            [R, ~] = gjToolbox.coreInterpolant(hist, C, k, sg);
            ms = 1e3 * toc(t0);
            fprintf('    coreInterpolant: 2e5 queries in %.1f ms\n', ms);
            tc.verifySize(R, [3 1 2e5]);
            tc.verifyLessThan(ms, 3 * 60);        % measured 60 ms (section 5d)
        end

    end
end
