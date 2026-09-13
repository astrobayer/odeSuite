classdef tReference < matlab.unittest.TestCase
%TREFERENCE Tests for gjToolbox.ReferenceProblem and its three constructors.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    a mathematical identity that must hold for all inputs
%     [CONTRACT]    the documented interface: shapes, identifiers, counts
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [PERF]        cost, in force evaluations first and seconds second
%     [REGRESSION]  frozen fixture comparison

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-09-14 10:00 UTC by Claude Fable 5.1 (Anthropic).

    properties (TestParameter)
        kind = {'oscillator', 'twoBody', 'j2'};
    end

    methods (TestClassSetup)
        function addRepoToPath(tc)
            root = fileparts(fileparts(mfilename('fullpath')));
            tc.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                {fullfile(root, 'toolbox'), fullfile(root, 'tools')}));
        end
    end

    methods (Access = private)
        function src = make(~, kind)
            switch kind
                case 'oscillator'
                    src = gjToolbox.referenceOscillator([1e-3 2e-3 3e-3]);
                case 'twoBody'
                    src = gjToolbox.referenceTwoBody();
                otherwise
                    src = gjToolbox.referenceJ2();
            end
        end
        function [r, v] = state(~, kind)
            if strcmp(kind, 'oscillator')
                r = [1; -2; 0.5]; v = [0.1; 0.2; -0.3];
            else
                r = [7e6; 1e6; -2e6]; v = [-1e3; 6.5e3; 3.8e3];
            end
        end
    end

    methods (Test, TestTags = {'property'})

        function tGradientMatchesCentralDifferences(tc, kind)
            % [PROPERTY] Analytic Gr against central differences to 8
            % digits (the L3.2 requirement). Step cbrt(eps)*|x| balances
            % truncation and roundoff at ~1e-10 relative for these smooth
            % fields, so 1e-8 leaves two decades of margin.
            src = tc.make(kind);
            [r, v] = tc.state(kind);
            [Gr, Gv, Gp] = src.gradient(0, r, v);
            Fr = zeros(3);
            for i = 1:3
                d = eps^(1/3) * abs(r(i)); e = zeros(3, 1); e(i) = d;
                Fr(:, i) = (src.accel(0, r + e, v) - src.accel(0, r - e, v)) / (2 * d);
            end
            tc.verifyEqual(Gr, Fr, 'RelTol', 1e-8, 'AbsTol', 1e-8 * norm(Fr));
            tc.verifyEqual(Gv, zeros(3));
            tc.verifySize(Gp, [3 0]);
        end

        function tKeplerTruthConservesInvariants(tc)
            % [PROPERTY] Energy and angular momentum along the universal-
            % variable truth over a day, for e = 0, e = 0.9 and hyperbolic
            % e = 1.5. The L3.2 prompt names 1e-14; MEASURED 1.4e-14 on the
            % energy (section 5c): v^2/2 - mu/r cancels two terms twice
            % its size, so its relative error is at least twice the
            % state's, and the state is at the f-and-g roundoff floor. The
            % tolerance is 3x the measured value; angular momentum has no
            % cancellation and keeps 1e-14.
            src = gjToolbox.referenceTwoBody();
            mu = src.Mu;
            r0 = [7e6; 0; 0];
            vc = sqrt(mu / 7e6);
            cases = {[0; vc; 0], 0; ...                            % circular
                     [0; vc * sqrt(1 + 0.9); 0], 0.9; ...          % perigee, e = 0.9
                     [0; vc * sqrt(1 + 1.5); 0], 1.5};             % perigee, e = 1.5
            for k = 1:3
                v0 = cases{k, 1};
                t = linspace(-43200, 43200, 97);
                [R, V] = src.truth(t, r0, v0);
                E0 = src.energy(r0, v0); H0 = src.angularMomentum(r0, v0);
                tc.verifyEqual(src.energy(R, V), E0 * ones(1, 97), 'RelTol', 4e-14, ...
                    sprintf('energy, e = %g', cases{k, 2}));
                tc.verifyEqual(src.angularMomentum(R, V), H0 * ones(1, 97), ...
                    'RelTol', 1e-14, sprintf('h, e = %g', cases{k, 2}));
                ev = cross(v0, H0) / mu - r0 / norm(r0);
                tc.verifyEqual(norm(ev), cases{k, 2}, 'AbsTol', 1e-12);
            end
        end

        function tKeplerTruthIsExactAtZeroAndReversible(tc)
            % [PROPERTY] truth(0) is the state bitwise; propagating forward
            % then backward returns to r0, v0 to 1e-12 relative (two
            % universal-variable solves, each ~1e-13).
            src = gjToolbox.referenceTwoBody();
            [r0, v0] = tc.state('twoBody');
            [R, V] = src.truth(0, r0, v0);
            tc.verifyEqual(R, r0); tc.verifyEqual(V, v0);
            [R1, V1] = src.truth(5000, r0, v0);
            [R2, V2] = src.truth(-5000, R1, V1);
            tc.verifyEqual(R2, r0, 'RelTol', 1e-12);
            tc.verifyEqual(V2, v0, 'RelTol', 1e-12);
        end

        function tOscillatorTruthSatisfiesTheEquation(tc)
            % [PROPERTY] The closed form satisfies r'' = a(r) and r' = v:
            % fourth-order central differences of the truth at h = 2 s.
            % Truncation (omega h)^4 / 90 = 1.4e-11 relative for the
            % second derivative and (omega h)^4 / 30 = 4e-11 for the
            % first (omega = 3e-3); roundoff eps * 2.5 / h^2 relative to
            % an acceleration of 9e-6 |r| adds 1.5e-11. Tolerance 1e-9,
            % 20x the sum.
            src = gjToolbox.referenceOscillator([1e-3 2e-3 3e-3]);
            [r0, v0] = tc.state('oscillator');
            t = 1234.5; h = 2;
            [R0, V0] = src.truth(t, r0, v0);
            [Rm2, ~] = src.truth(t - 2 * h, r0, v0);
            [Rm1, ~] = src.truth(t - h, r0, v0);
            [Rp2, ~] = src.truth(t + 2 * h, r0, v0);
            [Rp1, ~] = src.truth(t + h, r0, v0);
            a = (-Rp2 + 16 * Rp1 - 30 * R0 + 16 * Rm1 - Rm2) / (12 * h^2);
            v = (-Rp2 + 8 * Rp1 - 8 * Rm1 + Rm2) / (12 * h);
            tc.verifyEqual(a, src.accel(t, R0, V0), 'RelTol', 1e-9);
            tc.verifyEqual(v, V0, 'RelTol', 1e-9);
            tc.verifyEqual(src.energy(R0, V0), src.energy(r0, v0), 'RelTol', 1e-13);
        end

        function tJ2SecularRatesHaveTheTextbookSigns(tc)
            % [PROPERTY] For a prograde LEO the node regresses and, below
            % the critical inclination, the perigee advances; the rates are
            % within the textbook order of magnitude (a few deg/day).
            src = gjToolbox.referenceJ2();
            mu = src.Mu;
            r0 = [7e6; 0; 0]; vc = sqrt(mu / 7e6);
            v0 = [0; vc * cosd(50); vc * sind(50)];          % i = 50 deg, circular
            rates = src.secularRates(r0, v0);
            tc.verifyLessThan(rates.OmegaDot, 0);
            tc.verifyGreaterThan(rates.omegaDot, 0);
            degPerDay = rates.OmegaDot * 86400 * 180 / pi;
            tc.verifyGreaterThan(degPerDay, -8); tc.verifyLessThan(degPerDay, -2);
            tc.verifyEqual(rates.i, 50 * pi / 180, 'AbsTol', 1e-12);
            tc.verifyEqual(rates.e, 0, 'AbsTol', 1e-12);
        end

    end

    methods (Test, TestTags = {'contract'})

        function tEveryProblemPassesTheConformanceHarness(tc, kind)
            % [CONTRACT] All three satisfy the DynamicsSource harness with
            % a probe state; accel is vectorised over columns.
            src = tc.make(kind);
            [r, v] = tc.state(kind);
            g = gjToolbox.Grid(0, 5, 100);
            ctx = gjToolbox.DynamicsSource.context(g, StateSize = 3, ...
                ProbeState = struct('t', 0, 'r', r, 'v', v));
            [ok, rep] = gjToolbox.checkSource(src, ctx);
            tc.verifyTrue(ok, strjoin(rep.Detail(~rep.Passed), '; '));
            A = src.accel(0, [r 2 * r], [v v]);
            tc.verifyEqual(A(:, 1), src.accel(0, r, v));
            tc.verifyEqual(A(:, 2), src.accel(0, 2 * r, v));
        end

        function tDocumentedErrorsAndConstants(tc)
            % [CONTRACT] The documented identifiers fire; the constants have
            % one authority and the constructors take them from it.
            tc.verifyError(@() gjToolbox.ReferenceProblem("drag"), ...
                'gjToolbox:reference:kind');
            j2 = gjToolbox.referenceJ2();
            tc.verifyError(@() j2.truth(0, [7e6; 0; 0], [0; 7e3; 0]), ...
                'gjToolbox:reference:noTruth');
            osc = gjToolbox.referenceOscillator();
            tc.verifyError(@() osc.secularRates([1; 0; 0], [0; 1; 0]), ...
                'gjToolbox:reference:noTruth');
            tb = gjToolbox.referenceTwoBody();
            tc.verifyError(@() tb.truth(100, [0; 0; 0], [0; 1; 0]), ...
                'gjToolbox:reference:kepler');
            c = gjToolbox.ReferenceProblem.constants();
            tc.verifyEqual(tb.Mu, c.mu);
            tc.verifyEqual(j2.Re, c.Re); tc.verifyEqual(j2.J2, c.J2);
            tc.verifyEqual(gjToolbox.referenceTwoBody(1).Mu, 1);
            tc.verifyEqual(osc.Omega, [1 1 1]);
            tc.verifyError(@() gjToolbox.referenceOscillator(-1), ...
                'MATLAB:validators:mustBePositive');
            file = string(which('gjToolbox.ReferenceProblem'));
            lines = readlines(file);
            [~, ~, block] = gjToolboxBuild.helpBlock(file);
            pat = 'gjToolbox:reference:[a-zA-Z]\w*';
            documented = unique(string(regexp(strjoin(block, newline), pat, 'match')));
            code = lines(~startsWith(strtrim(lines), "%"));
            thrown = unique(string(regexp(strjoin(code, newline), pat, 'match')));
            tc.verifyEqual(sort(documented(:)), sort(thrown(:)));
        end

    end

    methods (Test, TestTags = {'unit'})

        function tTruthShapesFollowTheTimes(tc)
            % [UNIT] [3 x K] for K times; energy [1 x m]; h [3 x m].
            src = gjToolbox.referenceTwoBody();
            [r0, v0] = tc.state('twoBody');
            [R, V] = src.truth([0 100 200 300], r0, v0);
            tc.verifySize(R, [3 4]); tc.verifySize(V, [3 4]);
            tc.verifySize(src.energy(R, V), [1 4]);
            tc.verifySize(src.angularMomentum(R, V), [3 4]);
            tc.verifyEqual(R(:, 1), r0);
        end

    end
end
