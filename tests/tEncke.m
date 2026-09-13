classdef tEncke < matlab.unittest.TestCase
%TENCKE Tests for gjToolbox.modelEncke and gjToolbox.EnckeSource.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    a mathematical identity that must hold for all inputs
%     [CONTRACT]    the documented interface: shapes, identifiers, counts
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [PERF]        cost, in force evaluations first and seconds second
%     [REGRESSION]  frozen fixture comparison
%   Integrations use the in-test RK4 stepper (decision D-38).

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-09-14 11:30 UTC by Claude Fable 5.1 (Anthropic).

    properties
        R0 = [7e6; 0; 0]
        V0 = [0; 6.5e3; 3.8e3]        % i ~ 30 deg, near-circular LEO
        Mu = gjToolbox.ReferenceProblem.constants().mu
    end

    methods (TestClassSetup)
        function addRepoToPath(tc)
            root = fileparts(fileparts(mfilename('fullpath')));
            tc.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                {fullfile(root, 'toolbox'), fullfile(root, 'tools'), ...
                 fullfile(root, 'tests')}));
        end
    end

    methods (Access = private)
        function dyn = cowell(~, spanSeconds, h)
            dyn = gjToolbox.Dynamics(gjToolbox.referenceJ2());
            g = gjToolbox.Grid(0, h, Span = spanSeconds);
            dyn.prepare(gjToolbox.DynamicsSource.context(g, StateSize = 3));
        end
        function edyn = encke(tc, spanSeconds, h, threshold)
            inner = gjToolbox.Dynamics(gjToolbox.referenceJ2());
            edyn = gjToolbox.modelEncke(inner, tc.Mu, Threshold = threshold);
            g = gjToolbox.Grid(0, h, Span = spanSeconds);
            edyn.prepare(gjToolbox.DynamicsSource.context(g, StateSize = 3));
            edyn.swapSource(edyn.Source.osculate(0, tc.R0, tc.V0));
        end
        function [R, V, restarts] = runEncke(tc, spanSeconds, h, threshold)
            % totals at the end of an Encke integration
            edyn = tc.encke(spanSeconds, h, threshold);
            N = round(spanSeconds / h);
            z = zeros(3, 1);
            [D, Dd, ~, restarts] = gjTestSupport.rk4(edyn, 0, z, z, h, N);
            [R, V] = edyn.Source.total(spanSeconds, D(:, :, end), Dd(:, :, end));
        end
    end

    methods (Test, TestTags = {'property'})

        function tFqIsAccurateDownToTinyQ(tc)
            % [PROPERTY] f(q) = (1 + q)^(3/2) - 1: the closed form agrees
            % with the direct expression where the latter is accurate (q >=
            % 1e-4, relative 1e-11: the direct form loses log10(1/q)
            % digits, 4 of 16 at q = 1e-4) and with the series 1.5 q +
            % 0.375 q^2 - 0.0625 q^3 for q <= 1e-6 (relative 1e-12, the
            % q^4 term), down to q = 1e-16 where the direct form returns
            % exactly 0.
            q = logspace(-4, 0, 9);
            tc.verifyEqual(gjToolbox.EnckeSource.fq(q), (1 + q).^1.5 - 1, ...
                'RelTol', 1e-11);
            q = logspace(-16, -6, 11);
            series = 1.5 * q + 0.375 * q.^2 - 0.0625 * q.^3;
            tc.verifyEqual(gjToolbox.EnckeSource.fq(q), series, 'RelTol', 1e-12);
            tc.verifyEqual((1 + 1e-16)^1.5 - 1, 0);              % the cancellation
            tc.verifyEqual(gjToolbox.EnckeSource.fq(-1e-3), (1 - 1e-3)^1.5 - 1, ...
                'RelTol', 1e-11);
        end

        function tEnckeAndCowellAgree(tc)
            % [PROPERTY] Over 1800 s at h = 30 s both formulations are
            % within their own accuracies of a fine reference (RK4 Cowell
            % at h = 1 s, error ~1e-6 m): Cowell's global RK4 error is ~
            % N (h omega)^4 |r| ~ 60 * (30 * 1.1e-3)^4 * 7e6 = 0.5 m, so
            % Cowell must be within 5 m and Encke within 0.05 m.
            span = 1800;
            ref = tc.cowell(span, 1);
            [Rr, ~] = gjTestSupport.rk4(ref, 0, tc.R0, tc.V0, 1, span);
            cow = tc.cowell(span, 30);
            [Rc, ~] = gjTestSupport.rk4(cow, 0, tc.R0, tc.V0, 30, span / 30);
            [Re, ~, restarts] = tc.runEncke(span, 30, 1e-3);
            ec = norm(Rc(:, 1, end) - Rr(:, 1, end));
            ee = norm(Re - Rr(:, 1, end));
            fprintf(['    Encke vs Cowell, 1800 s at h = 30 s: Cowell %.3g m, ' ...
                'Encke %.3g m, %d rectifications\n'], ec, ee, restarts);
            tc.verifyLessThan(ec, 5);
            tc.verifyLessThan(ee, 0.05);
        end

    end

    methods (Test, TestTags = {'precision'})

        function tEnckeBeatsCowellTenfoldOnAJ2Day(tc)
            % [PRECISION] One day of J2 LEO at h = 60 s: the Encke error
            % against a fine reference (RK4 Cowell, h = 2 s, ~1e-4 m) must
            % be at least 10x smaller than Cowell's at the same h (the L3.4
            % acceptance figure); the gain is printed and recorded.
            span = 86400;
            ref = tc.cowell(span, 2);
            [Rr, ~] = gjTestSupport.rk4(ref, 0, tc.R0, tc.V0, 2, span / 2);
            cow = tc.cowell(span, 60);
            [Rc, ~] = gjTestSupport.rk4(cow, 0, tc.R0, tc.V0, 60, span / 60);
            [Re, ~, restarts] = tc.runEncke(span, 60, 1e-3);
            ec = norm(Rc(:, 1, end) - Rr(:, 1, end));
            ee = norm(Re - Rr(:, 1, end));
            fprintf(['    J2 day at h = 60 s: Cowell %.3g m, Encke %.3g m, ' ...
                'gain %.0fx, %d rectifications\n'], ec, ee, ec / ee, restarts);
            tc.verifyGreaterThan(ec / ee, 10);
        end

    end

    methods (Test, TestTags = {'unit'})

        function tRectificationTriggersAndKeepsTheTotal(tc)
            % [UNIT] A tiny threshold forces many rectifications; the total
            % state agrees with a run that never rectifies to the
            % truncation-error level (both are Encke at h = 30 s over 1800
            % s: 1e-2 m), and rectify itself re-osculates at the current
            % total and zeroes column 1.
            [Ra, ~, na] = tc.runEncke(1800, 30, 1e-7);
            [Rb, ~, nb] = tc.runEncke(1800, 30, 10);
            tc.verifyGreaterThan(na, 5);
            tc.verifyEqual(nb, 0);
            tc.verifyEqual(Ra, Rb, 'AbsTol', 1e-2);
            e = tc.encke(600, 5, 1e-3);
            d = [10; -20; 30]; dd = [0.1; 0.2; 0.3];
            [rr, vr] = e.Source.reference(100);
            [s2, D2, Dd2] = e.Source.rectify(100, [d, d], [dd, dd]);
            tc.verifyEqual(s2.RefEpoch, 100);
            tc.verifyEqual(s2.RefR, rr + d); tc.verifyEqual(s2.RefV, vr + dd);
            tc.verifyEqual(D2(:, 1), zeros(3, 1));
            tc.verifyEqual(Dd2(:, 1), zeros(3, 1));
            tc.verifyEqual(D2(:, 2), d);                    % other columns untouched
            [rt, ~] = s2.total(100, D2, Dd2);
            tc.verifyEqual(rt(:, 1), rr + d);
            tc.verifyFalse(e.needsRestart(100, [0; 0; 0], [0; 0; 0]));
            tc.verifyTrue(e.needsRestart(100, [8e3; 0; 0], [0; 0; 0]));
        end

    end

    methods (Test, TestTags = {'contract'})

        function tWrapperContractAndReference(tc)
            % [CONTRACT] noReference before osculate, notPrepared before
            % prepare, the gradient is the total gradient at the total
            % state, swapSource refuses the wrong class and an unprepared
            % copy, the budget is shared, mu is validated.
            dyn = gjToolbox.Dynamics(gjToolbox.referenceJ2());
            edyn = gjToolbox.modelEncke(dyn, tc.Mu);
            tc.verifyTrue(edyn.Budget == dyn.Budget);
            z = zeros(3, 1);
            src = edyn.Source;
            tc.verifyError(@() edyn.accel(0, z, z), 'gjToolbox:dynamics:notPrepared');
            tc.verifyError(@() src.accel(0, z, z), 'gjToolbox:encke:notPrepared');
            g = gjToolbox.Grid(0, 5, 100);
            edyn.prepare(gjToolbox.DynamicsSource.context(g, StateSize = 3));
            src = edyn.Source;
            tc.verifyError(@() edyn.accel(0, z, z), 'gjToolbox:encke:noReference');
            tc.verifyError(@() src.total(0, z, z), 'gjToolbox:encke:noReference');
            tc.verifyError(@() edyn.swapSource(gjToolbox.referenceJ2()), ...
                'gjToolbox:dynamics:swapSource');
            tc.verifyError(@() edyn.swapSource(gjToolbox.EnckeSource(dyn, tc.Mu)), ...
                'gjToolbox:dynamics:swapSource');
            edyn.swapSource(edyn.Source.osculate(0, tc.R0, tc.V0));
            a = edyn.accel(0, z, z);
            j2only = gjToolbox.referenceJ2().accel(0, tc.R0, tc.V0) ...
                + tc.Mu * tc.R0 / norm(tc.R0)^3;
            tc.verifyEqual(a, j2only, 'AbsTol', 1e-14 * tc.Mu / norm(tc.R0)^2);
            d = [100; 0; 0];
            [Gr, Gv, Gp] = edyn.gradient(50, d, z);
            [rr, vr] = edyn.Source.reference(50);
            [Gr2, Gv2, Gp2] = dyn.gradient(50, rr + d, vr);
            tc.verifyEqual(Gr, Gr2); tc.verifyEqual(Gv, Gv2); tc.verifyEqual(Gp, Gp2);
            tc.verifyTrue(edyn.HasGradient);
            tc.verifyError(@() gjToolbox.modelEncke(dyn, -1), ...
                'MATLAB:validators:mustBePositive');
            tc.verifyEqual(edyn.Source.Threshold, 1e-3);
        end

        function tEveryDocumentedErrorIdentifierExists(tc)
            % [CONTRACT] Documented equals raised, both directions.
            file = string(which('gjToolbox.EnckeSource'));
            lines = readlines(file);
            [~, ~, block] = gjToolboxBuild.helpBlock(file);
            pat = 'gjToolbox:encke:[a-zA-Z]\w*';
            documented = unique(string(regexp(strjoin(block, newline), pat, 'match')));
            code = lines(~startsWith(strtrim(lines), "%"));
            thrown = unique(string(regexp(strjoin(code, newline), pat, 'match')));
            tc.verifyEqual(sort(documented(:)), sort(thrown(:)));
        end

    end
end
