classdef tStartup < matlab.unittest.TestCase
%TSTARTUP Tests for gjToolbox.coreStartup.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    a mathematical identity that must hold for all inputs
%     [CONTRACT]    the documented interface: shapes, identifiers, counts
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [PERF]        cost, in force evaluations first and seconds second
%     [REGRESSION]  frozen fixture comparison

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-09-14 13:30 UTC by Claude Fable 5.1 (Anthropic).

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
            % the adapter's one-time FD warning is not under test here
            warning('off', 'gjToolbox:dynamics:fdGradient');
            tc.addTeardown(@() warning('on', 'gjToolbox:dynamics:fdGradient'));
        end
    end

    methods (Access = private)
        function [dyn, g] = prepared(~, source, h, N)
            dyn = gjToolbox.Dynamics(source);
            g = gjToolbox.Grid(0, h, N);
            span = sort([0, h * N]);
            dyn.prepare(gjToolbox.DynamicsSource.context(g, StateSize = 3, ...
                StencilSpan = [span(1) - 10 * abs(h), span(2) + 10 * abs(h)]));
        end
    end

    methods (Test, TestTags = {'unit'})

        function tOscillatorStencilMatchesTheAnalyticSolution(tc)
            % [UNIT] Order 8, h = 1 s, omega up to 3e-3: the converged
            % stencil reproduces the closed form to 1e-14 relative
            % ((h omega)^10 = 6e-26 truncation; roundoff only).
            src = gjToolbox.referenceOscillator([1e-3 2e-3 3e-3]);
            [dyn, g] = tc.prepared(src, 1, 100);
            C = gjToolbox.coeffTables(8);
            r0 = [1; -2; 0.5]; v0 = [1e-3; 2e-3; -3e-3];
            for mode = ["centred", "onesided"]
                [st, out] = gjToolbox.coreStartup(dyn, g, r0, v0, C, ...
                    struct('Mode', mode));
                [Rt, Vt] = src.truth(st.stencil.nodes * 1, r0, v0);
                tc.verifyEqual(squeeze(st.stencil.R), Rt, 'RelTol', 1e-14);
                tc.verifyEqual(squeeze(st.stencil.V), Vt, 'RelTol', 1e-14);
                tc.verifyLessThanOrEqual(out.residual, 8 * eps);
                tc.verifyEqual(st.node, st.stencil.nodes(end));
                tc.verifyEqual(st.r, st.stencil.R(:, :, end));   % the newest node
                tc.verifyEqual(reshape(st.A(:, st.head), 3, 1), ...
                    st.stencil.A(:, :, end));
            end
        end

        function tNegativeStepMirrorsTheStencil(tc)
            % [UNIT] h = -60 s on two-body: the stencil nodes run backwards
            % in time and the states match the Kepler truth at those times
            % (1e-11 relative: order-8 truncation at h omega = 0.07 is
            % (0.07)^10 ~ 3e-12).
            src = gjToolbox.referenceTwoBody();
            [dyn, g] = tc.prepared(src, -60, 100);
            C = gjToolbox.coeffTables(8);
            [st, ~] = gjToolbox.coreStartup(dyn, g, tc.R0, tc.V0, C, ...
                struct('Mode', "centred"));
            times = st.stencil.nodes * (-60);
            tc.verifyEqual(st.stencil.nodes, -4:4);
            [Rt, ~] = src.truth(times, tc.R0, tc.V0);
            tc.verifyEqual(squeeze(st.stencil.R), Rt, 'RelTol', 1e-11);
            tc.verifyEqual(st.h, -60);
        end

    end

    methods (Test, TestTags = {'property'})

        function tCentredAndOnesidedAgreeToTheDocumentedCost(tc)
            % [PROPERTY] On two-body at h = 60 s both modes reproduce the
            % truth at the shared nodes 0..4; the one-sided stencil loses
            % at most one digit against the centred one (its error is at
            % most 10x, and both are below 1e-9 relative).
            src = gjToolbox.referenceTwoBody();
            [dyn, g] = tc.prepared(src, 60, 100);
            C = gjToolbox.coeffTables(8);
            [c, ~] = gjToolbox.coreStartup(dyn, g, tc.R0, tc.V0, C, ...
                struct('Mode', "centred"));
            [o, ~] = gjToolbox.coreStartup(dyn, g, tc.R0, tc.V0, C, ...
                struct('Mode', "onesided"));
            shared = 0:4;
            [Rt, ~] = src.truth(shared * 60, tc.R0, tc.V0);
            ic = ismember(c.stencil.nodes, shared);
            io = ismember(o.stencil.nodes, shared);
            ec = max(vecnorm(squeeze(c.stencil.R(:, 1, ic)) - Rt)) / norm(tc.R0);
            eo = max(vecnorm(squeeze(o.stencil.R(:, 1, io)) - Rt)) / norm(tc.R0);
            fprintf(['    startup two-body h = 60: centred %.2e, onesided %.2e ' ...
                'relative\n'], ec, eo);
            tc.verifyLessThan(ec, 1e-9);
            tc.verifyLessThan(eo, 1e-9);
            tc.verifyLessThan(eo, 10 * max(ec, 1e-15));
        end

        function tBothGuessesReachTheSameFixedPoint(tc)
            % [PROPERTY] The iteration is a contraction with one fixed
            % point: the Taylor and RK4 first guesses converge to the same
            % stencil to 1e-13 relative (roundoff of the iteration).
            src = gjToolbox.referenceJ2();
            [dyn, g] = tc.prepared(src, 60, 100);
            C = gjToolbox.coeffTables(8);
            [a, oa] = gjToolbox.coreStartup(dyn, g, tc.R0, tc.V0, C, ...
                struct('Mode', "centred", 'Guess', "taylor"));
            [b, ob] = gjToolbox.coreStartup(dyn, g, tc.R0, tc.V0, C, ...
                struct('Mode', "centred", 'Guess', "rk4"));
            tc.verifyEqual(a.stencil.R, b.stencil.R, 'RelTol', 1e-13);
            tc.verifyEqual(a.s, b.s, 'RelTol', 1e-13);
            tc.verifyEqual(a.S, b.S, 'RelTol', 1e-13);
            fprintf(['    startup guesses at order 8: taylor %d evals (%d it), ' ...
                'rk4 %d evals (%d it)\n'], oa.evals, oa.iterations, ob.evals, ...
                ob.iterations);
        end

    end

    methods (Test, TestTags = {'contract'})

        function tNonConvergenceIsAnError(tc)
            % [CONTRACT] h omega = 3 is far beyond the stability limit: the
            % iteration does not contract and the documented error names
            % the residual, the iterations and the evaluations.
            src = gjToolbox.referenceOscillator(1e-3);
            [dyn, g] = tc.prepared(src, 3000, 10);
            C = gjToolbox.coeffTables(8);
            e = iCatch(@() gjToolbox.coreStartup(dyn, g, [1; 0; 0], [0; 1e-3; 0], C, ...
                struct('Mode', "centred")));
            tc.verifyEqual(e.identifier, 'gjToolbox:startup:noConvergence');
            tc.verifySubstring(e.message, 'iterations');
            tc.verifySubstring(e.message, 'evaluations');
        end

        function tForceModelIsNeverCalledOutsideTheStencilSpan(tc)
            % [CONTRACT] A recording mock: centred evaluates only within
            % [-half h, top h], one-sided never before t0; the budget's
            % startup phase equals the reported evaluations.
            C = gjToolbox.coeffTables(8);
            for mode = ["centred", "onesided"]
                log = gjTestSupport.CallLog();
                dyn = gjToolbox.Dynamics(gjTestSupport.RecordingSource(log));
                g = gjToolbox.Grid(0, 5, 100);
                dyn.prepare(gjToolbox.DynamicsSource.context(g, StateSize = 3, ...
                    StencilSpan = [-20 500]));
                [~, out] = gjToolbox.coreStartup(dyn, g, tc.R0, tc.V0, C, ...
                    struct('Mode', mode));
                if mode == "centred"
                    tc.verifyGreaterThanOrEqual(min(log.T), -20);
                    tc.verifyLessThanOrEqual(max(log.T), 20);
                else
                    tc.verifyGreaterThanOrEqual(min(log.T), 0);
                    tc.verifyLessThanOrEqual(max(log.T), 40);
                end
                tc.verifyEqual(dyn.Budget.byPhase.startup, out.evals);
                tc.verifyEqual(numel(log.T), out.evals);
                tc.verifyTrue(all(log.Columns == 1));
            end
        end

        function tSeededModeAndTheDocumentedErrors(tc)
            % [CONTRACT] A seed taken from a converged one-sided stencil
            % reproduces its sums; a wrong seed, a wrong mode and a
            % non-finite force are the documented errors.
            src = gjToolbox.referenceTwoBody();
            [dyn, g] = tc.prepared(src, 60, 100);
            C = gjToolbox.coeffTables(8);
            [o, ~] = gjToolbox.coreStartup(dyn, g, tc.R0, tc.V0, C, ...
                struct('Mode', "onesided"));
            seed = struct('R', o.stencil.R, 'V', o.stencil.V);
            [s, out] = gjToolbox.coreStartup(dyn, g, tc.R0, tc.V0, C, ...
                struct('Mode', "seeded", 'Seed', seed));
            tc.verifyEqual(out.iterations, 0);
            tc.verifyEqual(out.evals, 9);
            tc.verifyEqual(s.s, o.s, 'RelTol', 1e-14);
            tc.verifyEqual(s.S, o.S, 'RelTol', 1e-14);
            tc.verifyEqual(s.A, o.A);
            tc.verifyError(@() gjToolbox.coreStartup(dyn, g, tc.R0, tc.V0, C, ...
                struct('Mode', "seeded")), 'gjToolbox:startup:seed');
            tc.verifyError(@() gjToolbox.coreStartup(dyn, g, tc.R0, tc.V0, C, ...
                struct('Mode', "seeded", 'Seed', struct('R', 1, 'V', 1))), ...
                'gjToolbox:startup:seed');
            tc.verifyError(@() gjToolbox.coreStartup(dyn, g, tc.R0, tc.V0, C, ...
                struct('Mode', "sideways")), 'gjToolbox:startup:mode');
            tc.verifyError(@() gjToolbox.coreStartup(dyn, g, tc.R0, tc.V0, C, ...
                struct('Guess', "ode45")), 'gjToolbox:startup:mode');
            bad = gjToolbox.Dynamics(gjToolbox.FunctionHandleSource( ...
                @(t, r, v) r * NaN, Vectorized = true));
            bad.prepare(gjToolbox.DynamicsSource.context(g, StateSize = 3, ...
                StencilSpan = [-600 6000]));
            tc.verifyError(@() gjToolbox.coreStartup(bad, g, tc.R0, tc.V0, C, ...
                struct()), 'gjToolbox:startup:nonFinite');
        end

        function tEveryDocumentedErrorIdentifierExists(tc)
            % [CONTRACT] Documented equals raised, both directions.
            file = string(which('gjToolbox.coreStartup'));
            lines = readlines(file);
            [~, ~, block] = gjToolboxBuild.helpBlock(file);
            pat = 'gjToolbox:startup:[a-zA-Z]\w*';
            documented = unique(string(regexp(strjoin(block, newline), pat, 'match')));
            code = lines(~startsWith(strtrim(lines), "%"));
            thrown = unique(string(regexp(strjoin(code, newline), pat, 'match')));
            tc.verifyEqual(sort(documented(:)), sort(thrown(:)));
        end

    end

    methods (Test, TestTags = {'perf'})

        function tEvaluationCountAtOrderEightIsASmallMultipleOfTheStencil(tc)
            % [PERF] Force evaluations of an order-8 centred startup on
            % two-body at h = 60 s: budget 8 M = 72 (v1.8 spent hundreds);
            % measured 57 with the Taylor guess (6 iterations), printed.
            src = gjToolbox.referenceTwoBody();
            [dyn, g] = tc.prepared(src, 60, 100);
            C = gjToolbox.coeffTables(8);
            [~, out] = gjToolbox.coreStartup(dyn, g, tc.R0, tc.V0, C, ...
                struct('Mode', "centred"));
            fprintf(['    order-8 centred startup: %d force evaluations, %d ' ...
                'iterations\n'], out.evals, out.iterations);
            tc.verifyLessThanOrEqual(out.evals, 8 * C.M);
        end

    end
end

% -------------------------------------------------------------------------
function e = iCatch(f)
%ICATCH The error f raises, or [].
e = [];
try
    f();
catch e
end
end
