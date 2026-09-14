classdef tReseed < matlab.unittest.TestCase
%TRESEED Tests for gjToolbox.coreReseed.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    a mathematical identity that must hold for all inputs
%     [CONTRACT]    the documented interface: shapes, identifiers, counts
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [PERF]        cost, in force evaluations first and seconds second
%     [REGRESSION]  frozen fixture comparison

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-09-14 17:30 UTC by Claude Fable 5.1 (Anthropic).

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
        function [dyn, g] = prepared(~, source, h, N)
            dyn = gjToolbox.Dynamics(source);
            g = gjToolbox.Grid(0, h, N);
            dyn.prepare(gjToolbox.DynamicsSource.context(g, StateSize = 3, ...
                StencilSpan = [-20 * abs(h), (N + 20) * abs(h)]));
        end
        function [st, hist] = integrated(~, dyn, g, r0, v0, C, N)
            [st, ~] = gjToolbox.coreStartup(dyn, g, r0, v0, C, struct('Mode', ...
                "centred"));
            stn = st.stencil;                       % coreStep drops the field
            keep = stn.nodes >= 0;
            [st, out] = gjToolbox.coreStep(dyn, g, st, C, struct('StopNode', N));
            hist = struct('nodes', [stn.nodes(keep), out.nodes], ...
                'R', cat(3, stn.R(:, :, keep), out.R), ...
                'V', cat(3, stn.V(:, :, keep), out.V), ...
                'A', cat(3, stn.A(:, :, keep), out.A), 'h', g.Step);
        end
    end

    methods (Test, TestTags = {'property'})

        function tInterpolateAcrossAStepChangeLosesNoAccuracy(tc)
            % [PROPERTY] Two-body, order 8: 600 s at h = 60 then refined to
            % h = 30 for another 600 s, against the truth; the error at the
            % end is within 2x of the same arc integrated at h = 30 from
            % the start (the L4.7 figure). Refinement uses the state's own
            % window; coarsening (h = 30 -> 60) uses the history and is
            % checked the same way.
            src = gjToolbox.referenceTwoBody();
            C = gjToolbox.coeffTables(8);
            % reference: all at h = 30
            [dF, gF] = tc.prepared(src, 30, 40);
            [stF, ~] = tc.integrated(dF, gF, tc.R0, tc.V0, C, 40);
            [Rt, ~] = src.truth(1200, tc.R0, tc.V0);
            eFine = norm(stF.r - Rt);
            % refine: h = 60 to node 10, then h = 30
            [dC, gC] = tc.prepared(src, 60, 10);
            [stC, ~] = tc.integrated(dC, gC, tc.R0, tc.V0, C, 10);
            gR = gjToolbox.Grid(0, 30, 40);
            [stR, out] = gjToolbox.coreReseed(stC, gR, dC, C, "interpolate", ...
                StartNode = 20);
            tc.verifyEqual(out.evals, 9);
            tc.verifyEqual(stR.node, 20);
            tc.verifyEqual(stR.h, 30);
            [stR, ~] = gjToolbox.coreStep(dC, gR, stR, C, struct('StopNode', 40));
            eRefine = norm(stR.r - Rt);
            % coarsen: h = 30 to node 20, then h = 60 with the history
            [stH, hist] = tc.integrated(dF, gF, tc.R0, tc.V0, C, 20);
            gW = gjToolbox.Grid(0, 60, 20);
            tc.verifyError(@() gjToolbox.coreReseed(stH, gW, dF, C, "interpolate", ...
                StartNode = 10), 'gjToolbox:reseed:coarsening');
            [stW, outW] = gjToolbox.coreReseed(stH, gW, dF, C, "interpolate", ...
                StartNode = 10, History = hist);
            tc.verifyEqual(outW.evals, 9);
            [stW, ~] = gjToolbox.coreStep(dF, gW, stW, C, struct('StopNode', 20));
            eCoarse = norm(stW.r - Rt);
            fprintf(['    reseed interpolate: fine %.3g m, refined %.3g m, ' ...
                'coarsened %.3g m\n'], eFine, eRefine, eCoarse);
            tc.verifyLessThan(eRefine, 2 * max(eFine, 1e-6));
            % the coarse leg itself is the h = 60 truncation; bound it by a
            % pure h = 60 run over the same arc
            [dS, gS] = tc.prepared(src, 60, 20);
            [stS, ~] = tc.integrated(dS, gS, tc.R0, tc.V0, C, 20);
            tc.verifyLessThan(eCoarse, 2 * max(norm(stS.r - Rt), 1e-6));
        end

        function tRestartRecoversFullOrderAtADiscontinuity(tc)
            % [PROPERTY] A 1e-5 m/s^2 step in the acceleration at the
            % boundary t = 600 s (node 10 at h = 60), switched SIDE-AWARE
            % by the test between the legs the way the L5 driver switches
            % segment models (a time test inside the force would put the
            % jump into the boundary node's own corrector, on the wrong
            % side): "restart" there keeps the error against an RK4
            % reference (h = 1 s, the same two legs) at the smooth-arc
            % level (h = 60 truncation, ~1e-4 m over 1200 s), while
            % "carry" across the same discontinuity is at least 10x worse -
            % both asserted, so the test records why the two modes exist.
            side = containers.Map({'jump'}, ...
                {0});         % a handle the closure reads live
            step = @(t, r, v) -3.986004418e14 * r ./ vecnorm(r).^3 + ...
                1e-5 * [1; 0; 0] * side('jump') * ones(1, size(r, 2));
            src = gjToolbox.FunctionHandleSource(step, Vectorized = true);
            C = gjToolbox.coeffTables(8);
            [dyn, g] = tc.prepared(src, 60, 30);
            [st, ~] = tc.integrated(dyn, g, tc.R0, tc.V0, C, 10);
            [Rl, Vl] = gjTestSupport.rk4(dyn, 0, tc.R0, tc.V0, 1, 600);
            side('jump') = 1;
            [Rf, ~] = gjTestSupport.rk4(dyn, 600, Rl(:, 1, end), Vl(:, 1, end), 1, ...
                1200);
            ref = Rf(:, 1, end);
            [stRs, out] = gjToolbox.coreReseed(st, g, dyn, C, "restart");
            tc.verifyEqual(out.stencil, 10:18);
            [stRs, ~] = gjToolbox.coreStep(dyn, g, stRs, C, struct('StopNode', 30));
            eRestart = norm(stRs.r - ref);
            [stI, ~] = gjToolbox.coreReseed(st, g, dyn, C, "carry");
            [stI, ~] = gjToolbox.coreStep(dyn, g, stI, C, struct('StopNode', 30));
            eAcross = norm(stI.r - ref);
            fprintf(['    discontinuity at node 10: restart %.3g m, stepping ' ...
                'across %.3g m\n'], ...
                eRestart, eAcross);
            tc.verifyLessThan(eRestart, 1e-3);
            tc.verifyGreaterThan(eAcross, 10 * eRestart);
        end

        function tVariationalColumnsSurviveARestart(tc)
            % [PROPERTY] With Phi columns carried (modelVariational), a
            % restart keeps the state transition matrix continuous: Phi at
            % the node after the boundary from the restarted table equals
            % Phi from an uninterrupted integration to 1e-9 relative (the
            % restart's one-sided startup error against the centred
            % integration).
            dyn0 = gjToolbox.Dynamics(gjToolbox.referenceJ2());
            g = gjToolbox.Grid(0, 60, 40);
            dyn0.prepare(gjToolbox.DynamicsSource.context(g, StateSize = 3, ...
                StencilSpan = [-1200, 3600]));
            [vdyn, map] = gjToolbox.modelVariational(dyn0, "stm");
            vdyn.prepare(gjToolbox.DynamicsSource.context(g, StateSize = 3, ...
                MaxColumns = map.m, StencilSpan = [-1200, 3600]));
            C = gjToolbox.coeffTables(8);
            [R0, V0] = gjToolbox.VariationalSource.initialColumns(map, tc.R0, tc.V0);
            [st, ~] = gjToolbox.coreStartup(vdyn, g, R0, V0, C, struct('Mode', ...
                "centred"));
            [stA, ~] = gjToolbox.coreStep(vdyn, g, st, C, struct('StopNode', 30));
            [stB, ~] = gjToolbox.coreStep(vdyn, g, st, C, struct('StopNode', 15));
            [stB, outB] = gjToolbox.coreReseed(stB, g, vdyn, C, "restart");
            tc.verifyEqual(size(stB.r), [3 7]);
            tc.verifyEqual(outB.node, 23);
            [stB, ~] = gjToolbox.coreStep(vdyn, g, stB, C, struct('StopNode', 30));
            PhiA = gjToolbox.VariationalSource.stmFromColumns(map, stA.r, stA.v);
            PhiB = gjToolbox.VariationalSource.stmFromColumns(map, stB.r, stB.v);
            tc.verifyEqual(PhiB, PhiA, 'AbsTol', 1e-9 * norm(PhiA));
            tc.verifyNotEqual(PhiB, eye(6));
        end

    end

    methods (Test, TestTags = {'contract'})

        function tModesErrorsAndCarry(tc)
            % [CONTRACT] The documented errors; "carry" changes nothing but
            % the node and preserves the sums bitwise; the outputs name
            % what was done.
            src = gjToolbox.referenceTwoBody();
            C = gjToolbox.coeffTables(8);
            [dyn, g] = tc.prepared(src, 60, 20);
            [st, ~] = tc.integrated(dyn, g, tc.R0, tc.V0, C, 10);
            tc.verifyError(@() gjToolbox.coreReseed(st, g, dyn, C, "guess"), ...
                'gjToolbox:reseed:modeRequired');
            tc.verifyError(@() gjToolbox.coreReseed(st, g, dyn, ...
                gjToolbox.coeffTables(6), ...
                "carry"), 'gjToolbox:reseed:order');
            g2 = gjToolbox.Grid(0, 30, 40);
            tc.verifyError(@() gjToolbox.coreReseed(st, g2, dyn, C, "carry"), ...
                'gjToolbox:reseed:carry');
            [stC, out] = gjToolbox.coreReseed(st, g, dyn, C, "carry", StartNode = 10);
            tc.verifyEqual(out.evals, 0);
            tc.verifyEqual(out.sums, "preserved");
            tc.verifyEqual(stC.s, st.s); tc.verifyEqual(stC.S, st.S);
            tc.verifyEqual(stC.A, st.A);
            tc.verifyEqual(dyn.Budget.byPhase.startup, 57);      % nothing added
            [~, outR] = gjToolbox.coreReseed(st, g, dyn, C, "restart");
            tc.verifyEqual(outR.sums, "recomputed");
            tc.verifyEqual(outR.mode, "restart");
            tc.verifyGreaterThan(outR.evals, 9);
        end

        function tEveryDocumentedErrorIdentifierExists(tc)
            % [CONTRACT] Documented equals raised, both directions.
            file = string(which('gjToolbox.coreReseed'));
            lines = readlines(file);
            [~, ~, block] = gjToolboxBuild.helpBlock(file);
            pat = 'gjToolbox:reseed:[a-zA-Z]\w*';
            documented = unique(string(regexp(strjoin(block, newline), pat, 'match')));
            code = lines(~startsWith(strtrim(lines), "%"));
            thrown = unique(string(regexp(strjoin(code, newline), pat, 'match')));
            tc.verifyEqual(sort(documented(:)), sort(thrown(:)));
        end

    end

    methods (Test, TestTags = {'perf'})

        function tInterpolateCostsExactlyOrderPlusOne(tc)
            % [PERF] "interpolate" spends exactly M = order + 1 force
            % evaluations (the seeded startup's), for orders 4, 8 and 12;
            % the restart overhead of a day with 15-minute buckets is
            % printed: 96 one-sided startups against the PECE base cost
            % (the L4.7 acceptance asks for under 15 %).
            src = gjToolbox.referenceTwoBody();
            for order = [4 8 12]
                C = gjToolbox.coeffTables(order);
                [dyn, g] = tc.prepared(src, 60, 20);
                [st, ~] = tc.integrated(dyn, g, tc.R0, tc.V0, C, 10);
                n0 = dyn.Budget.total;
                gR = gjToolbox.Grid(0, 30, 40);
                [~, out] = gjToolbox.coreReseed(st, gR, dyn, C, "interpolate", ...
                    StartNode = 20);
                tc.verifyEqual(out.evals, order + 1, sprintf('order %d', order));
                tc.verifyEqual(dyn.Budget.total - n0, order + 1);
            end
            C = gjToolbox.coeffTables(8);
            [dyn, g] = tc.prepared(src, 5, 200);
            [st, ~] = tc.integrated(dyn, g, tc.R0, tc.V0, C, 10);
            [~, out] = gjToolbox.coreReseed(st, g, dyn, C, "restart");
            overhead = 96 * out.evals / (2 * 17280);
            fprintf(['    restart at h = 5 s: %d evaluations; 96 buckets a day = ' ...
                '%.1f %% of the PECE base cost\n'], out.evals, 100 * overhead);
            tc.verifyLessThan(overhead, 0.15);
        end

    end
end
