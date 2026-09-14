classdef tSolution < matlab.unittest.TestCase
%TSOLUTION Tests for gjToolbox.Solution.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    a mathematical identity that must hold for all inputs
%     [CONTRACT]    the documented interface: shapes, identifiers, counts
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [PERF]        cost, in force evaluations first and seconds second
%     [REGRESSION]  frozen fixture comparison

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-09-14 22:00 UTC by Claude Fable 5.1 (Anthropic).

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
        end
    end

    methods (Test, TestTags = {'property'})

        function tRestartThenContinueEqualsOneLongRunBitForBit(tc)
            % [PROPERTY] Two-body: one day, then restart for a second day
            % and append, against two days in one run: every stored row of
            % R and V is bitwise identical and T agrees exactly (D-54: the
            % carried sums). A restart at another offset is refused.
            src = gjToolbox.referenceTwoBody();
            one = gjToolbox.propagate(gjToolbox.Dynamics(src), [0 86400], tc.R0, ...
                tc.V0, 60);
            two = one.restart([86400 172800]);
            both = one.append(two);
            long = gjToolbox.propagate(gjToolbox.Dynamics(src), [0 172800], tc.R0, ...
                tc.V0, 60);
            tc.verifyEqual(numel(both.T), numel(long.T));
            tc.verifyEqual(both.T, long.T);
            tc.verifyTrue(isequal(both.R, long.R));
            tc.verifyTrue(isequal(both.V, long.V));
            tc.verifyTrue(isequal(both.A, long.A));
            tc.verifyEqual(both.Diagnostics.forceEvals.total, ...
                long.Diagnostics.forceEvals.total - 0);        % no second startup
            tc.verifyEqual(two.Diagnostics.startupIters, 0);
            tc.verifyEqual(numel(both.Plans), 2);
            tc.verifyEqual(both.PlanOffsets, [0 86400]);
            tc.verifyError(@() one.restart([80000 90000]), ...
                'gjToolbox:solution:mismatch');
        end

        function tAppendPreservesMonotonicTimeAndContinuity(tc)
            % [PROPERTY] Appending keeps T strictly monotonic with the join
            % row counted once, eval works across the join through the
            % right plan, and a non-contiguous or discontinuous arc is
            % refused.
            src = gjToolbox.referenceTwoBody();
            a = gjToolbox.propagate(gjToolbox.Dynamics(src), [0 7200], tc.R0, ...
                tc.V0, 60);
            b = a.restart([7200 14400]);
            ab = a.append(b);
            tc.verifyTrue(all(diff(ab.T) > 0));
            tc.verifyEqual(numel(ab.T), numel(a.T) + numel(b.T) - 1);
            [r, ~] = ab.eval([3600 7200 10800]);
            [Rt, ~] = src.truth([3600 7200 10800], tc.R0, tc.V0);
            tc.verifyEqual(r.', Rt, 'AbsTol', 1e-5);
            c = gjToolbox.propagate(gjToolbox.Dynamics(src), [0 7200], tc.R0 + 1, ...
                tc.V0, 60);
            tc.verifyError(@() a.append(c), 'gjToolbox:solution:mismatch');
            opts = gjToolbox.Options(Step = 60, Epoch = 8000 / 86400);
            d = gjToolbox.propagate(gjToolbox.Dynamics(src), [0 7200], tc.R0, ...
                tc.V0, opts);
            tc.verifyError(@() a.append(d), 'gjToolbox:solution:mismatch');
        end

    end

    methods (Test, TestTags = {'unit'})

        function tStmCompositionSensitivityAndErrorsWhenAbsent(tc)
            % [UNIT] With Variational = "stm+params" on the bucketed
            % oscillator: stm(0, t) equals the STM columns at t,
            % stm(t1, t2) composes as Phi(t2) / Phi(t1), sensitivity at a
            % time inside a bucket carries that bucket's columns, after its
            % close reconstructs them through Phi and keeps them non-zero;
            % without variational columns stm and sensitivity refuse; the
            % report names every field.
            src = gjTestSupport.OscillatorSource(BucketSeconds = 900);
            opts = gjToolbox.Options(Step = 60, Variational = "stm+params");
            r0 = [1; 0.5; -0.25]; v0 = [0; 1e-3; 5e-4];
            sol = gjToolbox.propagate(gjToolbox.Dynamics(src), [0 3600], r0, v0, opts);
            map = sol.Columns;
            k = find(sol.T == 1800);
            PhiK = gjToolbox.VariationalSource.stmFromColumns(map, sol.Y.R(:, :, k), ...
                sol.Y.V(:, :, k));
            tc.verifyEqual(sol.stm(0, 1800), PhiK, 'RelTol', 1e-12);
            tc.verifyEqual(sol.stm(900, 1800), PhiK / sol.stm(0, 900), 'RelTol', 1e-10);
            S = sol.sensitivity(1000);
            tc.verifyEqual(size(S), [6 12]);
            tc.verifyEqual(find(any(S, 1)), 1:6);           % bucket 1 closed, 2 open
            S2 = sol.sensitivity(3600);
            tc.verifyEqual(find(any(S2, 1)), 1:12);
            tc.verifyEqual(numel(sol.Sensitivities), 12);
            tc.verifyEqual([sol.Sensitivities.CloseOffset], repelem(900 * (1:4), 3));
            % the closed column at its close equals the carried column then
            j = find([sol.Sensitivities.Parameter] == 4);
            kc = find(sol.T == 1800);
            slotCol = map.params(1);                       % bucket 2 was in slots 1-3
            tc.verifyEqual(sol.Sensitivities(j).S, ...
                [sol.Y.R(:, slotCol, kc); sol.Y.V(:, slotCol, kc)]);
            plain = gjToolbox.propagate(gjToolbox.Dynamics(src), [0 3600], r0, v0, 60);
            tc.verifyError(@() plain.stm(0, 1800), 'gjToolbox:solution:noStm');
            tc.verifyError(@() plain.sensitivity(1800), 'gjToolbox:solution:noStm');
            txt = sol.report();
            for key = ["order 8", "force evals", "startup", "error estimate", ...
                       "contraction", "reseeds", "events", "smoothness", "warnings", ...
                       "wall time"]
                tc.verifyTrue(contains(txt, key), key);
            end
            printed = evalc('sol.report()');
            tc.verifyEqual(string(strtrim(printed)), strtrim(txt));
        end

        function tInvariantsExportPlotAndDatetime(tc)
            % [UNIT] invariants returns the quantity and its relative
            % drift (two-body energy drifts below 1e-12); export writes a
            % .mat and a .csv that read back; plot draws three tiles; the
            % datetime of an offset is the epoch plus the offset.
            src = gjToolbox.referenceTwoBody();
            sol = gjToolbox.propagate(gjToolbox.Dynamics(src), [0 7200], tc.R0, ...
                tc.V0, 60);
            [E, drift] = sol.invariants(@(t, r, v) 0.5 * (v.' * v) - src.Mu / norm(r));
            tc.verifyEqual(numel(E), numel(sol.T));
            tc.verifyLessThan(max(abs(drift)), 1e-12);
            tmp = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            folder = tmp.Folder;
            sol.export(fullfile(folder, 'sol.mat'));
            s = load(fullfile(folder, 'sol.mat'));
            tc.verifyEqual(s.solution.R, sol.R);
            sol.export(fullfile(folder, 'sol.csv'));
            tbl = readtable(fullfile(folder, 'sol.csv'));
            tc.verifyEqual(tbl.T, sol.T);
            tc.verifyEqual(tbl.R1, sol.R(:, 1), 'RelTol', 1e-12);
            tc.verifyError(@() sol.export(fullfile(folder, 'sol.txt')), ...
                'gjToolbox:solution:export');
            set(0, 'DefaultFigureVisible', 'off');
            tc.addTeardown(@() set(0, 'DefaultFigureVisible', 'on'));
            sol.plot();
            f = gcf;
            tc.addTeardown(@() close(f));
            tc.verifyEqual(numel(findobj(f, 'Type', 'axes')), 3);
            tc.verifyEqual(seconds(sol.datetime(7200) - sol.Epoch), 7200);
        end

    end

    methods (Test, TestTags = {'contract'})

        function tImmutabilityAndGracefulErrorsUnderAReducedPolicy(tc)
            % [CONTRACT] Properties cannot be set; with OutputSelection =
            % "final" eval and stm refuse with the documented identifier
            % while Samples still hold the requested times; with "nodes"
            % eval works but stm refuses; a query outside the arc is
            % refused; the constructor checks its fields.
            src = gjToolbox.referenceTwoBody();
            optsF = gjToolbox.Options(Step = 60, OutputSelection = "final", ...
                OutputTimes = 3600, Variational = "stm");
            dyn = gjToolbox.Dynamics(gjToolbox.referenceJ2());
            solF = gjToolbox.propagate(dyn, [0 7200], tc.R0, tc.V0, optsF);
            tc.verifyEqual(numel(solF.T), 1);
            tc.verifyEqual(solF.T, 7200);
            tc.verifyEqual(solF.Samples.T, 3600);
            tc.verifyFalse(any(isnan(solF.Samples.R)));
            tc.verifyError(@() solF.eval(3600), 'gjToolbox:solution:reduced');
            tc.verifyError(@() solF.stm(0, 3600), 'gjToolbox:solution:reduced');
            optsN = gjToolbox.Options(Step = 60, OutputSelection = "nodes", ...
                Variational = "stm");
            solN = gjToolbox.propagate(gjToolbox.Dynamics(gjToolbox.referenceJ2()), ...
                [0 7200], tc.R0, tc.V0, optsN);
            tc.verifyEmpty(solN.Y);
            [r, ~] = solN.eval(3630);
            tc.verifySize(r, [1 3]);
            tc.verifyError(@() solN.stm(0, 3600), 'gjToolbox:solution:reduced');
            tc.verifyError(@() solN.eval(7201), 'gjToolbox:solution:outside');
            sol = gjToolbox.propagate(gjToolbox.Dynamics(src), [0 7200], tc.R0, ...
                tc.V0, 60);
            tc.verifyError(@() iAssign(sol), 'MATLAB:class:SetProhibited');
            tc.verifyError(@() gjToolbox.Solution(struct('T', 1)), ...
                'gjToolbox:solution:fields');
        end

        function tEveryDocumentedErrorIdentifierExists(tc)
            % [CONTRACT] Documented equals raised, both directions.
            file = string(which('gjToolbox.Solution'));
            lines = readlines(file);
            [~, ~, block] = gjToolboxBuild.helpBlock(file);
            pat = 'gjToolbox:solution:[a-zA-Z]\w*';
            documented = unique(string(regexp(strjoin(block, newline), pat, 'match')));
            code = lines(~startsWith(strtrim(lines), "%"));
            thrown = unique(string(regexp(strjoin(code, newline), pat, 'match')));
            tc.verifyEqual(sort(documented(:)), sort(thrown(:)));
        end

    end
end

function iAssign(sol)
%IASSIGN Try to change an immutable solution.
sol.T = 0;                                                         %#ok<NASGU>
end
