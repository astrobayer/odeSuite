classdef tGjSelectStep < matlab.unittest.TestCase
%TGJSELECTSTEP Tests for gjToolbox.selectStep.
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

        function tRecommendedStepMeetsTheTargetWithinAFactorOfThree(tc)
            % [PROPERTY] Two-body, one day, target 1e-3 m at order 8: the
            % recommended step, actually run, ends within 3 x the target of
            % the Kepler truth (the L6.4 figure), and the table's predicted
            % error for that row is printed beside the achieved one.
            src = gjToolbox.referenceTwoBody();
            dyn = gjToolbox.Dynamics(src);
            target = 1e-3;
            [tbl, info] = gjToolbox.selectStep(dyn, [0 86400], tc.R0, tc.V0, target, ...
                Orders = 8);
            row = tbl(tbl.Recommended, :);
            tc.assertEqual(height(row), 1);
            sol = gjToolbox.propagate(gjToolbox.Dynamics(src), [0 86400], tc.R0, ...
                tc.V0, ...
                gjToolbox.Options(Step = row.Step, Order = 8, ...
                    OutputSelection = "final"));
            [Rt, ~] = src.truth(86400, tc.R0, tc.V0);
            achieved = norm(sol.R(end, :).' - Rt);
            fprintf(['    selectStep: order 8, h = %.4g s (q = %.2f), predicted ' ...
                '%.3g m, achieved %.3g m, target %.3g m; probe %d evals (%.1f %% ' ...
                'of the run)\n'], row.Step, row.Exponent, row.PredictedError, ...
                achieved, target, info.ProbeEvals, 100 * info.ProbeFraction);
            tc.verifyLessThan(achieved, 3 * target);
            tc.verifyEqual(info.Period, 2 * pi * sqrt(norm(tc.R0)^3 / src.Mu), ...
                'RelTol', 1e-9);
        end

    end

    methods (Test, TestTags = {'unit'})

        function tTableIsSortedCompleteAndFlagsExcessiveSteps(tc)
            % [UNIT] With explicit candidate steps every (order, step) pair
            % appears, the table is sorted by cost, the columns are the
            % documented ten, steps beyond the probe are flagged as
            % extrapolated, a 900 s step on LEO is unstable (h omega ~ 1,
            % although its extrapolated contraction is only 0.16 -
            % measured, the reason Stable carries both bounds), and an
            % unreachable target warns.
            dyn = gjToolbox.Dynamics(gjToolbox.referenceTwoBody());
            [tbl, info] = gjToolbox.selectStep(dyn, [0 86400], tc.R0, tc.V0, 1e-3, ...
                Orders = [6 8], Steps = [30 900]);
            tc.verifyEqual(height(tbl), 4);
            tc.verifyEqual(tbl.Properties.VariableNames, {'Order', 'Step', ...
                'PredictedError', 'ForceEvals', 'Contraction', 'Stable', ...
                    'Extrapolated', ...
                'Exponent', 'ProbeError', 'Recommended'});
            tc.verifyTrue(issorted(tbl.ForceEvals));
            tc.verifyEqual(sortrows([tbl.Order, tbl.Step]), [6 30; 6 900; 8 30; 8 900]);
            big = tbl(tbl.Step == 900, :);
            tc.verifyTrue(all(big.Extrapolated));
            tc.verifyTrue(all(~big.Stable));
            tc.verifyTrue(all(big.Contraction < 0.5));       % it is h omega that fails
            tc.verifyTrue(all(big.Step * 2 * pi / info.Period > 0.5));
            tc.verifyTrue(all(~tbl.Extrapolated(tbl.Step == 30)));
            tc.verifyEqual(nnz(tbl.Recommended), 1);
            tc.verifyTrue(info.ProbeEvals > 0);
            tc.verifyWarning(@() gjToolbox.selectStep(dyn, [0 86400], tc.R0, tc.V0, ...
                1e-30, Orders = 8, Steps = 60), 'gjToolbox:selectStep:unreachable');
        end

    end

    methods (Test, TestTags = {'contract'})

        function tDocumentedErrorsAndIdentifiers(tc)
            % [CONTRACT] The documented errors fire; documented equals
            % raised, both directions.
            dyn = gjToolbox.Dynamics(gjToolbox.referenceTwoBody());
            tc.verifyError(@() gjToolbox.selectStep(dyn, [0 86400], tc.R0, tc.V0, ...
                -1), ...
                'gjToolbox:selectStep:target');
            tc.verifyError(@() gjToolbox.selectStep(dyn, [0 86400], tc.R0, tc.V0, 1, ...
                Orders = 16), 'gjToolbox:selectStep:orders');
            tc.verifyError(@() gjToolbox.selectStep(dyn, [0 100], tc.R0, tc.V0, 1, ...
                Orders = 8), 'gjToolbox:selectStep:span');
            file = string(which('gjToolbox.selectStep'));
            lines = readlines(file);
            [~, ~, block] = gjToolboxBuild.helpBlock(file);
            pat = 'gjToolbox:selectStep:[a-zA-Z]\w*';
            documented = unique(string(regexp(strjoin(block, newline), pat, 'match')));
            code = lines(~startsWith(strtrim(lines), "%"));
            thrown = unique(string(regexp(strjoin(code, newline), pat, 'match')));
            tc.verifyEqual(sort(documented(:)), sort(thrown(:)));
        end

    end

    methods (Test, TestTags = {'perf'})

        function tProbeCostIsWithinTheStatedBoundOnALongArc(tc)
            % [PERF] On a 30-day arc with a 1e-4 m target (a step of ~20 s)
            % the probe costs under 2 % of the recommended run's estimate
            % (the L6.4 bound; the help says where it cannot hold); the
            % fraction is printed.
            dyn = gjToolbox.Dynamics(gjToolbox.referenceTwoBody());
            [~, info] = gjToolbox.selectStep(dyn, [0 30 * 86400], tc.R0, tc.V0, ...
                1e-4, Orders = [8 10]);
            fprintf(['    selectStep probe: %d evals, %.2f %% of the recommended ' ...
                'run\n'], info.ProbeEvals, 100 * info.ProbeFraction);
            tc.verifyLessThan(info.ProbeFraction, 0.02);
        end

    end
end
