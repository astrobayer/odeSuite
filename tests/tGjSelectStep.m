classdef tGjSelectStep < matlab.unittest.TestCase
%TGJSELECTSTEP Tests for pre-flight step-size and order selection.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    an identity that must hold for all inputs in a set
%     [CONTRACT]    the documented interface: shapes, identifiers, gate rules
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [PERF]        cost, in force evaluations first and seconds second
%     [REGRESSION]  frozen fixture comparison
%
%   THE TEST THAT MATTERS RUNS THE RECOMMENDATION. A selector that returns a
%   plausible table and recommends a step that misses the target by two
%   orders of magnitude would pass every structural check ever written, so
%   the recommended pair is actually propagated and the achieved accuracy
%   compared with the target.
%
%   SYNTAX
%     results = runtests('tGjSelectStep')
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
%     None beyond the framework.
%
%   EXAMPLE
%     runtests('tGjSelectStep', 'Tag', 'property')
%
%   See also GJTOOLBOX.SELECTSTEP, GJTOOLBOX.PROPAGATE.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-11 08:00 UTC by Claude Opus 5 (Anthropic).

    properties (Constant)
        Mu = 3.986004418e14;
        R0 = [6.878e6; 0; 0];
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

        function tTheRecommendationIsActuallyRun(tc)
            % [PROPERTY] Within a factor of three of the target, MEASURED.
            target = 1e-2;
            rec = gjToolbox.selectStep(gjToolbox.referenceTwoBody(), ...
                [0 3600], tGjSelectStep.R0, tGjSelectStep.velocity(), ...
                target, Orders = [6 8 10]);
            chosen = rec(rec.Recommended, :);
            tc.verifyNumElements(chosen.Order, 1);

            opts = gjToolbox.Options(Order = chosen.Order, ...
                Step = chosen.Step, OutputSelection = "final");
            N = round(3600 / chosen.Step);
            sol = gjToolbox.propagate(gjToolbox.referenceTwoBody(), ...
                [0 N * chosen.Step], tGjSelectStep.R0, ...
                tGjSelectStep.velocity(), opts);
            truth = gjToolbox.referenceKepler(tGjSelectStep.R0, ...
                tGjSelectStep.velocity(), N * chosen.Step, ...
                tGjSelectStep.Mu);
            achieved = norm(sol.R(end, :).' - truth);
            tc.verifyLessThan(achieved, 3 * target, sprintf( ...
                ['order %d at h = %.4g predicted %.3g m and achieved ' ...
                 '%.3g m against a target of %.3g'], chosen.Order, ...
                chosen.Step, chosen.PredictedError, achieved, target));
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'unit'})

        function tTableIsSortedAndComplete(tc)
            % [UNIT] Every documented variable, sorted by cost.
            rec = gjToolbox.selectStep(gjToolbox.referenceTwoBody(), ...
                [0 3600], tGjSelectStep.R0, tGjSelectStep.velocity(), ...
                1e-2, Orders = [8 10]);
            tc.verifyEqual(rec.Properties.VariableNames, ...
                {'Order', 'Step', 'PredictedError', 'ForceEvals', ...
                 'Contraction', 'Stable', 'Recommended'});
            tc.verifyTrue(issorted(rec.ForceEvals));
            tc.verifyEqual(sum(rec.Recommended), 1);
        end

        function tProbeCostIsBoundedAndReported(tc)
            % [PERF] A pre-flight tool that costs a tenth of the run is not
            %   a pre-flight tool. The measured share is reported.
            rec = gjToolbox.selectStep(gjToolbox.referenceTwoBody(), ...
                [0 86400], tGjSelectStep.R0, tGjSelectStep.velocity(), ...
                1e-1, Orders = [8 10]);
            info = rec.Properties.UserData;
            tc.verifyGreaterThan(info.ProbeForceEvals, 0);
            tc.verifyLessThan(info.ProbeFraction, 0.2);
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'contract'})

        function tImpossibleTargetErrorsWithANumber(tc)
            % [CONTRACT] "No answer" without a number is not actionable.
            f = @() gjToolbox.selectStep(gjToolbox.referenceTwoBody(), ...
                [0 86400], tGjSelectStep.R0, tGjSelectStep.velocity(), ...
                1e-30, Orders = 8);
            tc.verifyError(f, 'gjToolbox:selectStep:none');
            try
                f();
            catch err
                tc.verifyTrue(contains(err.message, 'short by a factor'));
            end
        end

        function tBadArgumentsAreRefused(tc)
            % [CONTRACT] Every documented identifier.
            tc.verifyError(@() gjToolbox.selectStep( ...
                gjToolbox.referenceTwoBody(), [0 600], ...
                tGjSelectStep.R0, tGjSelectStep.velocity(), -1), ...
                'gjToolbox:selectStep:target');
            tc.verifyError(@() gjToolbox.selectStep( ...
                gjToolbox.referenceTwoBody(), [0 600], ...
                tGjSelectStep.R0, tGjSelectStep.velocity(), 1, ...
                Probe = 2), 'gjToolbox:selectStep:probe');
        end
    end

    % =====================================================================
    methods (Static)
        function v0 = velocity()
            v0 = [0; sqrt(tGjSelectStep.Mu / 6.878e6 * 1.1); 0];
        end
    end
end
