classdef tGjSelectStep < matlab.unittest.TestCase
%TGJSELECTSTEP Tests for pre-flight step-size and order selection.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    an identity that must hold for all inputs in a set
%     [CONTRACT]    the documented interface: shapes, identifiers, gate rules
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [SPEED]       cost, in force evaluations first and seconds second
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
                target, Mu = tGjSelectStep.Mu, Orders = [6 8 10]);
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
                1e-2, Mu = tGjSelectStep.Mu, Orders = [8 10]);
            tc.verifyEqual(rec.Properties.VariableNames, ...
                {'Order', 'Step', 'PredictedError', 'ForceEvals', ...
                 'Contraction', 'Stable', 'Recommended'});
            tc.verifyTrue(issorted(rec.ForceEvals));
            tc.verifyEqual(sum(rec.Recommended), 1);
        end

        function tProbeCostIsBoundedAndReported(tc)
            % [SPEED] A pre-flight tool that costs a tenth of the run is not
            %   a pre-flight tool. The measured share is reported.
            rec = gjToolbox.selectStep(gjToolbox.referenceTwoBody(), ...
                [0 86400], tGjSelectStep.R0, tGjSelectStep.velocity(), ...
                1e-1, Mu = tGjSelectStep.Mu, Orders = [8 10]);
            info = rec.Properties.UserData;
            tc.verifyGreaterThan(info.ProbeForceEvals, 0);
            tc.verifyLessThan(info.ProbeFraction, 0.2);
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'contract'})

        function tTheStableColumnIsAVerdictAndNotAConstant(tc)
            % [CONTRACT] Stable must be capable of being false.
            %   UNTIL D-233 IT WAS TRUE FOR EVERY ROW, ALWAYS. Contraction
            %   was 0 whenever no rate was sampled, and with one corrector
            %   iteration none ever is, so "theta < 0.5" held for every
            %   candidate. Nine rows, nine identical verdicts, and the
            %   screening users attributed to the column was actually the
            %   startup refusing steps outside the contraction region.
            %
            %   Two things make it a verdict now, and both are asserted:
            %   the probe runs two corrector iterations so a rate CAN be
            %   sampled, and an unsampled rate is NaN - which means the
            %   corrector converged below roundoff, not that it was zero.
            rec = gjToolbox.selectStep(gjToolbox.referenceJ2(), ...
                [0 5400], tGjSelectStep.R0, tGjSelectStep.velocity(), ...
                1e-3, Mu = tGjSelectStep.Mu, Orders = [6 8], Steps = [200 100 50]);
            tc.assertGreaterThan(height(rec), 3, 'need several candidates');

            measured = ~isnan(rec.Contraction);
            tc.verifyTrue(any(measured), sprintf( ...
                ['no candidate measured a contraction at all, so the ' ...
                'column carries no information: %s'], ...
                mat2str(rec.Contraction.', 4)));
            tc.verifyTrue(all(rec.Contraction(measured) > 0), ...
                'a measured rate must be positive, never the 0 sentinel');
            tc.verifyEqual(rec.Stable, ...
                rec.Contraction < 0.5 | isnan(rec.Contraction), ...
                'Stable must be exactly the documented predicate');
        end

        function tAnUnmeasuredContractionIsNaNAndNotZero(tc)
            % [CONTRACT] The sentinel, at the two ends of its meaning.
            %   With one corrector iteration there is no second correction
            %   to form a ratio with, so no rate exists to report and the
            %   field must say so. With two on a step large enough that the
            %   corrections stay above the roundoff floor, a rate does
            %   exist and must be a number. Measured: order 8 on this
            %   fixture gives no sample at h = 30 whatever the iteration
            %   count, and 0.0025 at h = 120 with two (decision D-233).
            v0 = tGjSelectStep.velocity();
            one = gjToolbox.propagate(gjToolbox.referenceJ2(), [0 4800], ...
                tGjSelectStep.R0, v0, gjToolbox.Options(Order = 8, ...
                Step = 120, CorrectorIters = 1));
            two = gjToolbox.propagate(gjToolbox.referenceJ2(), [0 4800], ...
                tGjSelectStep.R0, v0, gjToolbox.Options(Order = 8, ...
                Step = 120, CorrectorIters = 2));
            tc.verifyTrue(isnan(one.Diagnostics.Contraction), sprintf( ...
                ['one corrector iteration cannot sample a rate; got %g'], ...
                one.Diagnostics.Contraction));
            tc.verifyFalse(isnan(two.Diagnostics.Contraction), ...
                'two iterations at this step must sample a rate');
            tc.verifyGreaterThan(two.Diagnostics.Contraction, 0, ...
                'a sampled rate is positive');
            tc.verifyLessThan(two.Diagnostics.Contraction, 0.5, ...
                'and this step is well inside the corrector''s range');
        end

        function tTheReportSaysNotMeasuredAndWhy(tc)
            % [CONTRACT] The words, which are a claim like any other.
            %   A bare "contraction 0" invited the best possible reading of
            %   the least informative outcome. The reason is derivable from
            %   the run - the iteration count is in the Options the
            %   Solution carries - so rule R3 says derive it.
            v0 = tGjSelectStep.velocity();
            one = gjToolbox.propagate(gjToolbox.referenceJ2(), [0 4800], ...
                tGjSelectStep.R0, v0, gjToolbox.Options(Order = 8, ...
                Step = 120, CorrectorIters = 1));
            text = evalc('one.report()');
            tc.verifyTrue(contains(text, "contraction  not measured"), ...
                sprintf('report said: %s', text));
            tc.verifyTrue(contains(text, "one corrector iteration"), ...
                'the report must say WHY no rate was measured');
            tc.verifyFalse(contains(text, "contraction  0"), ...
                'the old sentinel must not reappear in the words');
        end

        function tImpossibleTargetErrorsWithANumber(tc)
            % [CONTRACT] "No answer" without a number is not actionable.
            f = @() gjToolbox.selectStep(gjToolbox.referenceTwoBody(), ...
                [0 86400], tGjSelectStep.R0, tGjSelectStep.velocity(), ...
                1e-30, Mu = tGjSelectStep.Mu, Orders = 8);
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

        function tAnOmittedMuIsStatedNotAssumedSilently(tc)
            % [CONTRACT] The dynamics cannot report its central body, so an
            %   omitted Mu warns, names the value it used, and changes
            %   nothing else: the same table as an explicit Earth Mu
            %   (decision D-253).
            f = @() gjToolbox.selectStep(gjToolbox.referenceTwoBody(), ...
                [0 3600], tGjSelectStep.R0, tGjSelectStep.velocity(), ...
                1e-2, Orders = 8, Steps = [120 60]);
            assumed = tc.verifyWarning(f, 'gjToolbox:selectStep:assumedMu');
            stated = gjToolbox.selectStep(gjToolbox.referenceTwoBody(), ...
                [0 3600], tGjSelectStep.R0, tGjSelectStep.velocity(), ...
                1e-2, Orders = 8, Steps = [120 60], Mu = tGjSelectStep.Mu);
            tc.verifyEqual(assumed(:, 1:4), stated(:, 1:4));
        end
    end

    % =====================================================================
    methods (Static)
        function v0 = velocity()
            v0 = [0; sqrt(tGjSelectStep.Mu / 6.878e6 * 1.1); 0];
        end
    end
end
