classdef tCoeffVerify < matlab.unittest.TestCase
%TCOEFFVERIFY Tests for gjToolbox.coeffVerify, the shipped-table self-check.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    an identity that must hold for all inputs in a set
%     [CONTRACT]    the documented interface: shapes, identifiers, gate rules
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [PERF]        cost, in force evaluations first and seconds second
%     [REGRESSION]  frozen fixture comparison
%
%   THE TEST THAT MATTERS MOST IS THE TEETH ONE. A verifier that passes
%   everything is indistinguishable from a verifier that checks nothing, and
%   the difference only shows up on the day the tables are wrong - which is
%   the one day nobody is looking. So the corruption tests are not a
%   formality: they perturb EVERY entry of EVERY shipped table, one at a
%   time, and require a failure each time.
%
%   AND THEY PERTURB RELATIVELY, NOT ABSOLUTELY. P-07 asks for 1e-12. That is
%   the right number for the summed rows, whose entries are of order one, and
%   the wrong one for the predictor rows: at order 14 aPredict reaches 270 and
%   sums with alternating signs, so a functional of it cannot resolve 1e-12
%   any more than a metre rule can resolve a micron. The threshold was
%   MEASURED by bisection rather than argued - see the recorded numbers in
%   tSensitivityIsAsDocumented - and the perturbation used here is scaled to
%   the table it is applied to.
%
%   SYNTAX
%     results = runtests('tCoeffVerify')
%     results = run_gjToolbox("Suite", "tCoeffVerify")
%
%   INPUTS
%     (none) A test class takes no arguments.
%
%   OUTPUTS
%     (none) Results are reported through the MATLAB unit-test framework.
%
%   ERRORS
%     (none) This class raises no errors of its own; it asserts that
%     gjToolbox.coeffVerify raises the identifiers documented in its ERRORS
%     section.
%
%   ALGORITHM
%     Fault injection through the Tables option, which is the seam that makes
%     the corruption testable at all: the shipped data is otherwise reached
%     through a memoised accessor with no way in.
%
%   EXAMPLE
%     runtests('tCoeffVerify', 'Tag', 'contract')
%
%   See also GJTOOLBOX.COEFFVERIFY, GJTOOLBOX.COEFFTABLES.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-10 10:20 UTC by Claude Opus 5 (Anthropic).

    properties (TestParameter)
        anyOrder = num2cell(2:14);
        % THE ORDINATE ROWS ARE EXCLUDED DELIBERATELY, not by omission.
        % This parameter drives tCorruptionIsDetected, which corrupts a row
        % and asserts gjToolbox.coeffVerify notices. All eight of that
        % function's properties are statements about the SUMMED recursion,
        % so a corrupted bOrdPredict would sail through it and the test
        % would fail for a true reason - the verifier does not read those
        % rows. Their guard is elsewhere and is complete: the generator's
        % iValidate checks their exactness on every monomial at every order
        % and refuses to write when it fails, and the byte-for-byte gate in
        % tCoeffGenerate compares the shipped file against a freshly
        % validated generation. Adding a ninth property to coeffVerify is
        % L1 work and is recorded in the handover rather than smuggled in
        % here.
        rowTable = {'bSummed', 'aSummed', 'bPredict', 'bPredictStep', ...
            'aPredict', 'bCorrect', 'aCorrect'};
    end

    methods (TestClassSetup)
        function addPaths(tc)
            import matlab.unittest.fixtures.PathFixture
            here = fileparts(mfilename('fullpath'));
            root = fileparts(here);
            tc.applyFixture(PathFixture(fullfile(root, 'toolbox')));
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'property'})

        function tShippedTablesPass(tc, anyOrder)
            % [PROPERTY] Every property holds for the shipped table.
            report = gjToolbox.coeffVerify(anyOrder);
            failed = report(~report.Passed, :);
            tc.verifyEmpty(failed, sprintf( ...
                'order %d: %s', anyOrder, ...
                strjoin(cellstr(failed.Property), ', ')));
        end

        function tAllCoversEveryOrder(tc)
            % [PROPERTY] "all" grades every supported order, and passes.
            [kMin, kMax] = gjToolbox.orderRange();
            report = gjToolbox.coeffVerify("all");
            tc.verifyEqual(unique(report.Order).', kMin:kMax);
            tc.verifyTrue(all(report.Passed));
            % Every order contributes the same number of rows, so a missing
            % property at one order cannot hide in the total.
            counts = groupcounts(report, "Order");
            tc.verifyEqual(numel(unique(counts.GroupCount)), 1);
        end

        function tResidualsAreWellInsideTolerance(tc, anyOrder)
            % [PRECISION] A passing margin, not a passing verdict.
            %   A residual that squeaks under its tolerance is a warning that
            %   the tolerance is doing the work. The mirror measured the
            %   worst margin at 40x; this asserts an order of magnitude,
            %   which leaves room for a different BLAS without leaving room
            %   for a wrong table.
            report = gjToolbox.coeffVerify(anyOrder);
            % The "exact and ulp" row is excluded on purpose: its
            % tolerance is the smallest representable one, not a modelled
            % allowance, so a margin rule that means something for a
            % roundoff model means nothing for it.
            graded = report(~isnan(report.Residual) & ...
                report.Tolerance > 0 & ...
                ~contains(report.Property, "exact and ulp"), :);
            margin = graded.Tolerance ./ max(graded.Residual, realmin);
            [tightest, where] = min(margin);
            tc.verifyGreaterThan(tightest, 10, sprintf( ...
                'order %d: tightest margin %.2g on "%s"', anyOrder, ...
                tightest, graded.Property(where)));
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'contract'})

        function tCorruptionIsDetected(tc, rowTable)
            % [CONTRACT] Perturbing ANY single entry must fail the report.
            %   Every entry of the named table, at three orders spanning the
            %   supported range. The perturbation is 1e-12 RELATIVE to the
            %   largest entry of that table, because that is the scale the
            %   measured sensitivity is expressed in.
            for order = [2 8 11 14]
                C = gjToolbox.coeffTables(order);
                scale = max(abs(C.(rowTable)(:)));
                delta = 1e-12 * scale;
                for k = 1:numel(C.(rowTable))
                    bad = C;
                    bad.(rowTable)(k) = bad.(rowTable)(k) + delta;
                    bad = tCoeffVerify.reTranspose(bad);
                    report = gjToolbox.coeffVerify(order, Tables = bad);
                    tc.verifyFalse(all(report.Passed), sprintf( ...
                        ['order %d: perturbing %s(%d) by %.3g was NOT ' ...
                         'detected - the verifier is blind there'], ...
                        order, rowTable, k, delta));
                end
            end
        end

        function tErrorConstantCorruptionIsDetected(tc)
            % [CONTRACT] The four error constants are graded too.
            for order = [2 8 14]
                C = gjToolbox.coeffTables(order);
                for f = string(fieldnames(C.errorConst)).'
                    bad = C;
                    % 1e-9 RELATIVE, not 1e-12, and the number is measured.
                    % An error constant is graded through the defect it
                    % predicts, so its resolution is that of a contraction
                    % that cancels ten digits at order 14: the bisected
                    % thresholds run 5.7e-13 (vPredict, order 8) to 4.2e-10
                    % (rCorrect, order 14). 1e-9 clears the worst of them
                    % with room, and it is still far finer than anything the
                    % Milne device could care about - the estimator it feeds
                    % is a factor-of-two diagnostic.
                    delta = 1e-9 * abs(bad.errorConst.(f));
                    bad.errorConst.(f) = bad.errorConst.(f) + delta;
                    report = gjToolbox.coeffVerify(order, Tables = bad);
                    tc.verifyFalse(all(report.Passed), sprintf( ...
                        'order %d: perturbing errorConst.%s was not seen', ...
                        order, f));
                end
            end
        end

        function tHealthyTableIsNotFlagged(tc)
            % [CONTRACT] The other half of fault injection: silence on a
            %   healthy tree. A check that fires on everything is as useless
            %   as one that fires on nothing, and only running both halves
            %   distinguishes them.
            for order = [2 8 14]
                C = gjToolbox.coeffTables(order);
                report = gjToolbox.coeffVerify(order, Tables = C);
                tc.verifyTrue(all(report.Passed), sprintf( ...
                    'order %d: an unperturbed table was flagged', order));
            end
        end

        function tBadOrderErrors(tc)
            % [CONTRACT] Every documented refusal, with its identifier.
            tc.verifyError(@() gjToolbox.coeffVerify(1), ...
                'gjToolbox:coeff:order');
            tc.verifyError(@() gjToolbox.coeffVerify(15), ...
                'gjToolbox:coeff:order');
            tc.verifyError(@() gjToolbox.coeffVerify(8.5), ...
                'gjToolbox:coeff:order');
            tc.verifyError(@() gjToolbox.coeffVerify("some"), ...
                'gjToolbox:coeff:order');
            C = gjToolbox.coeffTables(8);
            tc.verifyError(@() gjToolbox.coeffVerify("all", Tables = C), ...
                'gjToolbox:coeff:order');
            tc.verifyError(@() gjToolbox.coeffVerify(10, Tables = C), ...
                'gjToolbox:coeff:order');
        end

        function tPrintingErrorsOnFailure(tc)
            % [CONTRACT] With no output argument a failure must ERROR.
            %   The build's check task calls it this way, so a silent
            %   corrupted table would ship.
            C = gjToolbox.coeffTables(8);
            C.aSummed(3, 3) = C.aSummed(3, 3) + 1e-9;
            C = tCoeffVerify.reTranspose(C);
            tc.verifyError(@() iCallWithoutOutput(C), ...
                'gjToolbox:coeff:verifyFailed');

            function iCallWithoutOutput(tables)
                gjToolbox.coeffVerify(8, Tables = tables);
            end
        end

        function tReportShape(tc)
            % [CONTRACT] The documented table, exactly.
            report = gjToolbox.coeffVerify(6);
            tc.verifyEqual(report.Properties.VariableNames, ...
                {'Order', 'Property', 'Residual', 'Tolerance', 'Passed'});
            tc.verifyClass(report.Property, 'string');
            tc.verifyClass(report.Passed, 'logical');
            tc.verifyTrue(all(report.Order == 6));
        end

        function tOddOrderReportsNonApplicableSymmetry(tc)
            % [CONTRACT] An odd order says so rather than passing vacuously.
            report = gjToolbox.coeffVerify(9);
            row = report(contains(report.Property, "symmetry"), :);
            tc.verifyNumElements(row.Residual, 1);
            tc.verifyTrue(isnan(row.Residual));
            tc.verifyTrue(row.Passed);
            tc.verifyTrue(contains(row.Property, "n/a"));
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'unit'})

        function tSensitivityIsAsDocumented(tc)
            % [UNIT] The MEASURED detection threshold, recorded as a number.
            %   Bisection on one entry of the worst-conditioned table. The
            %   value is a property of the tables' conditioning, not of the
            %   code, so it is asserted as a band rather than a point: it
            %   must be better than 1e-12 relative (so the contract test
            %   above is not sitting on the edge) and it must not be
            %   absurdly better, which would mean the tolerance model had
            %   collapsed to zero and every table would fail.
            order = 14;
            C = gjToolbox.coeffTables(order);
            scale = max(abs(C.aPredict));
            lo = 1e-18 * scale;
            hi = 1e-9 * scale;
            for k = 1:40
                mid = sqrt(lo * hi);
                bad = C;
                bad.aPredict(1) = bad.aPredict(1) + mid;
                bad = tCoeffVerify.reTranspose(bad);
                if all(gjToolbox.coeffVerify(order, Tables = bad).Passed)
                    lo = mid;
                else
                    hi = mid;
                end
            end
            relative = hi / scale;
            tc.verifyLessThan(relative, 1e-12);
            tc.verifyGreaterThan(relative, 1e-17);
        end
    end

    % =====================================================================
    methods (Static)
        function C = reTranspose(C)
            %RETRANSPOSE Keep the pre-transposed copies in step with the rows.
            %   A perturbed table has to stay SELF-CONSISTENT, or the test
            %   would be injecting two faults and proving nothing about
            %   either. coeffTables ships both orientations; a test that
            %   edits one and not the other is testing its own mistake.
            C.bPredictT = C.bPredict.';
            C.bPredictStepT = C.bPredictStep.';
            C.aPredictT = C.aPredict.';
            C.bCorrectT = C.bCorrect.';
            C.aCorrectT = C.aCorrect.';
        end
    end
end
