classdef tWorkPrecision < matlab.unittest.TestCase
%TWORKPRECISION Tests for the work-precision study: accuracy against cost.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    an identity that must hold for all inputs in a set
%     [CONTRACT]    the documented interface: shapes, identifiers, gate rules
%     [PRECISION]   roundoff, conditioning, order of convergence
%     [COST]        a deterministic cost law: force evaluations, memory (D-328)
%
%   THE ANALYSIS IS TESTED WITHOUT INTEGRATING ANYTHING. The part of
%   gjToolbox.workPrecision that can be silently wrong is not the
%   integration - that has its own six hundred tests - it is the arithmetic
%   that turns a scatter of points into "so many evaluations buy a
%   millimetre". A wrong crossing point still looks like a plausible number.
%   So the property tests hand in a SYNTHETIC method through Custom whose
%   curve is an exact power law, and check the answers against values
%   derived on paper: the crossing at 1e-2 m is 100*sqrt(2) evaluations
%   because the target sits exactly half a decade-pair along, and the slope
%   is -2.7/log10(2) because the four points are equally spaced in log work.
%   The Python mirror agrees to the last bit it can (tools/python/
%   gj_wp_mirror.py), which is the independent half of the check.
%
%   THE MEASURED NUMBERS IN THESE COMMENTS COME FROM THE MIRROR, on the same
%   two-body problem, and are quoted so that a band is a recorded
%   measurement rather than a hope. Order 4 over 7200 s: 3.03e+02 m at
%   h = 240, 3.69e+00 at 120, 4.81e-02 at 60, 6.71e-04 at 30 - successive
%   ratios 82.0, 76.7, 71.8 against the 2^6 = 64 the order predicts, high
%   because the leading error term is not yet alone.
%
%   AND THE FLOOR, which is why no test here asks for more than about 1e-8 m.
%   The same mirror put the best final-position error on a 2-hour arc at
%   2.5e-08 m and on a one-day arc at 3.5e-07 m for every order - but that
%   was measured against a Kepler oracle whose own one-day error was 2.6e-7 m
%   (decision D-270). Against 35-digit truth the best one-day point is
%   3.3e-8 m (order 10, h = 60 s), and h = 30 s rises again to 1.5e-7 to
%   2.5e-7 m: the integrator's own roundoff, which grows with the step count.
%
%   SYNTAX
%     results = runtests('tWorkPrecision')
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
%     The truth for every measured curve is gjToolbox.referenceKepler, which
%     is exact, so the reported error is the integrator's own and the fitted
%     order of convergence describes the method rather than a race between
%     two approximations.
%
%   EXAMPLE
%     runtests('tWorkPrecision', 'Tag', 'property')
%
%   See also GJTOOLBOX.WORKPRECISION, GJTOOLBOX.PROPAGATE, GJTOOLBOX.COMPARE.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-11 20:40 UTC by Claude (Anthropic).

    properties (Constant)
        % The synthetic curve: four settings, an exact power law, and no
        % integration at all. Work doubles, error falls by a fixed factor.
        SynthWork  = [100 200 400 800];
        SynthError = [1e-1 1e-3 1e-6 1e-9];
    end

    methods (TestClassSetup)
        function addPaths(tc)
            import matlab.unittest.fixtures.PathFixture
            here = fileparts(mfilename('fullpath'));
            root = fileparts(here);
            tc.applyFixture(PathFixture(fullfile(root, 'toolbox')));
            tc.applyFixture(PathFixture(here));
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'unit'})

        function tANarrowStudyMeasuresEveryConfiguration(tc)
            % [UNIT] One row per configuration, every one of them run, and
            %   every count above the 2 evaluations per step a PECE pass
            %   costs - the startup is the rest.
            study = tWorkPrecision.gjStudy(8, [240 120 60]);
            tc.verifySize(study.Curve, [3 10]);
            tc.verifyTrue(all(study.Curve.Ok), ...
                sprintf('a configuration failed: %s', ...
                strjoin(study.Curve.Message(~study.Curve.Ok).', ' | ')));
            steps = 7200 ./ study.Curve.Control;
            tc.verifyGreaterThan(study.Curve.ForceEvals, 2 * steps);
            tc.verifyEqual(study.Curve.ForceEvals, ...
                round(study.Curve.ForceEvals), ...
                'a force-evaluation count is not an integer');
        end

        function tHalvingTheStepLowersTheError(tc)
            % [UNIT] The one thing a work-precision curve must do. Measured
            %   on the mirror at order 8 over 7200 s: 2.23e-01 m at h = 240,
            %   2.22e-04 at 120, 1.70e-07 at 60 - so this has three decades
            %   of headroom over the floor and is not a near thing.
            study = tWorkPrecision.gjStudy(8, [240 120 60]);
            err = study.Curve.PositionError;
            tc.verifyEqual(sort(err, 'descend'), err, ...
                'the error did not fall monotonically as the step halved');
            tc.verifyLessThan(err(end), err(1) / 1e3);
        end

        function tACustomMethodJoinsTheStudyUnderItsOwnName(tc)
            % [UNIT] An integrator this function has never heard of is
            %   handed in, not guessed at from a string. This is the seam
            %   L8's methods arrive through.
            study = tWorkPrecision.synthStudy(1e-3);
            tc.verifySize(study.Curve, [4 10]);
            tc.verifyEqual(unique(study.Curve.Series), "synthetic");
            tc.verifyEqual(study.Curve.ControlName(1), "index");
            tc.verifyEqual(study.Curve.ForceEvals.', ...
                tWorkPrecision.SynthWork);
        end

        function tAFailingConfigurationIsAReportedRowAndNotAThrow(tc)
            % [UNIT] A step too coarse for an order is a POINT on a
            %   work-precision study, not an accident: the reader wants to
            %   see where the method stops working. The row carries the
            %   identifier so a failure that is really a defect in the study
            %   code is still distinguishable from one that is the point.
            custom = struct('Name', "breaks", 'ControlName', "index", ...
                'Controls', [1 2], 'Run', @tWorkPrecision.throwingRun);
            study = gjToolbox.workPrecision(Problem = tWorkPrecision.synthProblem(), ...
                Methods = strings(1, 0), Custom = custom, Targets = 1e-3);
            tc.verifySize(study.Curve, [2 10]);
            tc.verifyFalse(any(study.Curve.Ok));
            tc.verifyTrue(all(contains(study.Curve.Message, ...
                'tWorkPrecision:deliberate')));
            tc.verifyTrue(all(isnan(study.Curve.PositionError)));
        end

        function tTheReportNamesEverySeriesAndEveryStatus(tc)
            % [UNIT] The Markdown file is a VIEW of the returned struct, so
            %   everything the struct says must be findable in it - and the
            %   statuses most of all, because a blank cell in a rendered
            %   table is indistinguishable from a zero.
            file = string(tempname()) + ".md";
            cleanup = onCleanup(@() tWorkPrecision.removeIfPresent(file)); %#ok<NASGU>
            study = tWorkPrecision.synthStudy([1.0 1e-2 1e-12], file);
            text = string(fileread(file));
            tc.verifyTrue(contains(text, "synthetic"));
            tc.verifyTrue(contains(text, "met-at-coarsest"));
            tc.verifyTrue(contains(text, "not-reached"));
            tc.verifyTrue(contains(text, "bracketed"));
            tc.verifyTrue(contains(text, "n/a"), ...
                'a target with no number rendered as a blank cell');
            tc.verifyTrue(contains(text, study.Version));
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'property'})

        function tTheCrossingIsTheAnalyticOne(tc)
            % [PROPERTY] Two targets that fall exactly on a measured point
            %   and one that falls exactly halfway between two in log-log.
            %   The halfway case is the only one that exercises the
            %   interpolation at all, and its answer is 100*sqrt(2) on
            %   paper. The Python mirror returns 141.42135623730945.
            study = tWorkPrecision.synthStudy([1e-3 1e-6 1e-2]);
            evals = study.Targets.ForceEvals;
            tc.verifyEqual(evals(1), 200, 'RelTol', 1e-12);
            tc.verifyEqual(evals(2), 400, 'RelTol', 1e-12);
            tc.verifyEqual(evals(3), 100 * sqrt(2), 'RelTol', 1e-12);
            tc.verifyEqual(study.Targets.Status, ...
                repmat("bracketed", 3, 1));
        end

        function tATargetTheSweepNeverStraddlesHasNoNumber(tc)
            % [PROPERTY] AND THE TWO WAYS OF NOT STRADDLING IT ARE
            %   DIFFERENT ANSWERS. One says widen the sweep downward, the
            %   other upward. Collapsing them into one NaN would leave the
            %   reader unable to tell which, which is the whole reason the
            %   status column exists.
            study = tWorkPrecision.synthStudy([1.0 1e-12]);
            tc.verifyEqual(study.Targets.Status, ...
                ["met-at-coarsest"; "not-reached"]);
            tc.verifyTrue(all(isnan(study.Targets.ForceEvals)), ...
                'a status with no number returned one anyway');
        end

        function tTheSlopeOfAPowerLawIsItsExponent(tc)
            % [PROPERTY] The four synthetic points are equally spaced in
            %   log10(work) - each doubling - so the least-squares slope
            %   has a closed form: -2.7/log10(2). The mirror returns
            %   -8.969205856195876.
            study = tWorkPrecision.synthStudy(1e-3);
            tc.verifyEqual(study.Slope.Slope, -2.7 / log10(2), ...
                'RelTol', 1e-12);
            tc.verifyEqual(study.Slope.Points, 4);
        end

        function tAFailedRowIsDroppedFromTheAnalysisNotCountedAsZero(tc)
            % [PROPERTY] A NaN error has no logarithm. If a failed
            %   configuration reached the fit it would either poison it or,
            %   worse, be silently read as an error of zero - a method that
            %   failed would then look like the most accurate one in the
            %   study. Points says how many survived.
            custom = struct('Name', "synthetic", 'ControlName', "index", ...
                'Controls', [1 2 3 4 5], 'Run', @tWorkPrecision.syntheticRun);
            study = gjToolbox.workPrecision( ...
                Problem = tWorkPrecision.synthProblem(), ...
                Methods = strings(1, 0), Custom = custom, Targets = 1e-3);
            tc.verifyFalse(study.Curve.Ok(5), ...
                'control 5 was meant to fail and did not');
            tc.verifyEqual(study.Slope.Points, 4);
            tc.verifyEqual(study.Targets.ForceEvals(1), 200, 'RelTol', 1e-12);
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'contract'})

        function tARunnerThatAsksForTheProblemIsGivenIt(tc)
            % [CONTRACT] A Custom runner declared as @(control, problem) is
            %   handed the problem, so that it integrates problem.Span
            %   rather than a span it hard-coded (decision D-207).
            %
            %   THE TRAP THIS CLOSES IS SILENT, which is why it is asserted
            %   rather than trusted: a runner over the wrong span returns a
            %   perfectly well-shaped state at the wrong TIME, the study
            %   reports it against the truth at the right one, and the
            %   result is a plausible error in metres that means nothing.
            %   That is what happened on the first use of Custom, and the
            %   shape check the contract already had could not see it.
            seen = struct('Span', [], 'Called', 0);
            function out = runner(control, problem)
                seen.Span = problem.Span;
                seen.Called = seen.Called + 1;
                out = struct('R', [7e6; 0; 0] * control, ...
                    'V', [0; 7.5e3; 0], 'ForceEvals', 100);
            end
            custom = struct('Name', "probe", 'ControlName', "scale", ...
                'Controls', 1, 'Run', @runner);
            study = gjToolbox.workPrecision(Methods = string.empty(1, 0), ...
                Custom = custom, Targets = 1e-3);
            tc.verifyEqual(seen.Called, 1, 'the runner ran once');
            tc.verifyEqual(seen.Span, study.Problem.Span, ...
                'and it was given the span it is judged against');
            % AND A ONE-ARGUMENT RUNNER STILL WORKS, because the second
            % argument is an offer and not a new requirement.
            old = struct('Name', "legacy", 'ControlName', "scale", ...
                'Controls', 1, 'Run', @(c) struct('R', [7e6; 0; 0], ...
                    'V', [0; 7.5e3; 0], 'ForceEvals', 100));
            legacy = gjToolbox.workPrecision( ...
                Methods = string.empty(1, 0), Custom = old, ...
                Targets = 1e-3);
            tc.verifyEqual(height(legacy.Curve), 1, ...
                'a one-argument runner is still accepted');
        end

        function tAnUnknownMethodIsRefusedAndTheMessageSaysHow(tc)
            % [CONTRACT] Naming a method this function does not know is not
            %   a typo to guess at. The message must point at Custom, which
            %   is the supported way in - otherwise the next session adds a
            %   name-to-function lookup and the study starts inferring
            %   behaviour from strings.
            f = @() gjToolbox.workPrecision(Methods = "rkn1210");
            tc.verifyError(f, 'gjToolbox:workPrecision:unknownMethod');
            try
                f();
            catch ME
                tc.verifyTrue(contains(ME.message, 'Custom'));
            end
        end

        function tAnIncommensurateStepIsRefusedBeforeAnythingRuns(tc)
            % [CONTRACT] gjToolbox.propagate refuses an incommensurate span
            %   itself, but it would do so in the MIDDLE of the sweep, after
            %   everything cheaper had been paid for. The counter proves
            %   nothing ran: it is a handle object, so a value captured in a
            %   closure cannot hide the increment.
            counter = callCounter(1e6);
            custom = struct('Name', "counted", 'ControlName', "index", ...
                'Controls', 1, 'Run', @(c) tWorkPrecision.countingRun(counter));
            f = @() gjToolbox.workPrecision( ...
                Problem = tWorkPrecision.gjProblem(), Custom = custom, ...
                Methods = "gauss-jackson", Orders = 8, Steps = 7);
            tc.verifyError(f, 'gjToolbox:workPrecision:incommensurate');
            tc.verifyEqual(counter.Count, 0, ...
                'a runner was called before the sweep was validated');
        end

        function tAProblemMissingAFieldIsRefusedByName(tc)
            % [CONTRACT] A study is only as trustworthy as its problem, so
            %   the problem is stated in full rather than defaulted field by
            %   field.
            p = rmfield(tWorkPrecision.gjProblem(), 'Truth');
            tc.verifyError(@() gjToolbox.workPrecision(Problem = p), ...
                'gjToolbox:workPrecision:problemFields');
            bad = tWorkPrecision.gjProblem();
            bad.Source = @(t, r, v) zeros(3, 1);
            tc.verifyError(@() gjToolbox.workPrecision(Problem = bad), ...
                'gjToolbox:workPrecision:problemFields');
        end

        function tTheCustomContractIsEnforcedOnFieldsAndOnShape(tc)
            % [CONTRACT] The contract a handed-in method must meet is
            %   stated up front, not discovered at the first call - and the
            %   SHAPE half is the half that would not announce itself. A
            %   position returned as a row is subtracted from the truth
            %   column by implicit expansion; NORM then reports that
            %   matrix's 2-norm, which is a number of roughly the right
            %   size, in metres, and is not the error. Nothing downstream
            %   could tell, so it is caught here.
            noField = struct('Name', "x", 'Controls', 1, 'Run', @(c) c);
            tc.verifyError(@() gjToolbox.workPrecision( ...
                Problem = tWorkPrecision.synthProblem(), ...
                Methods = strings(1, 0), Custom = noField), ...
                'gjToolbox:workPrecision:customFields');
            row = struct('Name', "x", 'ControlName', "i", 'Controls', 1, ...
                'Run', @(c) struct('R', [1 0 0], 'V', [0 0 0], ...
                'ForceEvals', 1));
            tc.verifyError(@() gjToolbox.workPrecision( ...
                Problem = tWorkPrecision.synthProblem(), ...
                Methods = strings(1, 0), Custom = row), ...
                'gjToolbox:workPrecision:customFields');
            counted = struct('Name', "x", 'ControlName', "i", ...
                'Controls', 1, 'Run', @(c) struct('R', [1; 0; 0], ...
                'V', [0; 0; 0], 'ForceEvals', [1 2]));
            tc.verifyError(@() gjToolbox.workPrecision( ...
                Problem = tWorkPrecision.synthProblem(), ...
                Methods = strings(1, 0), Custom = counted), ...
                'gjToolbox:workPrecision:customFields');
        end

        function tAnEmptyOrNonPositiveSweepIsRefused(tc)
            % [CONTRACT] An empty sweep produces an empty curve, which
            %   downstream reads exactly like a method that failed
            %   everywhere - a green study over nothing at all.
            base = {'Problem', tWorkPrecision.gjProblem(), ...
                'Methods', "gauss-jackson", 'Orders', 8, 'Steps', 240};
            % ZEROS(1, 0) AND NOT []: [] is 0-by-0, which the
            % arguments block's own (1, :) size check rejects first with a
            % MATLAB identifier. This test is about the function's refusal,
            % so it hands in the empty that reaches it.
            tc.verifyError(@() gjToolbox.workPrecision(base{:}, ...
                'Targets', zeros(1, 0)), 'gjToolbox:workPrecision:sweep');
            tc.verifyError(@() gjToolbox.workPrecision(base{:}, ...
                'Targets', [1e-3 -1]), 'gjToolbox:workPrecision:sweep');
            tc.verifyError(@() gjToolbox.workPrecision( ...
                'Problem', tWorkPrecision.synthProblem(), ...
                'Methods', strings(1, 0)), ...
                'gjToolbox:workPrecision:sweep');
        end

        function tATruthOfTheWrongShapeIsRefused(tc)
            % [CONTRACT] Every error in the study is measured against the
            %   truth, so a truth of the wrong shape is a silent ceiling on
            %   every number below it.
            p = tWorkPrecision.gjProblem();
            p.Truth = @(tq) zeros(3, 1);
            tc.verifyError(@() gjToolbox.workPrecision(Problem = p, ...
                Methods = "gauss-jackson", Orders = 8, Steps = 240), ...
                'gjToolbox:workPrecision:truth');
        end

        function tAnUnwritableReportPathIsRefused(tc)
            % [CONTRACT] This function does not create folders. A report
            %   that silently went nowhere is worse than one that did not
            %   open, because the caller believes it exists.
            bad = fullfile(tempdir(), "gjt_no_such_folder_9c1f", "r.md");
            tc.verifyError(@() tWorkPrecision.synthStudy(1e-3, bad), ...
                'gjToolbox:workPrecision:report');
        end

        function tAnOrderOutsideTheSupportedRangeIsRefused(tc)
            % [CONTRACT] The order range has ONE definition, in
            %   gjToolbox.orderRange, and this function must use it rather
            %   than carry its own bounds.
            [~, kMax] = gjToolbox.orderRange();
            tc.verifyError(@() gjToolbox.workPrecision(Orders = kMax + 1), ...
                'gjToolbox:validator:order');
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'precision'})

        function tTheOrderOfConvergenceIsTheOrderPlusTwo(tc)
            % [PRECISION] A Gauss-Jackson table exact for degree k
            %   integrates to global order k+2, so halving the step must
            %   divide the error by 2^(k+2). At order 4 that is 64.
            %
            %   THE BAND IS MEASURED, NOT DERIVED. On the Python mirror over
            %   7200 s the successive ratios are 82.0, 76.7 and 71.8 - all
            %   above 64, because at these steps the leading error term is
            %   not yet alone. [40, 160] separates the sixth-order signature
            %   from the fourth (16) and the eighth (256) with room on both
            %   sides, and is what a measured band is for.
            study = tWorkPrecision.gjStudy(4, [240 120 60 30]);
            err = study.Curve.PositionError;
            ratios = err(1:end - 1) ./ err(2:end);
            tc.verifyGreaterThan(ratios, 40);
            tc.verifyLessThan(ratios, 160);
        end

        function tTheSameStudyTwiceIsBitwiseIdentical(tc)
            % [PRECISION] Force evaluations are COUNTED, not timed, and the
            %   integration is deterministic - so everything in this study
            %   except the seconds column must repeat exactly. If it does
            %   not, the number being reported is not the number being
            %   measured.
            a = tWorkPrecision.gjStudy(8, [240 120]);
            b = tWorkPrecision.gjStudy(8, [240 120]);
            tc.verifyEqual(b.Curve.ForceEvals, a.Curve.ForceEvals, ...
                'AbsTol', 0);
            tc.verifyEqual(b.Curve.PositionError, a.Curve.PositionError, ...
                'AbsTol', 0);
            tc.verifyEqual(b.Targets.ForceEvals, a.Targets.ForceEvals, ...
                'AbsTol', 0);
        end

        function tTheBuiltInTruthIsBelowTheFloorItClaims(tc)
            % [PRECISION] The default study's truth, to 1e-8 m at one day.
            %   ORACLE: the two-body state at t = 86400 s from the built-in
            %   problem's exact double initial conditions, integrated in
            %   35-digit arithmetic (mpmath Taylor series, tolerance 1e-33;
            %   numerics review of 45478e1, probes_alt.truthAt). A Custom
            %   runner hands that state in as its "result", so the study's
            %   reported error IS the distance from the built-in truth to
            %   the 35-digit one - measured through the study itself, not
            %   through a copy of its problem. The help says an error below
            %   about 1e-8 m is at the oracle's floor; the oracle was 2.6e-7 m
            %   off, above the best integrator point, after decision
            %   D-270 2.0e-9 m, and after D-308 3.5e-9 m - because the
            %   oracle now returns the 45-digit closed-form state rounded to
            %   double, and it is this 35-digit integration that sits 3.4e-9
            %   m from that state. The bound is the stated 1e-8 m.
            truth = [1296465.9301312228 + 7.926254660797119e-11; ...
                6754706.514128426 - 3.2071385064697266e-10; 0];
            custom = struct('Name', "35-digit", 'ControlName', "none", ...
                'Controls', 1, 'Run', @(c) struct('R', truth, ...
                'V', [0; 0; 0], 'ForceEvals', 1));
            study = gjToolbox.workPrecision(Methods = strings(1, 0), ...
                Custom = custom, Targets = 1e-3);
            tc.verifyEqual(study.Problem.Span, [0 86400]);
            tc.verifyLessThan(study.Curve.PositionError, 1e-8, sprintf( ...
                'built-in truth is %.3g m from the 35-digit state', ...
                study.Curve.PositionError));
        end

        function tTheOdeSolverIsCountedOnTheSameInstrument(tc)
            % [PRECISION] The comparison is only a comparison if both sides
            %   count the same event. ode113 is driven through a
            %   gjToolbox.Dynamics carrying a gjToolbox.Budget, so one
            %   right-hand-side call is one acceleration evaluation - the
            %   same thing Solution.Diagnostics.ForceEvals counts. Both
            %   arrive at the same final time with a comparable error, which
            %   is what makes the two evaluation counts commensurable.
            study = gjToolbox.workPrecision( ...
                Problem = tWorkPrecision.gjProblem(), ...
                Methods = "ode113", Tolerances = [1e-7 1e-10], ...
                Targets = 1e-3);
            tc.verifyTrue(all(study.Curve.Ok), ...
                sprintf('ode113 failed: %s', ...
                strjoin(study.Curve.Message(~study.Curve.Ok).', ' | ')));
            tc.verifyGreaterThan(study.Curve.ForceEvals, 0);
            tc.verifyGreaterThan(study.Curve.ForceEvals(2), ...
                study.Curve.ForceEvals(1));
            tc.verifyLessThan(study.Curve.PositionError(2), ...
                study.Curve.PositionError(1));
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'cost'})
        % D-328: deterministic cost laws, out of the Full-only tier.
        function tTheDefaultStudyIsTheDeliverable(tc)
            % [COST] THE NUMBERS COMPONENT L9.5 ASKS FOR, printed rather than
            %   asserted: force evaluations to reach 1e-3, 1e-6 and 1e-9 m
            %   of final position error, for Gauss-Jackson orders 8, 10 and
            %   12 and for ode113. This is the data behind the Alternatives
            %   documentation page, and it is tagged speed because it costs
            %   about thirty thousand force evaluations, not because it is
            %   machine-dependent - the counts are not.
            study = gjToolbox.workPrecision();
            fprintf('\n    work-precision, %s\n', study.Problem.Name);
            disp(study.Targets);
            disp(study.Slope);
            disp(study.Curve(:, ["Series" "Control" "ForceEvals" ...
                "PositionError" "Seconds"]));
            gj = startsWith(study.Curve.Series, "GJ-");
            tc.verifyTrue(all(study.Curve.Ok(gj)), ...
                sprintf('a Gauss-Jackson configuration failed: %s', ...
                strjoin(study.Curve.Message(~study.Curve.Ok).', ' | ')));
        end
    end

    % =====================================================================
    methods (Static)

        function p = gjProblem()
            %GJPROBLEM A two-hour circular LEO arc with an exact truth.
            %   TWO HOURS, NOT ONE DAY: 1.27 revolutions is enough for the
            %   order of convergence to show and cheap enough for the
            %   default gate to run it on every push.
            mu = 3.986004418e14;
            a = 6.878e6;
            r0 = [a; 0; 0];
            v0 = [0; sqrt(mu / a); 0];
            p = struct('Name', "LEO two-body, two hours", ...
                'Source', gjToolbox.referenceTwoBody(mu), ...
                'R0', r0, 'V0', v0, 'Span', [0 7200], ...
                'Truth', @(tq) tWorkPrecision.keplerTruth(r0, v0, tq, mu));
        end

        function y = keplerTruth(r0, v0, tq, mu)
            %KEPLERTRUTH The oracle in the [r; v] shape Truth must return.
            [r, v] = gjToolbox.referenceKepler(r0, v0, tq, mu);
            y = [r; v];
        end

        function p = synthProblem()
            %SYNTHPROBLEM A problem whose truth is the origin, so that a
            %   handed-in method's reported position IS its error. Nothing
            %   is integrated on it; the Source is present because the
            %   contract requires one.
            p = struct('Name', "synthetic", ...
                'Source', gjToolbox.referenceTwoBody(), ...
                'R0', [1; 0; 0], 'V0', [0; 1; 0], 'Span', [0 1], ...
                'Truth', @(tq) zeros(6, numel(tq)));
        end

        function out = syntheticRun(control)
            %SYNTHETICRUN An exact power law, and a fifth setting that
            %   fails on purpose so the analysis can be shown dropping it.
            if control > numel(tWorkPrecision.SynthWork)
                error('tWorkPrecision:deliberate', ...
                    'Control %g is outside the synthetic curve.', control);
            end
            out = struct('R', [tWorkPrecision.SynthError(control); 0; 0], ...
                'V', [0; 0; 0], ...
                'ForceEvals', tWorkPrecision.SynthWork(control));
        end

        function out = throwingRun(~)
            %THROWINGRUN A method that cannot run at any setting.
            out = struct('R', [0; 0; 0], 'V', [0; 0; 0], 'ForceEvals', 0);
            error('tWorkPrecision:deliberate', 'This method never runs.');
        end

        function out = countingRun(counter)
            %COUNTINGRUN Records that it was reached at all.
            counter.tick();
            out = struct('R', [1; 0; 0], 'V', [0; 0; 0], 'ForceEvals', 1);
        end

        function study = gjStudy(order, steps)
            %GJSTUDY One Gauss-Jackson series on the two-hour problem.
            study = gjToolbox.workPrecision( ...
                Problem = tWorkPrecision.gjProblem(), ...
                Methods = "gauss-jackson", Orders = order, Steps = steps, ...
                Targets = 1e-3);
        end

        function study = synthStudy(targets, file)
            %SYNTHSTUDY The synthetic curve, with no integration at all.
            arguments
                targets (1, :) double
                file (1, 1) string = ""
            end
            custom = struct('Name', "synthetic", 'ControlName', "index", ...
                'Controls', 1:numel(tWorkPrecision.SynthWork), ...
                'Run', @tWorkPrecision.syntheticRun);
            study = gjToolbox.workPrecision( ...
                Problem = tWorkPrecision.synthProblem(), ...
                Methods = strings(1, 0), Custom = custom, ...
                Targets = targets, OutputFile = file);
        end

        function removeIfPresent(file)
            %REMOVEIFPRESENT Tear down a temporary file without throwing.
            if isfile(file)
                delete(file);
            end
        end
    end
end
