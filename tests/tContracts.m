classdef tContracts < matlab.unittest.TestCase
%TCONTRACTS The cross-cutting contracts of component L9.3.
%   Class map (every test declares its class in its own H1 comment):
%     [CONTRACT]  the documented interface and the documented numerics
%
%   WHAT THIS FILE CARRIES, AND WHAT IT DELIBERATELY POINTS AT INSTEAD.
%   L9.3 lists eleven items in two groups. Re-asserting one that is already
%   discharged would be the duplication this stage exists to remove, so the
%   three below are POINTED AT rather than repeated, and tThePointersStillLand
%   fails if the thing pointed at stops existing - a pointer that rots is
%   worse than no pointer:
%
%     item 4  substitutability      tAlternatives, and the handover says so
%                                   in as many words: "L9.3 item 4 is
%                                   discharged by this test, not duplicated
%                                   later; when tContracts.m is written it
%                                   points here."
%     item 6  immutability          tGjOptions.tImmutability and
%                                   tSolution.tImmutability
%     item 7  no version literals   gjToolboxBuild.scanHardcodedVersions,
%                                   which the gate runs as a static check,
%                                   with tVersionInfo proving it is not
%                                   vacuous by planting a literal
%
%   THE CONTRACTION CONTRACTS ARE HERE, items 8 to 11, and two of them do not
%   say what the component text asked for. That text was written before the
%   measurements existed; where the two disagree the measurement wins, and
%   decision D-214 records why in each case. The interface contracts, items 1
%   to 3 and 5, are a separate round.
%
%   SYNTAX
%     results = runtests('tContracts')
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
%     The numerical contracts are measured on fixtures.leoState against the
%     step sizes a POD run would actually use, because a contraction bound
%     asserted on a fixture nobody integrates is a bound about nothing.
%
%   EXAMPLE
%     runtests('tContracts', 'Tag', 'contract')
%
%   See also TALTERNATIVES, TSTARTUP, TSTEP, GJTOOLBOX.CORESTEP.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-16 20:30 UTC by Claude (Anthropic).

    properties (Constant)
        % THE STEP THE CONTRACTS ARE ASSERTED AT, and it is one a POD run
        % would use: 23.7 steps per period on the LEO fixture, where the
        % measured relative accuracy at order 8 is 1.5e-9.
        Step = 240
    end

    methods (TestClassSetup)
        function addPaths(tc)
            import matlab.unittest.fixtures.PathFixture
            here = fileparts(mfilename('fullpath'));
            tc.applyFixture(PathFixture(fullfile(fileparts(here), ...
                'toolbox')));
            tc.applyFixture(PathFixture(here));
        end
    end

    methods (Static)
        function [dyn, s] = leo()
            %LEO The fixture and a prepared model, in one place.
            s = fixtures.leoState();
            dyn = gjToolbox.Dynamics(gjToolbox.referenceTwoBody(s.Mu));
            dyn = dyn.prepare(struct());
        end

        function [state, out] = arc(dyn, s, order, h, nSteps, iters)
            %ARC One startup and one stepping run, at a stated order and step.
            C = gjToolbox.coeffTables(order);
            g = gjToolbox.Grid.fromSeconds(h, C.M - 1 + nSteps);
            st = gjToolbox.coreStartup(dyn, g, s.R0, s.V0, C);
            [state, out] = gjToolbox.coreStep(dyn, g, st, C, ...
                CorrectorIters = iters);
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'contract'})

        function tEveryOrderContractsFarInsideTheBound(tc)
            % [CONTRACT] L9.3 ITEM 8. The corrector's contraction factor is
            % what makes PECE legitimate: one corrector pass is enough only
            % if the iteration it truncates was going to converge anyway.
            % 0.5 is the threshold gjToolbox.selectStep itself uses to mark a
            % candidate unstable and gjToolbox.coreStep warns above, so this
            % asserts the number the shipped code acts on rather than a
            % number invented here.
            %
            % MEASURED ON THE LEO FIXTURE AT h = 240: theta runs from 0.0073
            % at order 4 to 0.0121 at order 6, every order between them
            % inside that range. The bound is not a near thing - the worst
            % is forty times inside it - and that is worth asserting
            % precisely because a regression here would be silent.
            [dyn, s] = tContracts.leo();
            for order = 4:12
                [~, out] = tContracts.arc(dyn, s, order, tContracts.Step, ...
                    10, 3);
                tc.verifyLessThan(out.Theta, 0.5, sprintf( ...
                    'order %d: theta %.4g at h = %d', order, out.Theta, ...
                    tContracts.Step));
                tc.verifyGreaterThanOrEqual(out.Theta, 0, sprintf( ...
                    'order %d: theta must not be negative', order));
            end
        end

        function tNoStepThatRunsIsOutsideTheContractionBound(tc)
            % [CONTRACT] L9.3 ITEM 10's SECOND HALF, AND IT IS NOT WHAT THE
            % COMPONENT TEXT ASKED FOR. That text wants PECE and PECEC shown
            % DIVERGING when theta > 1. Since decision D-213 that regime is
            % unreachable, which is a stronger guarantee than a demonstration
            % of what happens inside it: you cannot get there to diverge.
            %
            % MEASURED BY SWEEPING, not argued. Of 59 step sizes from 200 s
            % to 6000 s at order 8, ten ran - worst theta 0.0246, twenty
            % times inside the bound - and every other one was REFUSED BY
            % NAME, either startup:noConvergence or startup:unresolved. A
            % step that would not contract does not run, so there is nothing
            % to demonstrate divergence with.
            [dyn, s] = tContracts.leo();
            % CAPTURED ONCE AND RESTORED ONCE, and that is not a style
            % preference. Capturing inside the loop would re-capture the
            % ALREADY DISABLED state on the second pass and restore to it at
            % the end, leaving warnings off for everything that ran
            % afterwards. The interactive sweep that produced the numbers in
            % this test's comment did exactly that, and the next gate run
            % failed eight verifyWarning tests in four unrelated classes -
            % a cluster of unrelated failures sharing one symptom, which is
            % session state rather than code.
            ws = warning('off', 'all');
            restore = onCleanup(@() warning(ws));
            ran = 0;
            worst = 0;
            for h = 200:100:6000
                try
                    [~, out] = tContracts.arc(dyn, s, 8, h, 6, 3);
                    ran = ran + 1;
                    worst = max(worst, out.Theta);
                    tc.verifyLessThan(out.Theta, 0.5, sprintf( ...
                        'h = %g ran with theta %.4g', h, out.Theta));
                catch err
                    % REFUSAL IS THE PASS CONDITION HERE, but only a refusal
                    % that says which of the two things went wrong. An
                    % arbitrary error would mean the sweep found a crash.
                    tc.verifyTrue(ismember(err.identifier, ...
                        ["gjToolbox:startup:noConvergence", ...
                         "gjToolbox:startup:unresolved"]), sprintf( ...
                        'h = %g failed with an unexpected %s: %s', h, ...
                        err.identifier, err.message));
                end
            end
            tc.verifyGreaterThan(ran, 0, ...
                'the sweep must contain steps that actually run');
            tc.verifyLessThan(worst, 0.5, sprintf( ...
                'worst theta over every step that ran: %.4g', worst));
        end

        function tTheTwoCorrectorPoliciesAgreeWithinTheReportedError(tc)
            % [CONTRACT] L9.3 ITEM 10's FIRST HALF, AND THE QUANTITATIVE
            % JUSTIFICATION FOR THE "auto" POLICY. If a second corrector
            % iteration moved the answer by more than the method's own local
            % truncation error, truncating at one would be throwing away
            % something that mattered. It does not.
            %
            % THE TOLERANCE IS A CLAIM ABOUT WHICH ERROR DOMINATES, which is
            % what rule R6 asks of one. Measured at h = 240 on the LEO
            % fixture, the PECE-to-PECEC difference divided by the REPORTED
            % LteMax is 0.762, 1.014, 0.771, 0.824 and 0.852 at orders 4, 6,
            % 8, 10 and 12. The difference is the truncation error, to within
            % a factor of about one. The bound below is 1.5 - half as much
            % again as the worst measured - and it is a bound on a RATIO, so
            % it does not need restating when a fixture or a step changes.
            [dyn, s] = tContracts.leo();
            for order = 4:2:12
                [pece, ~] = tContracts.arc(dyn, s, order, ...
                    tContracts.Step, 12, 1);
                [pecec, out] = tContracts.arc(dyn, s, order, ...
                    tContracts.Step, 12, 2);
                moved = max(abs(pece.R(:) - pecec.R(:)));
                tc.verifyGreaterThan(out.LteMax, 0, sprintf( ...
                    'order %d: there must be a reported error to compare', ...
                    order));
                tc.verifyLessThan(moved, 1.5 * out.LteMax, sprintf( ...
                    ['order %d: the second corrector moved the answer by ' ...
                     '%.4g, against a reported LteMax of %.4g'], ...
                    order, moved, out.LteMax));
            end
        end

        function tStartupConvergesAtEveryOrderItSupports(tc)
            % [CONTRACT] L9.3 ITEM 11's FIRST HALF, over the whole supported
            % range rather than the four orders that were covered. The error
            % half - that failing to converge ERRORS rather than exiting a
            % loop quietly, as v1.8 did - is discharged by
            % tStartup.tNonConvergenceErrors and is not repeated here.
            %
            % AND THE MARGIN IS ASSERTED, NOT JUST THE OUTCOME. Measured at
            % h = 240 the iteration count climbs with order: 7 at order 4, 8
            % at order 8, 11 at orders 13 and 14, against a MaxIter of 12.
            % At h = 360 - still a usable step - order 8 takes all twelve.
            % Asserting only "it converged" would let that margin reach zero
            % without anything noticing, and the first sign would be a
            % spurious noConvergence in someone's run.
            %
            % THE MARGIN ASSERTION IS ONE ITERATION FROM THE MEASUREMENT AND
            % THAT IS DELIBERATE. Orders 13 and 14 take 11 of 12 here, so a
            % platform that needed one more would fail this. That is the
            % outcome wanted: an iteration count that differs between
            % Windows and a hosted Linux runner is a real finding about the
            % convergence test, not something to absorb into a looser bound
            % before anyone has seen it.
            [dyn, s] = tContracts.leo();
            maxIter = 12;
            for order = 4:14
                C = gjToolbox.coeffTables(order);
                g = gjToolbox.Grid.fromSeconds(tContracts.Step, C.M - 1 + 6);
                [~, rep] = gjToolbox.coreStartup(dyn, g, s.R0, s.V0, C);
                tc.verifyLessThanOrEqual(rep.Iterations, maxIter, sprintf( ...
                    'order %d took %d iterations', order, rep.Iterations));
                tc.verifyLessThanOrEqual(rep.Iterations, maxIter - 1, ...
                    sprintf(['order %d took %d of %d iterations: the ' ...
                        'budget is down to its last one'], ...
                        order, rep.Iterations, maxIter));
                tc.verifyLessThan(rep.Residual, 1e-12, sprintf( ...
                    'order %d converged to %.4g', order, rep.Residual));
            end
        end

        function tThePointersStillLand(tc)
            % [CONTRACT] Items 4, 6 and 7 are discharged elsewhere and this
            % class points at them rather than repeating them. A POINTER THAT
            % ROTS IS WORSE THAN NO POINTER: if one of these is renamed or
            % deleted, the item silently stops being covered and the class
            % help above becomes a lie. This fails instead.
            here = fileparts(mfilename('fullpath'));
            expected = [ ...
                "tAlternatives", "tEverySubstitutableIntegratorReturnsTheSameThing"
                "tGjOptions",    "tImmutability"
                "tSolution",     "tImmutability"
                "tVersionInfo",  "tNoHardCodedVersionLiteralsInRepository"];
            for k = 1:size(expected, 1)
                cls = expected(k, 1);
                file = fullfile(here, cls + ".m");
                tc.verifyTrue(isfile(file), sprintf( ...
                    'item pointer: %s is gone', cls));
                names = string({matlab.unittest.TestSuite.fromFile(file).Name});
                tc.verifyTrue(any(contains(names, expected(k, 2))), sprintf( ...
                    'item pointer: %s no longer has %s', cls, expected(k, 2)));
            end
            % And item 7's static scanner, which is not a test at all.
            tc.verifyTrue(isfile(fullfile(fileparts(here), 'tools', ...
                '+gjToolboxBuild', 'scanHardcodedVersions.m')), ...
                'item 7 pointer: the version scanner is gone');
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'property'})

        function tContractionFallsWithTheStepWhereItIsMeasurable(tc)
            % [PROPERTY] L9.3 ITEM 9, AND NOT AT THE 20 PER CENT THE
            % COMPONENT TEXT ASKS FOR. That figure cannot be met with the
            % shipped instrument and the reason is structural rather than a
            % tolerance choice (decision D-214): theta is a WORST CASE over
            % the arc, and at order 7 and above a realistic LEO step drives
            % the corrector below the roundoff floor after a single
            % correction, leaving no second rate to form a ratio from.
            %
            % MEASURED, 240 TO 120 AT A MATCHED STEP COUNT: 5.9, 4.1, 6.7 at
            % orders 4, 5, 6 - and then 4.2, 1.65, 0.43 at orders 7, 8, 9,
            % where a contraction factor GROWS as the step halves, which a
            % contraction factor cannot do. Raising the floor guard to
            % 1e6*eps as a probe makes orders 7 to 12 report exactly zero,
            % identifying those values as ratios of roundings.
            %
            % SO THE CLAIM IS ASSERTED ONLY WHERE IT CAN BE MEASURED, orders
            % 4 to 6, with a band of two to eight around the h^2 factor of
            % four - the same band, for the same reason, that
            % tStep.tContractionIsFarInsideTheBound chose at order 8.
            % Widening it further would not be conservatism, it would be
            % giving up the claim.
            [dyn, s] = tContracts.leo();
            for order = 4:6
                theta = zeros(1, 2);
                for k = 1:2
                    [~, out] = tContracts.arc(dyn, s, order, ...
                        tContracts.Step / 2 ^ (k - 1), 10, 3);
                    theta(k) = out.Theta;
                end
                tc.verifyGreaterThan(theta(2), 0, sprintf( ...
                    ['order %d: theta at the finer step is at the ' ...
                     'roundoff floor, so the ratio below would be noise'], ...
                    order));
                ratio = theta(1) / theta(2);
                tc.verifyGreaterThan(ratio, 2, sprintf( ...
                    'order %d: theta fell by %.3f when the step halved', ...
                    order, ratio));
                tc.verifyLessThan(ratio, 8, sprintf( ...
                    'order %d: theta fell by %.3f when the step halved', ...
                    order, ratio));
            end
        end
    end
end
