classdef tLte < matlab.unittest.TestCase
%TLTE Tests for the local error estimator and the smoothness monitor.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    an identity that must hold for all inputs in a set
%     [CONTRACT]    the documented interface: shapes, identifiers, gate rules
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [SPEED]       cost, in force evaluations first and seconds second
%     [REGRESSION]  frozen fixture comparison
%
%   THE COEFFICIENT IS THE POINT. The textbook Milne device uses
%   c_c/(c_p - c_c) with the constants of the quantity being estimated. In
%   the SUMMED form that is wrong for position: the seed carries its own
%   VELOCITY defect into S through s, so the position corrector's defect is
%   governed by vCorrect. Using rCorrect there is wrong by a factor of six
%   at order 8 - large enough to matter, small enough to look plausible -
%   and tFactorSixIsNotAvailable asserts that the two coefficients are far
%   enough apart that the test can tell them apart.
%
%   SYNTAX
%     results = runtests('tLte')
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
%     The local error is measured from a stencil seeded with KEPLER TRUTH at
%     every node, not from a startup. A startup's own error propagates into
%     the step and would be counted as part of the local error, which is how
%     the first version of this measurement came out six times high - and
%     would have "confirmed" the wrong coefficient.
%
%   EXAMPLE
%     runtests('tLte', 'Tag', 'precision')
%
%   See also GJTOOLBOX.INTERNAL.CORELTE, GJTOOLBOX.INTERNAL.CORESMOOTHNESS,
%   GJTOOLBOX.COEFFVERIFY.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-10 18:10 UTC by Claude Opus 5 (Anthropic).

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
    methods (Test, TestTags = {'precision'})

        function tEstimateMatchesTheTrueLocalError(tc)
            % [PRECISION] Within a factor of two, over three decades of h.
            % THE STEP RANGE IS BOUNDED FROM BELOW BY THE ORACLE, not by
            % the estimator. At order 12 and h = 60 the true local error is
            % 8e-11 m, which is below gjToolbox.referenceKepler's own
            % 2.6e-15 relative floor - so a finer step here would be
            % measuring the oracle. Measured ratios over this range: 1.00
            % to 1.02 at order 4, 0.80 to 1.00 at order 6, 0.78 to 0.91 at
            % order 8.
            for order = [4 6 8]
                for h = [240 120 60]
                    [rPred, rCorr, vPred, vCorr, truth] = ...
                        tLte.oneTruthSeededStep(order, h);
                    C = gjToolbox.coeffTables(order);
                    est = gjToolbox.internal.coreLte(rPred, rCorr, vPred, vCorr, ...
                        C, h);
                    trueErr = norm(rCorr - truth);
                    ratio = norm(est.position) / trueErr;
                    tc.verifyGreaterThan(ratio, 0.5, sprintf( ...
                        'order %d, h = %g: estimate %.3e, true %.3e', ...
                        order, h, norm(est.position), trueErr));
                    tc.verifyLessThan(ratio, 2, sprintf( ...
                        'order %d, h = %g: estimate %.3e, true %.3e', ...
                        order, h, norm(est.position), trueErr));
                end
            end
        end

        function tEstimateScalesAsHToTheOrderPlusThree(tc)
            % [PRECISION] The POSITION local error is O(h^(order+3)).
            %   P-16 says order+2. It is order+3: the LOCAL error of a
            %   second-order method with an order+1 point stencil carries
            %   one power of h more than the global one, and the global one
            %   is order+2 rather than order. Measured as a fitted slope.
            % ORDERS 4 AND 6 ONLY, and the reason is asymptotics rather
            % than convenience: at order 8 and above the estimate reaches
            % the roundoff floor before the slope settles, so a fit there
            % measures the floor. Scanned slopes at order 4 over
            % h = 480..15 are 7.34, 7.02, 6.96, 6.97, 6.98 - the first is
            % pre-asymptotic and the range below picks the settled part.
            for order = [4 6]
                hs = [120 60 30];
                mags = zeros(size(hs));
                for k = 1:numel(hs)
                    [rPred, rCorr, vPred, vCorr] = ...
                        tLte.oneTruthSeededStep(order, hs(k));
                    C = gjToolbox.coeffTables(order);
                    est = gjToolbox.internal.coreLte(rPred, rCorr, vPred, vCorr, ...
                        C, hs(k));
                    mags(k) = norm(est.position);
                end
                slopes = log(mags(1:end - 1) ./ mags(2:end)) ./ ...
                    log(hs(1:end - 1) ./ hs(2:end));
                tc.verifyEqual(mean(slopes), order + 3, 'AbsTol', 0.4, ...
                    sprintf('order %d: slopes %s', order, ...
                    mat2str(slopes, 3)));
            end
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'contract'})

        function tFactorSixIsNotAvailable(tc)
            % [CONTRACT] The two candidate coefficients are far apart.
            %   Without this, "the estimate is within a factor of two"
            %   would not distinguish the right coefficient from the
            %   textbook one and the precision test above would prove
            %   nothing.
            for order = [4 8 12]
                C = gjToolbox.coeffTables(order);
                E = C.errorConst;
                textbook = E.rCorrect / (E.rPredict - E.rCorrect);
                correct = E.vCorrect / (E.rPredict - E.rCorrect);
                tc.verifyGreaterThan(abs(correct / textbook), 3, ...
                    sprintf('order %d', order));
            end
        end

        function tTheQuotedFactorIsTheTablesOwn(tc)
            % [CONTRACT] The help's factor between the textbook coefficient
            %   rCorrect/(rPredict - rCorrect) and the right one is
            %   vCorrect/rCorrect from the shipped error constants (decision
            %   D-294). ORACLE: C.errorConst, exact rationals rounded once.
            %   MEASURED: 3.7039 at order 8 (6.33 at order 2, 3.40 at 14);
            %   the help said "a factor of six at order 8". TOL 5e-3: the
            %   help quotes two decimals.
            E = gjToolbox.coeffTables(8).errorConst;
            tc.verifyEqual(E.vCorrect / E.rCorrect, 3.70, 'AbsTol', 5e-3);
            text = fileread(which('gjToolbox.internal.coreLte'));
            tc.verifyTrue(contains(text, '3.70 at order'), ...
                'coreLte help does not quote the measured factor');
            tc.verifyFalse(contains(text, 'factor of six'), ...
                'coreLte help still quotes a factor of six');
        end

        function tSizeMismatchIsRefused(tc)
            % [CONTRACT] Four arrays, one shape.
            C = gjToolbox.coeffTables(8);
            tc.verifyError(@() gjToolbox.internal.coreLte(zeros(3, 1), ...
                zeros(3, 2), zeros(3, 1), zeros(3, 1), C, 60), ...
                'gjToolbox:lte:size');
        end

        function tNoForceEvaluations(tc)
            % [SPEED] The estimator is free: it evaluates nothing.
            dyn = gjToolbox.Dynamics(gjToolbox.referenceTwoBody(tLte.Mu));
            dyn = dyn.prepare(struct());
            before = dyn.Budget.total;
            C = gjToolbox.coeffTables(8);
            gjToolbox.internal.coreLte(ones(3, 1), 1.001 * ones(3, 1), ...
                ones(3, 1), ones(3, 1), C, 60);
            tc.verifyEqual(dyn.Budget.total, before);
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'unit'})

        function tSmoothnessFiresOnAnInjectedStep(tc)
            % [UNIT] A step discontinuity, and a smooth arc, separated.
            %   A step function's highest difference is the binomial sum,
            %   which is 2^order - 256 at order 8 - so the two populations
            %   are more than an order of magnitude apart on either side of
            %   the threshold of 10.
            C = gjToolbox.coeffTables(8);
            smooth = tLte.smoothWindow(C);
            history = [];
            for k = 1:20
                flag = gjToolbox.internal.coreSmoothness(smooth + 1e-3 * k, C, ...
                    history);
                history = flag.History;
            end
            tc.verifyFalse(flag.SuspectDiscontinuity, ...
                'the monitor fired on a smooth arc');

            jumped = smooth;
            jumped(:, end) = jumped(:, end) + 1;
            flag = gjToolbox.internal.coreSmoothness(jumped, C, history);
            tc.verifyTrue(flag.SuspectDiscontinuity, ...
                'the monitor missed a step discontinuity');
            tc.verifyGreaterThan(flag.Ratio, 10);
        end

        function tTheSequenceFormFlagsTheWindowsThatHoldAStep(tc)
            % [UNIT] D-193. One call over a whole run of samples, oldest
            %   first, flags exactly the windows a step falls inside, and its
            %   value for each window is the one-window call's, to the bit.
            %   The samples are a rotating unit vector at 0.5 rad per step,
            %   whose 8th difference is about 3e-3 and steady, so the step of
            %   1 in sample 60 stands out by three orders of magnitude.
            C = gjToolbox.coeffTables(8);
            M = C.M;
            u = 0:99;
            A = [sin(0.5 * u); cos(0.5 * u); zeros(1, 100)];
            A(1, 60:end) = A(1, 60:end) + 1;
            flag = gjToolbox.internal.coreSmoothness(A, C);
            windows = 1:(100 - M + 1);
            holds = windows <= 59 & windows + M - 1 >= 60;
            % THE FIRST WINDOW THE STEP ENTERS IS FLAGGED, and nothing outside
            % the windows that hold it is. Inside them the step-to-step ratio
            % falls as the binomial weights level off, so not every one of
            % them is flagged, and a run is counted once by its callers.
            tc.verifyEqual(find(flag.SuspectDiscontinuity, 1), 52, ...
                'the step was not flagged where it enters');
            tc.verifyFalse(any(flag.SuspectDiscontinuity & ~holds), ...
                'a window without the step was flagged');
            for w = windows
                one = gjToolbox.internal.coreSmoothness(A(:, w:w + M - 1), C);
                tc.verifyEqual(flag.Difference(w), one.Difference, ...
                    'AbsTol', 0, sprintf('window %d', w));
            end
            tc.verifyNumElements(flag.History, 8, ...
                'the history is not the trailing window');
        end

        function tSmoothnessReportsWithoutHistory(tc)
            % [UNIT] One sample cannot be anomalous, and it says so.
            C = gjToolbox.coeffTables(8);
            flag = gjToolbox.internal.coreSmoothness(tLte.smoothWindow(C), C);
            tc.verifyFalse(flag.SuspectDiscontinuity);
            tc.verifyTrue(isnan(flag.Ratio));
            tc.verifyNumElements(flag.History, 1);
        end

        function tSmoothnessRefusesAWrongWindow(tc)
            % [CONTRACT] The window must match the stencil.
            C = gjToolbox.coeffTables(8);
            tc.verifyError(@() gjToolbox.internal.coreSmoothness(zeros(3, 4), C), ...
                'gjToolbox:smoothness:size');
        end
    end

    % =====================================================================
    methods (Static)

        function v0 = velocity()
            v0 = [0; sqrt(tLte.Mu / 6.878e6 * 1.1); 0];
        end

        function W = smoothWindow(C)
            %SMOOTHWINDOW A window sampled from a smooth function.
            u = 0:(C.M - 1);
            W = [sin(0.1 * u); cos(0.1 * u); 0.5 * sin(0.05 * u)];
        end

        function [rPred, rCorr, vPred, vCorr, truth] = ...
                oneTruthSeededStep(order, h)
            %ONETRUTHSEEDEDSTEP One step from a stencil seeded with truth.
            %   A startup's own error would otherwise be counted as part of
            %   the local error.
            C = gjToolbox.coeffTables(order);
            M = C.M;
            mu = tLte.Mu;
            r0 = tLte.R0;
            v0 = tLte.velocity();
            tTop = 3600;

            nodes = -(M - 1):0;
            A = zeros(3, 1, M);
            for k = 1:M
                [rk, ~] = gjToolbox.referenceKepler(r0, v0, ...
                    tTop + nodes(k) * h, mu);
                A(:, :, k) = -mu * rk / norm(rk) ^ 3;
            end
            [rTop, vTop] = gjToolbox.referenceKepler(r0, v0, tTop, mu);

            Aw = reshape(A, 3, M);
            sTop = vTop / h - Aw * C.bSummed(end, :).';
            STop = rTop / h ^ 2 - Aw * C.aSummed(end, :).';
            % THE STEP ADVANCES sHalf BEFORE IT CONTRACTS ANYTHING, and
            % this fixture has to do the same or it is not reproducing a
            % step. The kernel's state is sHalf_n = s_n - a_n/2; the value
            % every predictor and corrector row multiplies is
            % sHalf_(n+1) = sHalf_n + a_n = s_n + a_n/2, which is what
            % closes before a_(n+1) exists. Using sHalf_n here left every
            % quantity short by exactly a_n, an error of h^2*|a| - which
            % is why the "true local error" came out proportional to h^2
            % and identical at every order, a scaling defect wearing a
            % truncation error's clothes.
            sHalfNext = sTop + A(:, :, end) / 2;
            Snext = STop + sHalfNext;

            rPred = h ^ 2 * (Snext + Aw * C.aPredict(:));
            vPred = h * (sHalfNext + Aw * C.bPredictStep(:));
            aNext = -mu * rPred / norm(rPred) ^ 3;
            Aw2 = [Aw(:, 2:end), aNext];
            rCorr = h ^ 2 * (Snext + Aw2 * C.aCorrect(:));
            vCorr = h * (sHalfNext + aNext / 2 + Aw2 * C.bCorrect(:));

            truth = gjToolbox.referenceKepler(r0, v0, tTop + h, mu);
        end
    end
end
