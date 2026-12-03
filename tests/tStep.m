classdef tStep < matlab.unittest.TestCase
%TSTEP Tests for the summed Gauss-Jackson stepping loop.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    an identity that must hold for all inputs in a set
%     [CONTRACT]    the documented interface: shapes, identifiers, gate rules
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [SPEED]       cost, in force evaluations first and seconds second
%     [REGRESSION]  frozen fixture comparison
%
%   THE NUMBERS HERE ARE THE ONES THE PYTHON MIRROR MEASURED FIRST. Every
%   claim in this class was established in tools/python/gj_kernel_mirror
%   before a line of the MATLAB kernel existed, and test_l0_mirror gates the
%   same values on the static tier. If the two tiers ever disagree, one of
%   them is wrong and the disagreement is the finding - which is the whole
%   reason for having two.
%
%   THE ORDER OF CONVERGENCE IS order+2, NOT order. P-14 says 2^order per
%   halving; measurement says 2^(order+2), with fitted slopes 6.04, 7.90,
%   10.16, 12.12 and 14.05 at orders 4, 6, 8, 10 and 12 on a two-body arc.
%   "Order" in this toolbox names the DEGREE THE COEFFICIENTS ARE EXACT FOR,
%   and a stencil of order+1 points integrating a second-order equation
%   directly is of global order order+2 in position. The two differ by two
%   and always have; the specification was written without measuring.
%
%   SYNTAX
%     results = runtests('tStep')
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
%     Every step-size range is chosen per order to stay above the roundoff
%     floor AND inside the asymptotic regime. Outside either, a fitted slope
%     measures the fit rather than the method - which is how the first
%     attempt at this test read 1.2 orders high at order 10.
%
%   EXAMPLE
%     runtests('tStep', 'Tag', 'precision')
%
%   See also GJTOOLBOX.INTERNAL.CORESTEP, GJTOOLBOX.INTERNAL.CORESTARTUP.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-10 18:10 UTC by Claude Opus 5 (Anthropic).

    properties (Constant)
        Mu = 3.986004418e14;
        R0 = [6.878e6; 0; 0];
    end

    properties (TestParameter)
        polyOrder = {4, 8, 13};
        convOrder = {4, 6, 8, 10, 12};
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

    % =====================================================================
    methods (Test, TestTags = {'property'})

        function tPolynomialExactness(tc, polyOrder)
            % [PROPERTY] THE definitive kernel test.
            %   For an acceleration that is a polynomial of degree <= order
            %   the summed recursions are exact, so the arc is reproduced to
            %   roundoff and not to a tolerance. An ODD order is included
            %   because the trailing-node convention is exercised nowhere
            %   else.
            h = 0.5;
            t0 = 3;
            N = 20;
            for d = 0:polyOrder
                % The grid has no epoch, so its offsets start at zero and
                % t0 is folded into the acceleration. That keeps absolute
                % time out of the grid entirely, which is rule R3.
                acc = @(t, R, V) (t0 + t) .^ d .* ones(size(R));
                rt = @(t) t ^ (d + 2) / ((d + 1) * (d + 2));
                vt = @(t) t ^ (d + 1) / (d + 1);
                r = tStep.march(polyOrder, acc, rt(t0), vt(t0), h, N);
                want = rt(t0 + N * h);
                tc.verifyEqual(r, want, 'RelTol', 1e-13, sprintf( ...
                    'order %d, degree %d', polyOrder, d));
            end
        end

        function tOrderOfConvergence(tc, convOrder)
            % [PROPERTY] The measured slope is order+2, within +-0.3.
            cases = containers.Map( ...
                {4, 6, 8, 10, 12}, ...
                {{3600, [120 90 60]}, {3600, [90 60 45]}, ...
                 {3600, [120 90 60]}, {3600, [180 120]}, ...
                 {86400, [240 180 120]}});
            spec = cases(convOrder);
            T = spec{1};
            hs = spec{2};
            truth = gjToolbox.referenceKepler(tStep.R0, tStep.velocity(), ...
                T, tStep.Mu);

            errs = zeros(1, numel(hs));
            steps = zeros(1, numel(hs));
            for k = 1:numel(hs)
                N = round(T / hs(k));
                steps(k) = T / N;
                r = tStep.kepler(convOrder, steps(k), N);
                errs(k) = norm(r - truth) / norm(tStep.R0);
            end
            slopes = log(errs(1:end - 1) ./ errs(2:end)) ./ ...
                log(steps(1:end - 1) ./ steps(2:end));
            measured = mean(slopes);
            tc.verifyEqual(measured, convOrder + 2, 'AbsTol', 0.3, ...
                sprintf('order %d: slope %.2f, errors %s', convOrder, ...
                measured, mat2str(errs, 3)));
        end

        function tRingBufferWrapMatchesANaiveReference(tc)
            % [UNIT] Exactly M, M+1 and 3M+1 steps, bit for bit.
            %   Two ring-buffer bugs are the classic failure here, and both
            %   of them are invisible for fewer than M steps.
            order = 8;
            M = order + 1;
            for N = [M, M + 1, 3 * M + 1]
                ring = tStep.kepler(order, 60, N + order);
                naive = tStep.keplerNaive(order, 60, N + order);
                tc.verifyEqual(ring, naive, 'AbsTol', 0, sprintf( ...
                    '%d steps: the ring and the naive window disagree', N));
            end
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'precision'})

        function tVelocityDependentForceKeepsTheOrder(tc)
            % [PRECISION] A force that reads V converges at Order + 2.
            %   THE VELOCITY ROWS WERE UNTESTED: every other test's force
            %   reads only R, so three faults that cut the method to order 2
            %   for a drag-like force - bPredict for bPredictStep in the
            %   predictor, the corrector's Vp contraction dropped, aSummed
            %   for bSummed in the startup velocity - each left the gate
            %   green (decision D-259). ORACLE: the exact solution of the
            %   damped oscillator x'' = -w^2 x - c x'. Measured at order 8:
            %   8.35e-05 m at h = 120 s and 6.47e-08 m at h = 60 s, slope
            %   10.3; the faults give slope 2.0 and 319 m / 1.8e3 m at 60 s.
            %   Bounds: slope above 8 (Order + 2 less the pre-asymptotic
            %   margin) and 1e-06 m at 60 s (15x measured, 3e8x below a
            %   fault).
            e120 = tStep.dampedError(8, 120);
            e60 = tStep.dampedError(8, 60);
            tc.verifyLessThan(e60, 1e-6, sprintf('error at h = 60 s: %.3g m', e60));
            tc.verifyGreaterThan(log2(e120 / e60), 8, ...
                sprintf('slope %.2f', log2(e120 / e60)));
        end

        function tVelocityDependentForceAtHighOrder(tc)
            % [PRECISION] The same oracle at order 12, h = 120 s.
            %   Measured 1.98e-08 m; the predictor fault of D-259 gives
            %   8.1e+03 m. Bound 1e-06 m, 50x measured.
            e = tStep.dampedError(12, 120);
            tc.verifyLessThan(e, 1e-6, sprintf('error %.3g m', e));
        end

        function tTimeReversibility(tc)
            % [PRECISION] Reversing does not AMPLIFY the error.
            %   P-14 asks for reversibility "to the roundoff floor". It is
            %   not, and cannot be: a predictor-corrector with a ONE-SIDED
            %   predictor is not time-symmetric, so the return error is
            %   bounded by the one-way truncation error rather than by
            %   roundoff. Measured returns are 3.3e-9, 3.3e-11 and 3.9e-13
            %   at orders 4, 6 and 8, in every case smaller than the one-way
            %   error - which is the honest claim, and the one asserted.
            T = 3600;
            N = 60;
            h = T / N;
            truth = gjToolbox.referenceKepler(tStep.R0, tStep.velocity(), ...
                T, tStep.Mu);
            for order = [4 6 8 12]
                [r1, v1] = tStep.kepler(order, h, N);
                oneway = norm(r1 - truth) / norm(tStep.R0);
                r2 = tStep.keplerFrom(order, -h, N, r1, v1, T);
                back = norm(r2 - tStep.R0) / norm(tStep.R0);
                tc.verifyLessThanOrEqual(back, 1.5 * max(oneway, 1e-14), ...
                    sprintf('order %d: return %.2e, one-way %.2e', ...
                    order, back, oneway));
            end
        end

        function tFiveDayEnergyDrift(tc)
            % [PRECISION] The gate in section 7 of the handover.
            %   Order 12, h = 60 s, e = 0.1, five days: measured max drift
            %   2.4e-13 relative, secular slope 1.0e-21 per second, which
            %   extrapolates to 2.7e-15 over a 30-day arc.
            %
            %   THE t-STATISTIC IS THE WRONG INSTRUMENT for "non-secular"
            %   and this test does not use it. With 7200 samples whose
            %   scatter is at roundoff, ANY systematic slope is
            %   significant: the circular case drifts 1.5e-15 in total and
            %   still returns t = 18719. What matters is whether the
            %   secular part, extrapolated over an arc anyone would
            %   actually run, stays below the tolerance.
            order = 12;
            h = 60;
            N = 5 * 86400 / h;
            [~, ~, out] = tStep.kepler(order, h, N);
            R = squeeze(out.R(:, 1, :));
            V = squeeze(out.V(:, 1, :));
            inv = gjToolbox.referenceInvariants(R, V, tStep.Mu);
            drift = inv.EnergyDrift;
            tc.verifyLessThan(max(abs(drift)), 1e-12);

            t = out.T(:);
            p = polyfit(t, drift(:), 1);
            tc.verifyLessThan(abs(p(1)) * 30 * 86400, 1e-13, sprintf( ...
                'secular slope %.2e/s extrapolates too far', p(1)));
        end

        function tCompensationEarnsItsPlace(tc)
            % [PRECISION] Over 1e5 steps, compensated against naive.
            %   The mirror measured a ratio of 1350 against P-12's 10. The
            %   naive control is built by zeroing the compensation terms
            %   after every step, which is the same arithmetic with the
            %   correction thrown away.
            order = 8;
            h = 5;
            N = 100000;
            truth = gjToolbox.referenceKepler(tStep.R0, tStep.velocity(), ...
                N * h, tStep.Mu);
            good = tStep.kepler(order, h, N);
            bad = tStep.keplerUncompensated(order, h, N);
            eGood = norm(good - truth) / norm(tStep.R0);
            eBad = norm(bad - truth) / norm(tStep.R0);
            % 394 IN THE MIRROR, AND THE BAR IS 10. The mirror measures
            % 1.03e-14 compensated against 4.05e-12 naive at order 8,
            % h = 5, 1e5 steps. The bar stays at P-12's factor of ten
            % because the CLAIM is "compensation is worth its cost", not
            % "the ratio is 394" - a ratio that moves with the platform's
            % rounding is a measurement to report, not a threshold to
            % assert.
            tc.verifyGreaterThan(eBad / max(eGood, realmin), 10, ...
                sprintf('compensated %.3e, naive %.3e', eGood, eBad));
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'contract'})

        function tForceEvaluationsAreExact(tc)
            % [CONTRACT] PECE costs exactly 2N; PECEC exactly 3N.
            for spec = [struct('iters', 1, 'per', 2), ...
                    struct('iters', 2, 'per', 3)]
                for N = [20 50 100]
                    [~, ~, out] = tStep.kepler(8, 60, N, spec.iters);
                    tc.verifyEqual(out.ForceEvals, spec.per * out.Steps, ...
                        sprintf('CorrectorIters = %d, N = %d', ...
                        spec.iters, N));
                end
            end
        end

        function tPredictorRowMattersByAWholeOrder(tc)
            % [CONTRACT] bPredictStep is not interchangeable with bPredict.
            %   The summed relation puts a_(n+1)/2 inside s_(n+1), which
            %   the predictor extrapolates. Substituting bPredict looks
            %   plausible and loses an order, so the difference is asserted
            %   rather than trusted to a comment.
            C = gjToolbox.coeffTables(8);
            tc.verifyNotEqual(C.bPredictStep, C.bPredict);
            tc.verifyEqual(sum(C.bPredict), 0, 'AbsTol', 1e-13);
            tc.verifyEqual(sum(C.bPredictStep), 0.5, 'AbsTol', 1e-13);
        end

        function tBackwardTargetIsRefused(tc)
            % [CONTRACT] A backward arc is a NEGATIVE STEP, not a
            %   decreasing node index.
            [dyn, g, C, state] = tStep.setup(8, 60, 100);
            tc.verifyError(@() gjToolbox.internal.coreStep(dyn, g, state, C, ...
                LastNode = state.Node - 1), 'gjToolbox:step:node');
        end

        function tBadCorrectorRequestIsRefused(tc)
            % [CONTRACT] A positive integer or "auto", and nothing else.
            [dyn, g, C, state] = tStep.setup(8, 60, 100);
            tc.verifyError(@() gjToolbox.internal.coreStep(dyn, g, state, C, ...
                CorrectorIters = 0), 'gjToolbox:step:corrector');
            tc.verifyError(@() gjToolbox.internal.coreStep(dyn, g, state, C, ...
                CorrectorIters = "maybe"), 'gjToolbox:step:corrector');
        end

        function tATargetPastTheGridIsRefused(tc)
            % [CONTRACT] The stepper stays on the grid it was given (D-285).
            %   Measured before: LastNode = 1000 on a 100-step grid was
            %   stepped to, silently past the span the grid describes. A
            %   fractional node is not a node either.
            [dyn, g, C, state] = tStep.setup(8, 60, 100);
            tc.verifyError(@() gjToolbox.internal.coreStep(dyn, g, state, C, ...
                LastNode = 1000, Collect = false), 'gjToolbox:step:node');
            tc.verifyError(@() gjToolbox.internal.coreStep(dyn, g, state, C, ...
                LastNode = 50.5, Collect = false), 'gjToolbox:step:node');
            [~, out] = gjToolbox.internal.coreStep(dyn, g, state, C, ...
                LastNode = 100, Collect = false);
            tc.verifyEqual(out.Nodes(end), 100);
        end

        function tACorrectorCapBelowOnePassIsRefused(tc)
            % [CONTRACT] The cap is a whole number of passes (D-285).
            %   Under "auto" MaxCorrectorIters is the loop bound, and 0.5
            %   ran ZERO corrector passes: a predictor-only step whose error
            %   estimate read 0 m. Measured before through propagate on an
            %   order-8 Kepler arc at 60 s: LteMax = 0 m. Inf is no cap.
            [dyn, g, C, state] = tStep.setup(8, 60, 100);
            for cap = [0.5 2.5 Inf]
                tc.verifyError(@() gjToolbox.internal.coreStep(dyn, g, state, C, ...
                    CorrectorIters = "auto", MaxCorrectorIters = cap), ...
                    'gjToolbox:step:corrector');
            end
        end

        function tOutputFcnCanStopTheRun(tc)
            % [CONTRACT] Streaming, and a clean halt at the fifth step.
            %   The callback lets a precise-orbit-determination run
            %   accumulate normal equations without ever materialising the
            %   trajectory, so "it can stop" is part of the contract and
            %   not a convenience.
            [dyn, g, C, state] = tStep.setup(8, 60, 100);
            counter = callCounter();
            [~, out] = gjToolbox.internal.coreStep(dyn, g, state, C, ...
                OutputFcn = @(t, R, V, A) counter.tick());
            tc.verifyTrue(out.Stopped);
            tc.verifyEqual(out.Steps, 5);
            tc.verifyEqual(counter.Count, 5);
        end

        function tContractionIsFarInsideTheBound(tc)
            % [CONTRACT] theta < 0.5 at an advertised step, and it scales
            %   as h^2 - which is the quantitative justification for PECE.
            % h = 240 AND 120, NOT 60 AND 30, AND THE REASON IS THE
            % FLOOR. Theta is only defined while the corrector is still
            % contracting above roundoff (decision D-58), and at order 8
            % it reaches that floor quickly: measured in the mirror over
            % twenty steps, theta is 8.50e-3 at h = 240 with every sample
            % taken, 2.04e-3 at h = 120 with every sample taken, 4.51e-4
            % at h = 60 with a quarter of the samples already below the
            % floor, and at h = 30 there is nothing left to measure at
            % all. This test used to run at 60 and 30 and divided by a
            % theta of zero. Ratio of the two figures above: 4.16, which
            % is the h^2 the assertion below is about.
            thetas = zeros(1, 2);
            for k = 1:2
                h = 240 / 2 ^ (k - 1);
                [~, ~, out] = tStep.kepler(8, h, round(3600 / h), 3);
                thetas(k) = out.Theta;
            end
            tc.verifyGreaterThan(thetas(2), 0, ...
                'theta is at the roundoff floor; the ratio below is noise');
            tc.verifyLessThan(thetas(1), 0.5);
            % Halving h must quarter theta, to within a factor of two.
            ratio = thetas(1) / max(thetas(2), realmin);
            tc.verifyGreaterThan(ratio, 2);
            tc.verifyLessThan(ratio, 8);
        end
    end

    methods (Test, TestTags = {'unit'})

        function tMexCeilingIsUnboundedBelowResolution(tc)
            % [UNIT] The speed tier's ceiling column, on numbers chosen here,
            %   so its arithmetic is checked on every pull request while the
            %   timings stay in the speed tier (decision D-243). A remainder
            %   inside the resolution - zero, negative, or as small as the
            %   noise - is "unbounded"; one outside it is the quotient.
            tc.verifyEqual(tStep.mexCeiling(200, 100, 1), 2);
            tc.verifyEqual(tStep.mexCeiling(169.99, 155, 0.5), ...
                169.99 / (169.99 - 155));
            tc.verifyEqual(tStep.mexCeiling(12.57, 12.57, 0), Inf, ...
                'zero remainder: the old column printed 5.7e16 here');
            tc.verifyEqual(tStep.mexCeiling(12.20, 12.57, 0.3), Inf, ...
                'a negative remainder is not a cost');
            tc.verifyEqual(tStep.mexCeiling(12.60, 12.57, 0.1), Inf, ...
                'a remainder inside the resolution is noise');
            tc.verifyEqual(tStep.ceilingText(Inf), 'unbounded');
            tc.verifyEqual(tStep.ceilingText(1.1), '1.10x');
        end
    end

    % =====================================================================
    % =====================================================================
    methods (Test, TestTags = {'speed'})

        function tInterpreterOverheadPerStep(tc)
            % [SPEED] THE NUMBER THAT DECIDES WHETHER A MEX KERNEL IS WORTH
            %   WRITING, asked for by section 5 since the beginning and never
            %   measured until now (decision D-68). With a zero-cost force
            %   model the only thing left is the stepper itself, so this is
            %   the whole of what a native port could remove.
            %
            %   IT PRINTS RATHER THAN ASSERTS. A wall-clock budget is a ratio
            %   against a baseline on the SAME machine, and the number this
            %   produces is wanted as evidence rather than as a gate; the
            %   ratio it feeds is the next test.
            for n = [3 6]
                us = tStep.microsecondsPerStep(tStep.zeroModel(n), 8, n);
                fprintf('    interpreter overhead, n = %d, m = 1: %.2f us/step\n', ...
                    n, us);
                tc.verifyGreaterThan(us, 0);
            end
        end

        function tMexCeilingAgainstForceModelCost(tc)
            % [SPEED] How much of a step is overhead, at three force-model
            %   costs. The kernel's share is the MOST a MEX port can remove;
            %   what is left is the physics, which a port does not touch.
            %
            %   AND THE PART THAT DECIDES IT. A MEX stepper driving a MATLAB
            %   force-model HANDLE must call back through mexCallMATLAB once
            %   per evaluation, which costs more than the interpreter
            %   overhead it saved. A port pays only when the force model is
            %   ALSO native - which is exactly what the MexEntry of decision
            %   Q1 exists for.
            %
            %   THE CEILING IS PRINTED ONLY WHERE IT IS MEASURED (D-243). It
            %   is us / (us - bare), and when the force model costs less than
            %   the timer can resolve, the denominator is noise: the column
            %   read 1.4e17, 7.5e16 and, for the same two-body row 45 minutes
            %   apart, both 7.6e16 and 2541 (D-109, D-132). The resolution is
            %   MEASURED, not assumed: the zero row is a second measurement of
            %   the bare loop, so |zero - bare| is how far two runs of the
            %   same thing disagree, and each row's median absolute deviation
            %   is its own scatter. A remainder inside that sum prints
            %   "unbounded" - no measurable force-model cost - rather than a
            %   floor, which would print a number nothing measured.
            [bare, bareMad] = tStep.microsecondsPerStep(tStep.zeroModel(3), 8, 3);
            models = {'zero', tStep.zeroModel(3); ...
                'two-body', gjToolbox.referenceTwoBody(tStep.Mu); ...
                'synthetic 100 us', tStep.costlyModel(100)};
            fprintf('    %-18s %10s %10s %12s\n', ...
                'force model', 'us/step', 'overhead', 'MEX ceiling');
            drift = NaN;
            for k = 1:size(models, 1)
                [us, usMad] = tStep.microsecondsPerStep(models{k, 2}, 8, 3);
                if k == 1
                    drift = abs(us - bare);
                end
                share = min(bare / us, 1);
                ceiling = tStep.mexCeiling(us, bare, drift + bareMad + usMad);
                fprintf('    %-18s %10.2f %9.1f%% %12s\n', ...
                    models{k, 1}, us, 100 * share, tStep.ceilingText(ceiling));
                tc.verifyGreaterThan(us, 0);
            end
            fprintf('    resolution: drift %.2f us, scatter %.2f us (bare)\n', ...
                drift, bareMad);
        end
    end

    methods (Static)

        function e = dampedError(order, h)
            %DAMPEDERROR Max |x - x_exact|, m, for x'' = -w^2 x - c x' over 3 h.
            %   w = 2 pi / 5400 s (a LEO period), c = 2e-4 / s, x0 = 7e6 m,
            %   at rest: the exact solution is x0 e^(-c t / 2) (cos(wd t) +
            %   c / (2 wd) sin(wd t)), wd = sqrt(w^2 - c^2 / 4). The gradient
            %   is the exact one, so no fallback warning fires (D-259).
            w = 2 * pi / 5400;
            c = 2e-4;
            x0 = 7e6;
            src = gjToolbox.FunctionHandleSource(@(t, R, V) -w ^ 2 * R - c * V, ...
                StateSize = 3, ...
                Gradient = @(t, r, v) deal(-w ^ 2 * eye(3), -c * eye(3)));
            sol = gjToolbox.propagate(src, [0 10800], [x0; 0; 0], [0; 0; 0], ...
                gjToolbox.Options(Order = order, Step = h));
            wd = sqrt(w ^ 2 - c ^ 2 / 4);
            g = c / 2;
            t = sol.T(:);
            x = x0 * exp(-g * t) .* (cos(wd * t) + g / wd * sin(wd * t));
            e = max(abs(sol.R(:, 1) - x));
        end

        function src = zeroModel(n)
            %ZEROMODEL A force model that costs nothing, to isolate the loop.
            src = gjToolbox.FunctionHandleSource(@(t, R, V) zeros(size(R)), ...
                StateSize = n, Vectorized = "on", ...
                Gradient = @(t, r, v) deal(zeros(n), zeros(n)));
        end

        function src = costlyModel(micros)
            %COSTLYMODEL A model with a controlled cost, standing in for a
            %   spherical-harmonic field. The work is a real reduction so the
            %   optimiser cannot remove it, and the term count is calibrated
            %   once at construction rather than assumed.
            terms = max(1, round(micros * 320));
            % THE GRADIENT IS DECLARED, and it is not decoration: without
            % it the source falls back to central differences and warns
            % gjToolbox:dynamics:fdGradient once. The warning baseline is
            % empty, so that single leak turned the whole gate red on the
            % first run that ever executed this tag - and it was invisible
            % until then because speed is outside the default tag set. The
            % model's acceleration IS point-mass gravity (the harmonic sum
            % is multiplied by zero), so the exact Jacobian applies.
            src = gjToolbox.FunctionHandleSource( ...
                @(t, R, V) -tStep.Mu * R ./ vecnorm(R) .^ 3 + ...
                    0 * sum(sin((1:terms) * 1e-9)), ...
                StateSize = 3, Vectorized = "on", ...
                Gradient = @(t, r, v) tStep.twoBodyGradient(r));
        end

        function [Gr, Gv] = twoBodyGradient(r)
            %TWOBODYGRADIENT The exact point-mass Jacobian, the same one
            %   gjToolbox.referenceTwoBody declares. Gv is exactly zero:
            %   point-mass gravity does not depend on velocity.
            rn = norm(r);
            Gr = tStep.Mu * (3 * (r * r.') / rn ^ 5 - eye(3) / rn ^ 3);
            Gv = zeros(3);
        end

        function [us, spread] = microsecondsPerStep(src, order, n)
            %MICROSECONDSPERSTEP Median over repeats, so one descheduled run
            %   does not become the answer, and the median absolute deviation
            %   of the same repeats, in the same unit, as its scatter.
            h = 60;
            steps = 200;
            repeats = 7;
            dyn = gjToolbox.Dynamics(src, ValidateGradient = false);
            dyn = dyn.prepare(struct());
            g = gjToolbox.Grid.fromSeconds(h, steps + 40);
            C = gjToolbox.coeffTables(order);
            r0 = [6.878e6; zeros(n - 1, 1)];
            v0 = zeros(n, 1);
            v0(2) = sqrt(tStep.Mu / 6.878e6);
            state0 = gjToolbox.internal.coreStartup(dyn, g, r0, v0, C);
            times = zeros(1, repeats);
            for k = 1:repeats
                state = state0;
                t0 = tic;
                gjToolbox.internal.coreStep(dyn, g, state, C, ...
                    LastNode = state.Node + steps, Collect = false, ...
                    EstimateError = false);
                times(k) = toc(t0);
            end
            us = median(times) / steps * 1e6;
            spread = median(abs(times - median(times))) / steps * 1e6;
        end

        function ceiling = mexCeiling(us, bare, resolution)
            %MEXCEILING The most a MEX port could speed a step up, or Inf.
            %   US / (US - BARE): what is left once the stepper's own cost
            %   BARE is removed. When the remainder is not larger than
            %   RESOLUTION it is not measured, and the ceiling is Inf
            %   ("unbounded"), never a quotient of noise (decision D-243).
            remainder = us - bare;
            if remainder > resolution
                ceiling = us / remainder;
            else
                ceiling = Inf;
            end
        end

        function txt = ceilingText(ceiling)
            %CEILINGTEXT The ceiling column: "1.10x", or "unbounded".
            if isinf(ceiling)
                txt = 'unbounded';
            else
                txt = sprintf('%.2fx', ceiling);
            end
        end

        function v0 = velocity()
            %VELOCITY The e = 0.1 perigee velocity for the standard fixture.
            v0 = [0; sqrt(tStep.Mu / 6.878e6 * 1.1); 0];
        end

        function [dyn, g, C, state] = setup(order, h, N)
            %SETUP A prepared two-body dynamics, grid, tables and startup.
            dyn = gjToolbox.Dynamics(gjToolbox.referenceTwoBody(tStep.Mu));
            dyn = dyn.prepare(struct());
            g = gjToolbox.Grid.fromSeconds(h, N);
            C = gjToolbox.coeffTables(order);
            state = gjToolbox.internal.coreStartup(dyn, g, tStep.R0, ...
                tStep.velocity(), C);
        end

        function [r, v, out] = kepler(order, h, N, iters)
            %KEPLER Integrate the standard two-body fixture to node N.
            if nargin < 4
                iters = 1;
            end
            [dyn, g, C, state] = tStep.setup(order, h, N);
            [state, out] = gjToolbox.internal.coreStep(dyn, g, state, C, ...
                CorrectorIters = iters);
            r = state.R;
            v = state.V;
        end

        function r = keplerFrom(order, h, N, r0, v0, t0)           %#ok<INUSD>
            %KEPLERFROM The same, from a supplied state, for the reverse arc.
            dyn = gjToolbox.Dynamics(gjToolbox.referenceTwoBody(tStep.Mu));
            dyn = dyn.prepare(struct());
            g = gjToolbox.Grid.fromSeconds(h, N);
            C = gjToolbox.coeffTables(order);
            state = gjToolbox.internal.coreStartup(dyn, g, r0, v0, C);
            state = gjToolbox.internal.coreStep(dyn, g, state, C);
            r = state.R;
        end

        function r = keplerUncompensated(order, h, N)
            %KEPLERUNCOMPENSATED The control: the same arithmetic, no
            %   correction, on EVERY step.
            %   IT USED TO FLUSH EVERY HUNDRED STEPS and call that naive.
            %   It is not: inside each chunk the compensation was still
            %   running, so the control kept ninety-nine hundredths of the
            %   benefit and the measured advantage came out 6.5 where the
            %   mirror, against a sum that never compensates, measures
            %   394. A control that does most of what it is controlling
            %   for measures almost nothing.
            [dyn, g, C, state] = tStep.setup(order, h, N);
            state = gjToolbox.internal.coreStep(dyn, g, state, C, ...
                Collect = false, Compensated = false);
            r = state.R;
        end

        function r = keplerNaive(order, h, N)
            %KEPLERNAIVE A reference stepper with NO ring buffer.
            %   The window is SHIFTED every step, which is what the ring
            %   exists to avoid. Everything else - including the
            %   compensated sums - is identical, so the only thing this can
            %   disagree with the kernel about is the index arithmetic.
            %   That is what makes it an independent check rather than a
            %   copy.
            [dyn, g, C, state] = tStep.setup(order, h, N);
            M = C.M;
            n = state.n;
            m = state.m;
            W = state.Aw(:, mod(state.Slot + (0:M - 1), M) + 1);
            sAcc = state.sHalf;
            SAcc = state.S;
            node = state.Node;
            while node < N
                sAcc = gjToolbox.compensated.add(sAcc, ...
                    reshape(W(:, end), n, m));
                sHalf = gjToolbox.compensated.value(sAcc);
                SAcc = gjToolbox.compensated.add(SAcc, sHalf);
                S = gjToolbox.compensated.value(SAcc);
                Rp = h ^ 2 * (S + reshape(W * C.aPredict(:), n, m));
                Vp = h * (sHalf + reshape(W * C.bPredictStep(:), n, m));
                node = node + 1;
                t = g.offset(node);
                A1 = dyn.accel(t, Rp, Vp);
                W2 = [W(:, 2:end), A1(:)];
                sFull = sHalf + A1 / 2;
                Rc = h ^ 2 * (S + reshape(W2 * C.aCorrect(:), n, m));
                Vc = h * (sFull + reshape(W2 * C.bCorrect(:), n, m));
                A1 = dyn.accel(t, Rc, Vc);
                W = [W(:, 2:end), A1(:)];
            end
            r = Rc;
        end

        function r = march(order, acc, r0, v0, h, N)
            %MARCH Integrate a scalar problem from a bare acceleration.
            src = gjToolbox.FunctionHandleSource(acc, StateSize = 1, ...
                Vectorized = "on", ...
                Gradient = @(t, r, v) deal(0, 0));
            dyn = gjToolbox.Dynamics(src, ValidateGradient = false);
            dyn = dyn.prepare(struct());
            g = gjToolbox.Grid.fromSeconds(h, N);
            C = gjToolbox.coeffTables(order);
            state = gjToolbox.internal.coreStartup(dyn, g, r0, v0, C);
            state = gjToolbox.internal.coreStep(dyn, g, state, C, Collect = false);
            r = state.R;
        end
    end
end
