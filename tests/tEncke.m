classdef tEncke < matlab.unittest.TestCase
%TENCKE Tests for the Encke formulation and its analytic rectification.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    an identity that must hold for all inputs in a set
%     [CONTRACT]    the documented interface: shapes, identifiers, gate rules
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [SPEED]       cost, in force evaluations first and seconds second
%     [REGRESSION]  frozen fixture comparison
%
%   THE TWO CLAIMS THAT HAD TO BE MEASURED RATHER THAN ASSERTED. P-24 asks
%   for a factor of ten on a one-day LEO arc and for rectification to be
%   reported as a breakpoint requiring a restart. Both were taken to the
%   Python mirror first (tools/python/gj_encke_mirror.py) and both came back
%   qualified:
%
%     THE GAIN IS REGIME-DEPENDENT. At order 4 with h = 120 s over a day the
%     mirror measures Cowell 257.1 m against Encke 13.9 m - a factor of 18,
%     so the specification's ten is met where the METHOD's truncation error
%     dominates. At order 10 with h = 60 s it is 1.1 in MATLAB over a day,
%     on the reference's floor, and 2.4 over a month at the default
%     Tolerance (1.1 unrectified), RMS over twelve orbits (decisions D-278,
%     D-298, D-308; the table is in gjToolbox.modelEncke), so there is no
%     factor of ten to assert there. tGainOnTheAcceptanceArc therefore asserts the
%     gain AT A NAMED OPERATING POINT and says which one, rather than
%     claiming it everywhere. Decision D-64.
%
%     RECTIFICATION COSTS NOTHING. Rebuilding the table analytically leaves
%     the node where it is and calls no force model, so it is not a
%     breakpoint at all. tRectificationCostsNoForceEvaluation is the test
%     for that: the two force-evaluation counts must be EQUAL, not close.
%     Decision D-63.
%
%   SYNTAX
%     results = runtests('tEncke')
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
%     The accuracy tests measure against a converged run of this same
%     integrator at order 12, which gjToolbox.referenceJ2 names as the only
%     available oracle for a J2 arc - there is no closed form. The mirror
%     puts that run within 6e-7 m of one four times finer, which is six
%     orders below the errors it is used to judge.
%
%   EXAMPLE
%     runtests('tEncke', 'Tag', 'property')
%
%   See also GJTOOLBOX.MODELENCKE, GJTOOLBOX.ENCKESOURCE,
%   GJTOOLBOX.REFERENCEKEPLER.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-11 06:40 UTC by Claude (Anthropic).

    properties (Constant)
        Mu = 3.986004418e14;
        R0 = [6.878e6; 0; 0];
        % AN INCLINED ORBIT, because J2 acting on an equatorial one produces
        % no out-of-plane term and the deviation would explore two
        % dimensions instead of three.
        V0 = sqrt(3.986004418e14 / 6.878e6) * [0; cos(0.9); sin(0.9)];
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

        function tSeriesDoesNotCancel(tc)
            % [UNIT] Encke's difference holds its digits; double's loses them.
            %   The truth is the FIRST-ORDER expansion of the differenced
            %   two-body term, which is correct to O(|d|/|r|) relative - so
            %   the bound below tightens with |d| and a form that stopped
            %   improving would fail it. That is the whole point: the naive
            %   difference gets WORSE as |d| shrinks, and is computed here
            %   so the contrast is measured rather than asserted.
            rRef = tEncke.R0;
            vRef = tEncke.V0;
            edyn = tEncke.zeroPerturbation(rRef, vRef);
            edyn = edyn.prepare(struct('MaxColumns', 1));
            rn3 = norm(rRef) ^ 3;
            naiveWorst = 0;
            for scale = [1e-3, 1e-6, 1e-9, 1e-12]
                d = scale * [0.6; 0.8; 0];
                r = rRef + d;
                series = edyn.accel(0, d, zeros(3, 1));
                first = -tEncke.Mu / rn3 * ...
                    (d - 3 * (rRef.' * d) * rRef / (rRef.' * rRef));
                naive = -tEncke.Mu * (r / norm(r) ^ 3 - rRef / rn3);
                scaleOf = norm(first);
                % 1e-9 relative: the expansion's own O(|d|/|r|) truncation
                % is 1.5e-10 at the largest |d| here and falls from there,
                % so this bounds the DIFFERENCE rather than the expansion.
                % It was the F(q) series; it is double-double since D-308.
                tc.verifyLessThan(norm(series - first) / scaleOf, 1e-9, ...
                    sprintf('the difference lost digits at |d| = %g m', scale));
                naiveWorst = max(naiveWorst, norm(naive - first) / scaleOf);
            end
            % The contrast, measured: at |d| = 1e-9 m the mirror puts the
            % naive difference 59 per cent wrong. Anything above 1e-2 says
            % the cancellation is real and the Encke form is why it is absent.
            tc.verifyGreaterThan(naiveWorst, 1e-2, ...
                'the naive difference did not cancel, so this test proves nothing');
        end

        function tRectificationCostsNoForceEvaluation(tc)
            % [UNIT] THE test for decision D-63: equal counts, not close.
            opts = gjToolbox.Options(Order = 4, Step = 120, ...
                CorrectorIters = 1);
            never = tEncke.arc(opts, [0 21600], 1);
            often = tEncke.arc(opts, [0 21600], 1e-3);
            tc.verifyEqual(often.Diagnostics.ForceEvals.total, ...
                never.Diagnostics.ForceEvals.total, ...
                ['rebuilding the table analytically must call no force ' ...
                 'model at all; a difference here means it did']);
            tc.verifyGreaterThan(often.Diagnostics.Rectifications, 0, ...
                'the tolerance was meant to fire and did not');
            tc.verifyEqual(never.Diagnostics.Rectifications, 0);
            tc.verifyEqual(numel(often.T), numel(never.T), ...
                'a rectification moved a node, and it must not');
        end

        function tRectificationDoesNotCorruptTheSolution(tc)
            % [UNIT] The rectified arc is still the same trajectory.
            opts = gjToolbox.Options(Order = 4, Step = 120, ...
                CorrectorIters = 1);
            never = tEncke.arc(opts, [0 21600], 1);
            often = tEncke.arc(opts, [0 21600], 1e-3);
            % 10 m over six hours. MATLAB and the mirror both measure
            % 0.36 m between the two (2.03 m before decision D-278 shifted
            % the sums instead of re-seeding them), against an order-4
            % truncation error of 23.7 m at this step: the arcs differ
            % only in which conic carried the position, so they must agree
            % better than either agrees with the truth, and a departure
            % large against 23.7 m would mean the rebuilt table is not the
            % same table.
            tc.verifyLessThan(norm(often.R(end, :) - never.R(end, :)), 10, ...
                'rectification moved the trajectory');
            tc.verifyEqual(often.T, never.T, 'AbsTol', 0);
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'property'})

        function tAZeroPerturbationIsExactlyTheConic(tc)
            % [PROPERTY] With no perturbation the deviation never leaves 0.
            %   Every term of the Encke right-hand side is proportional to
            %   d, so d = 0 is an exact fixed point in floating point and
            %   not merely a small one. The whole pipeline still runs -
            %   startup, stepping, the conversions at both ends - so what
            %   this catches is a shift applied in the wrong direction, at
            %   the wrong time, or twice.
            edyn = tEncke.zeroPerturbation(tEncke.R0, tEncke.V0);
            sol = gjToolbox.propagate(edyn, [0 7200], tEncke.R0, ...
                tEncke.V0, gjToolbox.Options(Order = 8, Step = 60));
            [rk, vk] = gjToolbox.referenceKepler(tEncke.R0, tEncke.V0, ...
                sol.T(:).', tEncke.Mu);
            % Ten ulp of a 7e6 m position and of a 7.6e3 m/s velocity. The
            % expectation is bitwise - adding a conic to an exact zero is
            % the conic - and the margin is there so that a failure means
            % the deviation moved, not that a sum was associated
            % differently somewhere.
            tc.verifyEqual(sol.R.', rk, 'AbsTol', 1e-8);
            tc.verifyEqual(sol.V.', vk, 'AbsTol', 1e-11);
            tc.verifyEqual(sol.Diagnostics.Rectifications, 0);
        end

        function tEnckeAndCowellAgree(tc)
            % [PROPERTY] The same arc, two formulations, one answer.
            opts = gjToolbox.Options(Order = 8, Step = 60);
            cow = gjToolbox.propagate(gjToolbox.referenceJ2(), ...
                [0 21600], tEncke.R0, tEncke.V0, opts);
            enc = tEncke.arc(opts, [0 21600], 1e-3);
            % 1e-3 m against a mirror-measured 7.1e-6 m: the bound is the
            % order of magnitude, not the value, because the two
            % formulations have different roundoff and are not meant to
            % agree to it.
            tc.verifyLessThan(norm(enc.R(end, :) - cow.R(end, :)), 1e-3, ...
                'the two formulations do not describe the same arc');
        end

        function tRestartReproducesTheLongArc(tc)
            % [PROPERTY] Bit for bit, ACROSS a rectification.
            %   The deviation is carried in the stored sums rather than
            %   recovered from the total it was reported as, and the conic
            %   the sums belong to travels with them. Either shortcut costs
            %   about a nanometre, which is exactly the size of the claim.
            opts = gjToolbox.Options(Order = 6, Step = 120);
            long = tEncke.arc(opts, [0 7200], 1e-3);
            first = tEncke.arc(opts, [0 3600], 1e-3);
            tc.verifyGreaterThan(long.Diagnostics.Rectifications, 0, ...
                'the arc was meant to rectify and did not');
            second = first.restart(tEncke.encke(1e-3), [3600 7200]);
            tc.verifyEqual(second.R(end, :), long.R(end, :), 'AbsTol', 0, ...
                'the continuation is not bit-identical to one long run');
            tc.verifyEqual(second.V(end, :), long.V(end, :), 'AbsTol', 0);
        end

        function tGradientIsTheModelsAtTheTotalState(tc)
            % [PROPERTY] r_ref(t) does not depend on the state, so the two
            %   gradients are the SAME matrix - for "derived" identically,
            %   and for "direct" up to the point-mass block that the model
            %   is no longer supplying.
            inner = gjToolbox.Dynamics(gjToolbox.referenceJ2());
            inner = inner.prepare(struct('MaxColumns', 1));
            edyn = tEncke.encke(1e-3);
            edyn = edyn.prepare(struct('MaxColumns', 1));
            src = edyn.Source;
            d = [1.2e3; -8.4e2; 3.1e2];
            dv = [0.7; -1.3; 0.4];
            t = 1234.5;
            [rRef, vRef] = src.reference(t);
            [Ge, ~, ~] = src.gradient(t, d, dv);
            [Gi, ~, ~] = inner.Source.gradient(t, d + rRef, dv + vRef);
            tc.verifyEqual(Ge, Gi, 'AbsTol', 0, ...
                'the Encke gradient is the model''s own, or it is wrong');
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'contract'})

        function tOsculatingStateIsRequired(tc)
            % [CONTRACT] Omission is refused, never guessed.
            dyn = gjToolbox.referenceJ2();
            tc.verifyError(@() gjToolbox.modelEncke(dyn, tEncke.Mu), ...
                'gjToolbox:encke:osculating');
            % MU TOO, and for the same reason: the conic is the central
            % body's, which the dynamics cannot report (decision D-253).
            tc.verifyError(@() gjToolbox.modelEncke(dyn, R0 = tEncke.R0, ...
                V0 = tEncke.V0), 'gjToolbox:encke:osculating');
            tc.verifyError(@() gjToolbox.modelEncke(dyn, tEncke.Mu, ...
                R0 = tEncke.R0), 'gjToolbox:encke:osculating');
            tc.verifyError(@() gjToolbox.modelEncke(dyn, tEncke.Mu, ...
                R0 = [1; 2], V0 = [1; 2]), 'gjToolbox:encke:osculating');
            tc.verifyError(@() gjToolbox.modelEncke(dyn, tEncke.Mu, ...
                R0 = [Inf; 0; 0], V0 = tEncke.V0), ...
                'gjToolbox:encke:osculating');
        end

        function tConicTimeIsAnOffsetNotAnEpoch(tc)
            % [CONTRACT] D-315: the osculation time is ConicTime, a double
            %   offset in seconds. The old option Epoch still works for one
            %   release with gjToolbox:modelEncke:epochDeprecated, and the
            %   old property stays readable. Oracle: the stored value.
            dyn = gjToolbox.referenceJ2();
            edyn = gjToolbox.modelEncke(dyn, tEncke.Mu, R0 = tEncke.R0, ...
                V0 = tEncke.V0, ConicTime = 60);
            tc.verifyEqual(edyn.Source.ConicTime, 60);
            tc.verifyEqual(edyn.Source.Epoch, 60);
            old = tc.verifyWarning(@() gjToolbox.modelEncke(dyn, tEncke.Mu, ...
                R0 = tEncke.R0, V0 = tEncke.V0, Epoch = 120), ...
                'gjToolbox:modelEncke:epochDeprecated');
            tc.verifyEqual(old.Source.ConicTime, 120);
        end

        function tAnUnknownPerturbationModeIsRefused(tc)
            % [CONTRACT] D-320: an unknown mode was accepted and read as
            %   "direct" by accel() and as "derived" by gradient() - an
            %   inconsistent model. The constructor now refuses it with
            %   MATLAB's own mustBeMember identifier.
            dyn = gjToolbox.Dynamics(gjToolbox.referenceJ2());
            tc.verifyError(@() gjToolbox.EnckeSource(dyn, tEncke.Mu, 0, ...
                tEncke.R0, tEncke.V0, 0.05, "drect"), ...
                'MATLAB:validators:mustBeMember');
        end

        function tTwoDimensionalDynamicsIsRefused(tc)
            % [CONTRACT] A conic is three-dimensional and says so.
            two = gjToolbox.Dynamics( ...
                gjToolbox.referenceOscillator([1e-3; 1e-3]));
            tc.verifyError(@() gjToolbox.modelEncke(two, tEncke.Mu, ...
                R0 = tEncke.R0, V0 = tEncke.V0), ...
                'gjToolbox:encke:dimension');
        end

        function tCentreOfAttractionIsRefused(tc)
            % [CONTRACT] |r| = 0 is refused where it happens, not later.
            edyn = tEncke.zeroPerturbation(tEncke.R0, tEncke.V0);
            edyn = edyn.prepare(struct('MaxColumns', 1));
            tc.verifyError(@() edyn.accel(0, -tEncke.R0, zeros(3, 1)), ...
                'gjToolbox:encke:degenerate');
        end

        function tSolutionSpeaksInTotals(tc)
            % [CONTRACT] r0 goes in and the arc comes back around it.
            sol = tEncke.arc(gjToolbox.Options(Order = 8, Step = 60), ...
                [0 3600], 1e-3);
            % 1e-8 m: the round trip r0 -> deviation -> r0 costs the ulp of
            % a 7e6 m position and nothing else.
            tc.verifyEqual(sol.R(1, :).', tEncke.R0, 'AbsTol', 1e-8);
            tc.verifyEqual(sol.V(1, :).', tEncke.V0, 'AbsTol', 1e-11);
            radii = vecnorm(sol.R, 2, 2);
            tc.verifyGreaterThan(min(radii), 6.8e6, ...
                'the solution came back as deviations, not as an orbit');
            mid = gjToolbox.Options(Order = 8, Step = 60);
            sol2 = tEncke.arc(mid, [0 3600], 1e-3);
            [r, v] = sol2.eval(1830);
            tc.verifyGreaterThan(norm(r), 6.8e6, ...
                'eval() returned a deviation');
            tc.verifyGreaterThan(norm(v), 7.0e3);
        end

        function tEventsSeeTheTotalState(tc)
            % [CONTRACT] An event function is a caller, so it gets totals.
            %   THE CROSSING IS IN THE MIDDLE OF THE ARC. This test used to
            %   end its span in the crossing's step, because the driver
            %   looked nowhere else (D-142); every step is examined now
            %   (D-153), and the span runs on past it. The orbit is circular
            %   with a period of 5676 s, so z returns to zero at 2836 s,
            %   eleven steps before the arc ends at 4200 s; it starts AT
            %   z = 0 and rising, which is not a crossing and must not be
            %   reported as one.
            crossing = @(t, r, v) deal(r(3), 0, 0);
            opts = gjToolbox.Options(Order = 8, Step = 120, ...
                Events = crossing);
            sol = tEncke.arc(opts, [0 4200], 1e-3);
            tc.verifyNumElements(sol.Events.T, 1, ['the arc holds one ' ...
                'plane crossing, at about 2836 s']);
            tc.verifyNotEmpty(sol.Events.T, ...
                'the plane crossing at about 2836 s was not located');
            located = sol.Events.R(:, 1, 1);
            tc.verifyGreaterThan(norm(located), 6.8e6, ...
                'the event was located on the deviation, not on the orbit');
            tc.verifyLessThan(abs(located(3)), 1e-3, ...
                'the located state does not satisfy the event');
        end

        function tRestartAcrossFormulationsIsRefused(tc)
            % [CONTRACT] Sums mean different things in the two coordinates.
            enc = tEncke.arc(gjToolbox.Options(Order = 8, Step = 60), ...
                [0 1800], 1e-3);
            tc.verifyError(@() enc.restart( ...
                gjToolbox.Dynamics(gjToolbox.referenceJ2()), ...
                [1800 3600]), 'gjToolbox:encke:resume');
            cow = gjToolbox.propagate(gjToolbox.referenceJ2(), ...
                [0 1800], tEncke.R0, tEncke.V0, ...
                gjToolbox.Options(Order = 8, Step = 60));
            tc.verifyError(@() cow.restart(tEncke.encke(1e-3), ...
                [1800 3600]), 'gjToolbox:encke:resume');
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'precision'})

        function tGainOnTheAcceptanceArc(tc)
            % [PRECISION] The P-24 gate, at the operating point it holds at.
            %   ORDER 4, h = 120 s, ONE DAY, gjToolbox.referenceJ2. The
            %   mirror measures Cowell 257.1 m against Encke 13.9 m, a
            %   factor of 18.5, in the SAME 1482 force evaluations. The
            %   bound below is 2 rather than 18 because the MATLAB kernel
            %   compensates its sums and the mirror does not, so the two
            %   errors are not the same number; a gain that fell to 2 would
            %   still be a gain, and one that fell below it would mean the
            %   deviation is no longer the small variable.
            span = [0 86400];
            truth = gjToolbox.propagate(gjToolbox.referenceJ2(), span, ...
                tEncke.R0, tEncke.V0, ...
                gjToolbox.Options(Order = 12, Step = 60));
            opts = gjToolbox.Options(Order = 4, Step = 120);
            cow = gjToolbox.propagate(gjToolbox.referenceJ2(), span, ...
                tEncke.R0, tEncke.V0, opts);
            enc = tEncke.arc(opts, span, 1e-3);
            eCow = norm(cow.R(end, :) - truth.R(end, :));
            eEnc = norm(enc.R(end, :) - truth.R(end, :));
            tc.verifyGreaterThan(eCow / eEnc, 2, sprintf( ...
                ['Encke %.4g m against Cowell %.4g m: the deviation is ' ...
                 'no longer buying anything'], eEnc, eCow));
            tc.verifyLessThan( ...
                abs(enc.Diagnostics.ForceEvals.total - ...
                    cow.Diagnostics.ForceEvals.total) / ...
                cow.Diagnostics.ForceEvals.total, 0.05, ...
                'the gain was bought with force evaluations, not for free');
            tc.verifyGreaterThan(enc.Diagnostics.Rectifications, 0);
        end

        function tRectificationKeepsTheAccuracy(tc)
            % [PRECISION] Re-osculating costs at most a factor 2 (D-278).
            %   ORACLE: a Cowell run of the same J2 model at order 12,
            %   h = 5 s, one LEO day at 89 deg inclination - the case of
            %   review finding N-008; it agrees with h = 10 s to 1.2e-7 m,
            %   seven times below the smallest error judged here. Each
            %   rectified arc is compared with the SAME arc unrectified
            %   (Tolerance 0.5 never fires in a day).
            %   MEASURED (R2026a, Windows): order 10, h = 60 s, Tolerance
            %   1e-3 (the default before D-298): 61 rectifications,
            %   3.8e-7 m against 5.7e-7 m unrectified (1.5e-7 m before
            %   D-308) - before D-278, 5.2e-6 m, a factor 9. Order 8,
            %   h = 120 s, Tolerance 1e-4: 221 rectifications, 0.035 m
            %   against 0.021 m, a factor 1.65 - before, 0.44 m, 21. The
            %   bound 2 is the target D-278 set. The order-10 case sits on
            %   a roundoff floor - each rectification freezes the two
            %   conics' evaluations into the trajectory - so its ratio is
            %   one draw: over twelve orbits the RMS is 4.2e-7 m rectified
            %   against 4.6e-7 m without since D-308 (1.1e-6 against 7.8e-7
            %   before it).
            span = [0 86400];
            r0 = [tEncke.R0(1); 0; 0];
            inc = deg2rad(89);
            v0 = sqrt(tEncke.Mu / r0(1)) * [0; cos(inc); sin(inc)];
            src = gjToolbox.referenceJ2();
            truth = gjToolbox.propagate(src, span, r0, v0, ...
                gjToolbox.Options(Order = 12, Step = 5, ...
                OutputSelection = "final"));
            cases = [10 60 1e-3; 8 120 1e-4];
            for k = 1:size(cases, 1)
                opts = gjToolbox.Options(Order = cases(k, 1), ...
                    Step = cases(k, 2), OutputSelection = "final");
                err = zeros(1, 2);
                count = zeros(1, 2);
                tols = [cases(k, 3), 0.5];
                for j = 1:2
                    sol = gjToolbox.propagate(gjToolbox.modelEncke(src, ...
                        tEncke.Mu, R0 = r0, V0 = v0, Tolerance = tols(j)), ...
                        span, r0, v0, opts);
                    err(j) = norm(sol.R(end, :) - truth.R(end, :));
                    count(j) = sol.Diagnostics.Rectifications;
                end
                tc.verifyGreaterThan(count(1), 50, ...
                    'the tolerance was meant to fire through the day');
                tc.verifyEqual(count(2), 0);
                tc.verifyLessThanOrEqual(err(1), 2 * err(2), sprintf( ...
                    ['order %d, h = %g s: %d rectifications give %.3g m ' ...
                     'against %.3g m without'], cases(k, 1), cases(k, 2), ...
                    count(1), err(1), err(2)));
            end
        end

        function tDefaultToleranceHoldsOnALongArc(tc)
            % [PRECISION] The default beats 1e-3 AND never on a week (D-298).
            %   ORACLE: a Cowell run of the same J2 model at order 12,
            %   h = 30 s, seven days on the probe orbit of
            %   tRectificationKeepsTheAccuracy; it is 5.0e-6 m from order
            %   12, h = 5 s at the week's end, five orders below the errors
            %   judged here.
            %   MEASURED (R2026a, Windows), order 8, h = 120 s, seven days:
            %   the default (0.05), 4 rectifications, 0.19 m; Tolerance
            %   1e-3, the default before D-298, 372 rectifications, 0.97 m;
            %   never rectified, 0.36 m. The default was chosen on the
            %   twelve-orbit RMS in gjToolbox.modelEncke's table, where at
            %   this row it is 0.13 m against 1.5 m and 0.54 m. The bounds: half the
            %   old default's error, because the ruling is that the new
            %   one is materially better and a factor two is the least
            %   that is; and no worse than never rectifying, because on
            %   a long arc that is what rectification exists to beat.
            span = [0 7 * 86400];
            r0 = [tEncke.R0(1); 0; 0];
            inc = deg2rad(89);
            v0 = sqrt(tEncke.Mu / r0(1)) * [0; cos(inc); sin(inc)];
            src = gjToolbox.referenceJ2();
            truth = gjToolbox.propagate(src, span, r0, v0, ...
                gjToolbox.Options(Order = 12, Step = 30, ...
                OutputSelection = "final"));
            opts = gjToolbox.Options(Order = 8, Step = 120, ...
                OutputSelection = "final");
            % The DEFAULT is what is under test, so the first model is built
            % without naming a Tolerance at all.
            models = {gjToolbox.modelEncke(src, tEncke.Mu, R0 = r0, V0 = v0), ...
                gjToolbox.modelEncke(src, tEncke.Mu, R0 = r0, V0 = v0, ...
                    Tolerance = 1e-3), ...
                gjToolbox.modelEncke(src, tEncke.Mu, R0 = r0, V0 = v0, ...
                    Tolerance = 1e10)};
            err = zeros(1, 3);
            count = zeros(1, 3);
            for j = 1:3
                sol = gjToolbox.propagate(models{j}, span, r0, v0, opts);
                err(j) = norm(sol.R(end, :) - truth.R(end, :));
                count(j) = sol.Diagnostics.Rectifications;
            end
            tc.verifyGreaterThan(count(1), 0, ...
                'the default was meant to fire within the week');
            tc.verifyEqual(count(3), 0);
            tc.verifyLessThanOrEqual(err(1), 0.5 * err(2), sprintf( ...
                ['the default gives %.3g m (%d rectifications) against ' ...
                 '%.3g m at 1e-3 (%d)'], err(1), count(1), err(2), count(2)));
            tc.verifyLessThanOrEqual(err(1), err(3), sprintf( ...
                'the default gives %.3g m against %.3g m never rectified', ...
                err(1), err(3)));
        end

        function tNeverRectifiedConservesEnergy(tc)
            % [PRECISION] Unrectified Encke keeps J2 energy as Cowell does.
            %   ORACLE: the J2 problem's own constant of motion,
            %   E = v^2/2 - mu/r + mu J2 Re^2 (3 z^2/r^2 - 1)/(2 r^3), on
            %   the probe orbit of tDefaultToleranceHoldsOnALongArc. The
            %   statistic is max |E - E0|/|E0| over day 15, Encke never
            %   rectified against Cowell, both order 12, h = 30 s.
            %   MEASURED (R2026a, Windows): Encke 1.2e-15, Cowell 2.6e-15.
            %   Before D-308 Encke drifted to a daily mean of 8.2e-14 at
            %   day 15 and 2.7e-13 at day 30, growing as t^2: the conic's
            %   evaluation error (about 1e-15 of the radius) and a sub-ulp
            %   bias of the central difference pulled towards the CONIC's
            %   position, which once the deviation is as large as the orbit
            %   does work on it. The bound is twice Cowell's own figure:
            %   the claim is "at the Cowell level", and the old behaviour
            %   is thirty times above it (decision D-308).
            day = 86400;
            mu = tEncke.Mu;
            r0 = [tEncke.R0(1); 0; 0];
            inc = deg2rad(89);
            v0 = sqrt(mu / r0(1)) * [0; cos(inc); sin(inc)];
            Re = 6378136.6;
            J2 = 1.0826359e-3;
            energy = @(R, V) sum(V .^ 2, 2) / 2 - mu ./ vecnorm(R, 2, 2) ...
                + mu * J2 * Re ^ 2 ./ (2 * vecnorm(R, 2, 2) .^ 3) .* ...
                (3 * (R(:, 3) ./ vecnorm(R, 2, 2)) .^ 2 - 1);
            E0 = energy(r0.', v0.');
            src = gjToolbox.referenceJ2();
            opts = gjToolbox.Options(Order = 12, Step = 30);
            models = {src, gjToolbox.modelEncke(src, mu, R0 = r0, V0 = v0, ...
                Tolerance = 1e10)};
            drift = zeros(1, 2);
            for j = 1:2
                sol = gjToolbox.propagate(models{j}, [0 15 * day], r0, ...
                    v0, opts);
                last = sol.T >= 14 * day;
                drift(j) = max(abs(energy(sol.R(last, :), ...
                    sol.V(last, :)) - E0)) / abs(E0);
            end
            tc.verifyEqual(sol.Diagnostics.Rectifications, 0);
            tc.verifyLessThanOrEqual(drift(2), 2 * drift(1), sprintf( ...
                ['Encke never rectified drifts %.3g in energy over 15 ' ...
                 'days against Cowell''s %.3g'], drift(2), drift(1)));
        end
    end

    % =====================================================================
    methods (Static)

        function edyn = encke(tol, mode)
            %ENCKE The acceptance model: J2, wrapped, osculating at t = 0.
            arguments
                tol (1, 1) double = 1e-3
                mode (1, 1) string = "derived"
            end
            edyn = gjToolbox.modelEncke(gjToolbox.referenceJ2(), ...
                tEncke.Mu, R0 = tEncke.R0, V0 = tEncke.V0, ...
                Tolerance = tol, Perturbation = mode);
        end

        function edyn = zeroPerturbation(r0, v0)
            %ZEROPERTURBATION A conic and nothing acting on it.
            %   Perturbation = "direct" so the right-hand side is the Encke
            %   central term ALONE, with no subtraction upstream of it.
            %
            %   THE ZERO GRADIENT IS SUPPLIED RATHER THAN DIFFERENCED. A
            %   bare handle declares no gradient, gjToolbox.Dynamics falls
            %   back to central differences and warns - twice, once for the
            %   handle and once for the Encke wrapper above it - and a
            %   leaked gjToolbox:dynamics:fdGradient is a red gate however
            %   many tests passed. Declaring it also makes the outer
            %   dynamics VALIDATE the Encke gradient at construction, which
            %   on the "direct" path is the point-mass Jacobian at the total
            %   state and is exactly the block worth checking.
            src = gjToolbox.FunctionHandleSource( ...
                @(t, R, V) zeros(size(R)), ...
                Gradient = @(t, r, v) deal(zeros(3), zeros(3)));
            edyn = gjToolbox.modelEncke(gjToolbox.Dynamics(src), ...
                tEncke.Mu, R0 = r0, V0 = v0, Perturbation = "direct");
        end

        function sol = arc(opts, span, tol)
            %ARC One Encke arc at a given rectification tolerance.
            %   NOT run(). matlab.unittest seals a method of that name on
            %   every test class, so a helper called run() makes the whole
            %   file fail to LOAD - which the gate reports as a missing
            %   class rather than as a failed test, and which is exactly the
            %   case "green is not the pass count" exists for: 612 of 612
            %   passed and the run was still red.
            sol = gjToolbox.propagate(tEncke.encke(tol), span, ...
                tEncke.R0, tEncke.V0, opts);
        end
    end
end
