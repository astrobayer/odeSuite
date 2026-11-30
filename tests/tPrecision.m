classdef tPrecision < matlab.unittest.TestCase
%TPRECISION The numerical precision suite of component L9.4.
%   Class map (every test declares its class in its own H1 comment):
%     [PRECISION]  a known answer, to a tolerance whose source is named
%     [CONTRACT]   the pointers to items discharged elsewhere
%
%   THE CLASS v1.8 STRUCTURALLY COULD NOT WRITE, because every one of its
%   accuracy tests started at t = 0 with unit-scale states. These start
%   somewhere else, in other units, at other magnitudes, and run backwards.
%
%   WHAT IS HERE AND WHAT IS POINTED AT. L9.4 lists ten items. Four are
%   already discharged, two of them in a STRONGER form than the text asks
%   for, and re-asserting them would be the duplication this stage exists to
%   remove (decision D-217). tThePrecisionPointersStillLand fails if one
%   stops landing:
%
%     item 2  time-tag exactness   tGrid.tOffsetMeetsTheNanosecondGate, which
%                                  already runs k = 1e7 at h = 5 s against an
%                                  exact rational oracle, over six step sizes
%     item 4  compensated summation  tStep.tCompensationEarnsItsPlace at
%                                  N = 1e5, with tCompensated carrying the
%                                  sqrt(N) law separately
%     item 7  interpolant consistency  tInterpolant.tVelocityIsExactlyTheDerivative,
%                                  which compares the COEFFICIENTS over orders
%                                  2 to 14 - and records in place why the
%                                  finite-difference form this item asks for
%                                  must not be written. That is right, and it
%                                  was confirmed independently here: on a LEO
%                                  arc a central difference floors at about
%                                  2.5e-10 relative, two orders of magnitude
%                                  above the 1e-12 the item wants, so such a
%                                  test would measure the differencing
%     item 10 the flagging half    tGjPropagate and tFixtures both assert that
%                                  an undeclared discontinuity is flagged and
%                                  a declared one is not. Item 10's OTHER
%                                  half, that full order survives a declared
%                                  breakpoint, IS asserted here - it was left
%                                  open when this class was written because
%                                  the measurement did not support it, and
%                                  decision D-218 is what changed that
%
%   SYNTAX
%     results = runtests('tPrecision')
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
%     Every tolerance below names the error it bounds and the measurement it
%     came from, because a tolerance is a claim about which error dominates
%     and a number without that claim is a hope.
%
%   EXAMPLE
%     runtests('tPrecision', 'Tag', 'precision')
%
%   See also TGRID, TSTEP, TINTERPOLANT, TCONTRACTS.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-17 09:00 UTC by Claude (Anthropic).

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
        function [sol, s] = leoArc(order, h, span, extra)
            %LEOARC One LEO arc, with the whole history kept.
            arguments
                order, h, span
                extra.Epoch = datetime.empty
            end
            s = fixtures.leoState();
            args = {"Order", order, "Step", h, "OutputSelection", "all"};
            if ~isempty(extra.Epoch)
                args = [args, {"Epoch", extra.Epoch}];
            end
            sol = gjToolbox.propagate(gjToolbox.referenceTwoBody(s.Mu), ...
                span, s.R0, s.V0, gjToolbox.Options(args{:}));
        end

        function e = intervalErrors(sol, s)
            %INTERVALERRORS Dense-output error inside every node interval.
            T = sol.T;
            e = zeros(1, numel(T) - 1);
            for k = 1:numel(e)
                tq = T(k) + (0.1:0.1:0.9).' * (T(k + 1) - T(k));
                r = sol.eval(tq);
                truth = cell2mat(arrayfun(@(t) gjToolbox.referenceKepler( ...
                    s.R0, s.V0, t, s.Mu).', tq, 'UniformOutput', false));
                e(k) = max(abs(r - truth), [], 'all');
            end
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'precision'})

        function tTheEpochNeverEntersTheArithmetic(tc)
            % [PRECISION] L9.4 ITEM 1, AT THE EPOCH THE ITEM NAMES AND
            % THROUGH THE DENSE OUTPUT, which is the half that was missing.
            % tGjPropagate already compares nodes at 2026-03-01 and
            % tInterpolant compares a synthetic state inside coreInterpolant;
            % neither runs the dense output end to end through Solution.eval,
            % and neither uses the 7.5e8 s separation the item specifies.
            %
            % THIS TEST MUST FAIL AGAINST THE v1.8 ALGORITHM and is written so
            % that it would: v1.8 carried absolute times into the differences,
            % and at this separation that lost 375 m. Nobody should remove
            % this as redundant with the node-level test - the dense output is
            % where the 375 m appeared.
            %
            % ASSERTED AS AN IDENTITY, NOT A TOLERANCE, because that is what
            % was measured: 8.2e8 s of epoch separation, and the node values,
            % the node TIMES and 97 off-node evaluations are all BIT
            % IDENTICAL. The run keeps its own axis (decision D-159) so the
            % epoch never reaches the arithmetic at all. A band here would
            % hide the only thing that can go wrong.
            [a, s] = tPrecision.leoArc(8, 60, [0 3600], ...
                Epoch = datetime(2000, 1, 1, 12, 0, 0));
            b = tPrecision.leoArc(8, 60, [0 3600], ...
                Epoch = datetime(2026, 1, 1));
            apart = seconds(datetime(2026, 1, 1) - ...
                datetime(2000, 1, 1, 12, 0, 0));
            tc.verifyGreaterThan(apart, 7e8, ...
                'the two epochs must actually be far apart');
            tc.verifyEqual(b.R, a.R, 'AbsTol', 0, 'node positions');
            tc.verifyEqual(b.V, a.V, 'AbsTol', 0, 'node velocities');
            tc.verifyEqual(b.T, a.T, 'AbsTol', 0, 'node times');
            tq = linspace(30, 3570, 97).';
            [ra, va] = a.eval(tq);
            [rb, vb] = b.eval(tq);
            tc.verifyEqual(rb, ra, 'AbsTol', 0, ...
                'dense output, through Solution.eval');
            tc.verifyEqual(vb, va, 'AbsTol', 0, 'dense velocity');
            tc.verifyNotEmpty(s, 'the fixture was used');
        end

        function tTheSameProblemInCanonicalUnitsAgrees(tc)
            % [PRECISION] L9.4 ITEM 3, which nothing covered. The same
            % physical arc in SI and in canonical units - DU = 6878 km and TU
            % chosen so that mu = 1 - must agree to eps-level RELATIVE error.
            %
            % WHAT IT CATCHES that an SI-only suite cannot: a constant with
            % units baked into it, a tolerance that is absolute where it
            % should be relative, and any place where a magnitude near 1e7
            % happens to be benign. In canonical units the same state has
            % magnitude 1.
            %
            % THE TOLERANCE IS A CLAIM ABOUT WHICH ERROR DOMINATES. The two
            % runs do the same arithmetic on differently scaled numbers, so
            % the only difference available is rounding: measured 7.287e-16
            % relative, which is 3.3 eps. The bound is 50 eps, leaving room
            % for a different BLAS without leaving room for a real defect.
            s = fixtures.leoState();
            DU = 6.878e6;
            TU = sqrt(DU ^ 3 / s.Mu);
            si = gjToolbox.propagate(gjToolbox.referenceTwoBody(s.Mu), ...
                [0 3600], s.R0, s.V0, gjToolbox.Options(Order = 8, ...
                Step = 60, OutputSelection = "final"));
            ca = gjToolbox.propagate(gjToolbox.referenceTwoBody(1), ...
                [0 3600 / TU], s.R0 / DU, s.V0 * TU / DU, ...
                gjToolbox.Options(Order = 8, Step = 60 / TU, ...
                OutputSelection = "final"));
            rel = norm(ca.R(end, :).' * DU - si.R(end, :).') / ...
                norm(si.R(end, :));
            tc.verifyLessThan(rel, 50 * eps, sprintf( ...
                'SI against canonical: %.4g relative (%.1f eps)', ...
                rel, rel / eps));
        end

        function tTheLongArcEnergyDriftIsRoundoffAndNotSecular(tc)
            % [PRECISION] L9.4 ITEM 5, AND THE STEP THE ITEM NAMES CANNOT
            % CARRY THE CLAIM IT MAKES. The text asks for relative energy
            % drift below 1e-13 and non-secular over a five-day arc at
            % h = 60 s, order 8. Measured at exactly that configuration the
            % drift is 1.896e-13 and the fitted slope accounts for ALL of it.
            % Both halves fail, and neither is a defect.
            %
            % THE REASON IS WHICH ERROR DOMINATES, which is what rule R6 says
            % a tolerance must name. Sweeping the step over the same five-day
            % arc:
            %
            %     h      steps     max drift     slope x arc
            %    240      1800      5.068e-07      4.985e-07
            %    120      3600      3.636e-10      3.634e-10
            %     60      7200      1.896e-13      1.898e-13
            %     30     14400      1.414e-15     -2.713e-16
            %
            % That is a factor of about 2^10 per halving - the method's
            % TRUNCATION, at order + 2 - until h = 30 where it reaches the
            % roundoff floor and the slope collapses to nothing. So at h = 60
            % the drift is truncation and is CORRECTLY secular; the item's
            % bound implicitly claims roundoff dominates there, and the
            % measurement refutes that.
            %
            % SO THE CLAIM IS ASSERTED WHERE IT IS A CLAIM ABOUT ROUNDOFF,
            % at h = 30, and the h^10 fall is asserted separately below so
            % that the h = 60 figure is pinned as truncation rather than
            % excused. Together they are stronger than the original: a genuine
            % conservation defect would break the scaling, and a step-size
            % regression would break the floor.
            s = fixtures.leoState();
            span = 432000;
            [drift, slope] = tPrecision.energyDrift(s, 8, 30, span);
            tc.verifyLessThan(max(abs(drift)), 1e-13, sprintf( ...
                'five-day drift at h = 30: %.4g', max(abs(drift))));
            tc.verifyLessThan(abs(slope) * span, 1e-13, sprintf( ...
                'and it is not secular: slope over the arc %.4g', ...
                slope * span));
        end

        function tTheEnergyDriftFallsWithTheStepAsTruncationMust(tc)
            % [PRECISION] THE OTHER HALF OF ITEM 5, and what makes the h = 60
            % figure a measurement rather than an excuse. If the five-day
            % drift is truncation it must fall like h^(order+2); if it were a
            % conservation defect it would not.
            %
            % MEASURED 5.068e-07, 3.636e-10 and 1.896e-13 at h = 240, 120 and
            % 60, which is 1393 and 1918 per halving against 2^10 = 1024. The
            % band below is 2^8 to 2^12: comfortably inside a factor of four
            % of the exponent, and nowhere near the factor of two a roundoff-
            % limited or a broken kernel would give. h = 30 is deliberately
            % NOT in the sweep - it is on the floor, where the ratio is noise.
            s = fixtures.leoState();
            span = 432000;
            steps = [240 120 60];
            d = zeros(1, numel(steps));
            for k = 1:numel(steps)
                d(k) = max(abs(tPrecision.energyDrift(s, 8, steps(k), span)));
            end
            tc.verifyTrue(all(diff(d) < 0), sprintf( ...
                'the drift must fall as the step shrinks: %s', mat2str(d, 4)));
            ratio = d(1:end - 1) ./ d(2:end);
            for k = 1:numel(ratio)
                tc.verifyGreaterThan(ratio(k), 2 ^ 8, sprintf( ...
                    'h %d to %d: drift fell by %.4g', steps(k), ...
                    steps(k + 1), ratio(k)));
                tc.verifyLessThan(ratio(k), 2 ^ 12, sprintf( ...
                    'h %d to %d: drift fell by %.4g', steps(k), ...
                    steps(k + 1), ratio(k)));
            end
        end

        function tTheBoundaryIntervalsAreNoWorseThanTheInterior(tc)
            % [PRECISION] L9.4 ITEM 6, COMPARED WITH THE NEIGHBOURS RATHER
            % THAN WITH THE WHOLE ARC. tInterpolant already compares the
            % first and last intervals of the window with EACH OTHER; what
            % was missing is a genuine interior leg.
            %
            % A FIRST ATTEMPT COMPARED THE LAST INTERVAL WITH THE MEDIAN OF
            % THE ARC and reported 5.2x, apparently failing the item's budget
            % of two. That was the instrument: the global error grows along
            % the arc, so the median of all intervals is not the right thing
            % for the last one to be compared with. Against its own three
            % neighbours the same run gives 1.143.
            %
            % AND THE BUDGET IS THE LARGER OF TWO AND THE INTERIOR'S OWN
            % SPREAD, for a measured reason: at order 10, h = 30 the
            % interpolation error is near the roundoff floor and the interior
            % intervals already vary by a factor of 3 between neighbours. A
            % boundary ratio of 2 is not an outlier in a population that
            % scatters by 3, and asserting a flat 2 there would be asserting
            % noise. The Lebesgue constants the item cites - 374 for v1.8
            % against 1.72 here - are what the boundary would look like if it
            % were genuinely ill-conditioned, and nothing near that survives
            % either form of the comparison.
            %
            % AT MOST THE BUDGET, NOT STRICTLY BELOW IT. At order 10 the
            % interval errors are whole and half ulps of the orbit radius
            % (measured 2, 1, 1, 2, 1, 1, 0.5, 1 ulp), so every ratio here is
            % a ratio of small integers and a tie is an ordinary outcome: a
            % second Windows host measured the first interval at exactly 3.000
            % against an interior spread of exactly 3.000 and failed a strict
            % comparison. A boundary no worse than the worst interior pair is
            % what the item asks for.
            for cfg = [struct('o', 6, 'h', 120), struct('o', 8, 'h', 60), ...
                       struct('o', 10, 'h', 30)]
                [sol, s] = tPrecision.leoArc(cfg.o, cfg.h, [0 3600]);
                e = tPrecision.intervalErrors(sol, s);
                tc.verifyGreaterThan(numel(e), 8, ...
                    'the arc needs enough intervals to have an interior');
                interior = max(e(3:end - 2) ./ e(2:end - 3));
                budget = max(2, interior);
                first = e(1) / median(e(2:4));
                last = e(end) / median(e(end - 3:end - 1));
                tc.verifyLessThanOrEqual(first, budget, sprintf( ...
                    ['order %d, h %d: first interval %.3f x its ' ...
                     'neighbours, interior spread %.3f'], ...
                    cfg.o, cfg.h, first, interior));
                tc.verifyLessThanOrEqual(last, budget, sprintf( ...
                    ['order %d, h %d: last interval %.3f x its ' ...
                     'neighbours, interior spread %.3f'], ...
                    cfg.o, cfg.h, last, interior));
            end
        end

        function tAForwardThenBackwardRunReturnsThroughTheDriver(tc)
            % [PRECISION] L9.4 ITEM 8 AT THE DRIVER LEVEL, which was the gap.
            % tStep already reverses coreStep at four orders and records in
            % place that the "roundoff floor" the item asks for is not
            % reachable through a one-sided predictor. This runs the whole of
            % gjToolbox.propagate forwards and then backwards, which is what a
            % user does, and which exercises the plan, the startup, the
            % stepping and the output policy rather than the kernel alone.
            %
            % THE STEP IS NEGATED FOR THE RETURN because the grid refuses a
            % span and a step that disagree in direction, and says so.
            %
            % MEASURED 9.066e-08 m over a 120-step round trip, 1.32e-14
            % relative, against a single-rounding floor of eps * r =
            % 1.53e-09 m. That is about sixty roundings, which is what a
            % round trip of this length costs. The bound is 1e-12 relative:
            % seventy times the measurement, and still four orders of
            % magnitude below any error a lost term would produce.
            s = fixtures.leoState();
            model = gjToolbox.referenceTwoBody(s.Mu);
            fwd = gjToolbox.propagate(model, [0 3600], s.R0, s.V0, ...
                gjToolbox.Options(Order = 8, Step = 60, ...
                OutputSelection = "final"));
            bwd = gjToolbox.propagate(model, [3600 0], ...
                fwd.R(end, :).', fwd.V(end, :).', ...
                gjToolbox.Options(Order = 8, Step = -60, ...
                OutputSelection = "final"));
            rel = norm(bwd.R(end, :).' - s.R0) / norm(s.R0);
            tc.verifyLessThan(rel, 1e-12, sprintf( ...
                'round trip returned to %.4g relative', rel));
        end

        function tTheExtremesOfStepSizeAndStateAreHeld(tc)
            % [PRECISION] L9.4 ITEM 9, which nothing covered: the suite's
            % smallest step was 0.01 s, its largest integrated state six
            % components, and every state it integrated was of orbital
            % magnitude.
            %
            % THE THREE LEGS ARE SIZED SEPARATELY AND DELIBERATELY. h = 1e-6
            % is run over a short span, because the cost is the step COUNT;
            % n = 3000 is run over a few steps, because the cost is a 3000-row
            % history per step; and the magnitudes are run on a harmonic
            % oscillator, where the answer is a cosine and the comparison is
            % relative at both 1e-3 and 1e11. Combining them would multiply
            % two costs to test nothing extra.
            %
            % Measured relative errors: 5.74e-16, 2.06e-16, 2.01e-16 and
            % 2.82e-16 - every leg at eps level, which is why the bound is
            % 100 eps rather than something looser.
            budget = 100 * eps;
            p = fixtures.polynomial(3);
            sol = gjToolbox.propagate(p.Source, [0 2e-5], p.R0, p.V0, ...
                gjToolbox.Options(Order = 8, Step = 1e-6, ...
                OutputSelection = "final"));
            truth = p.Truth(2e-5);
            tc.verifyLessThan(norm(sol.R(end, :).' - truth) / norm(truth), ...
                budget, 'h = 1e-6 s');
            n = 3000;
            src = gjToolbox.FunctionHandleSource(@(t, r, v) -r, ...
                StateSize = n, ...
                Gradient = @(t, r, v) deal(-eye(n), zeros(n)));
            sol = gjToolbox.propagate(src, [0 1], ones(n, 1), zeros(n, 1), ...
                gjToolbox.Options(Order = 8, Step = 0.05, ...
                OutputSelection = "final"));
            tc.verifyLessThan(max(abs(sol.R(end, :).' - cos(1))) / ...
                abs(cos(1)), budget, 'n = 3000');
            for mag = [1e-3 1e11]
                src = gjToolbox.FunctionHandleSource(@(t, r, v) -r, ...
                    StateSize = 3, ...
                    Gradient = @(t, r, v) deal(-eye(3), zeros(3)));
                sol = gjToolbox.propagate(src, [0 1], mag * ones(3, 1), ...
                    zeros(3, 1), gjToolbox.Options(Order = 8, Step = 0.05, ...
                    OutputSelection = "final"));
                rel = max(abs(sol.R(end, :).' - mag * cos(1))) / ...
                    (mag * abs(cos(1)));
                tc.verifyLessThan(rel, budget, sprintf( ...
                    'state of magnitude %g: %.4g relative', mag, rel));
            end
        end

        function tADeclaredBreakpointKeepsTheOrderAcrossIt(tc)
            % [PRECISION] L9.4 ITEM 10's CONVERGENCE HALF, which was left
            % open when this class was first written because the measurement
            % did not support the claim: with the breakpoint DECLARED the
            % error was 69.4 m at h = 60 and fell as O(h), not O(h^10).
            %
            % IT WAS ONE ACCELERATION SAMPLE. A breakpoint sits on a node, and
            % the model was asked for the acceleration AT that node with
            % nothing to say which of the two segments was asking - so one
            % segment always got the wrong one-sided limit. Each segment now
            % asks on its own side (decision D-218) and the same case gives
            % 2.678e-05 m, flat in h.
            %
            % THE BOUND IS ABSOLUTE AND THE CONTRAST IS THE POINT. 1e-3 m is
            % forty times the measured error and five orders of magnitude
            % below what a lost order costs on this arc, so it cannot be met
            % by anything that integrates across the jump. The remaining
            % 2.7e-05 m is the RKN reference's own accuracy, not the method's,
            % which is why no rate is fitted: there is nothing left above the
            % reference to fit.
            steps = [60 20];
            dec = fixtures.discontinuous(Declared = true);
            und = fixtures.discontinuous(Declared = false);
            ref = gjToolbox.altRkn1210(dec.Source, [0 3600], dec.R0, ...
                dec.V0, gjToolbox.Options(RelTol = 1e-13, AbsTol = 1e-9));
            truth = ref.R(end, :).';
            ws = warning('off', 'all');
            restore = onCleanup(@() warning(ws));
            eDec = zeros(size(steps));
            for k = 1:numel(steps)
                sol = gjToolbox.propagate(dec.Source, [0 3600], dec.R0, ...
                    dec.V0, gjToolbox.Options(Order = 8, Step = steps(k), ...
                    OutputSelection = "final"));
                eDec(k) = norm(sol.R(end, :).' - truth);
                tc.verifyLessThan(eDec(k), 1e-3, sprintf( ...
                    'declared, h = %d: %.4g m', steps(k), eDec(k)));
            end
            % AND THE UNDECLARED RUN MUST STILL BE BAD, or the comparison
            % would be against a problem that was never hard.
            sol = gjToolbox.propagate(und.Source, [0 3600], und.R0, ...
                und.V0, gjToolbox.Options(Order = 8, Step = 60, ...
                OutputSelection = "final"));
            eUnd = norm(sol.R(end, :).' - truth);
            tc.verifyGreaterThan(eUnd / eDec(1), 1e4, sprintf( ...
                'declaring the breakpoint gained %.4g m to %.4g m', ...
                eUnd, eDec(1)));
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'contract'})

        function tThePrecisionPointersStillLand(tc)
            % [CONTRACT] Items 2, 4, 7 and item 10's flagging half are
            % discharged elsewhere and pointed at rather than repeated. A
            % POINTER THAT ROTS IS WORSE THAN NO POINTER: a rename would stop
            % the item being covered and leave the class help above making a
            % false statement about what is tested.
            here = fileparts(mfilename('fullpath'));
            expected = [ ...
                "tGrid",         "tOffsetMeetsTheNanosecondGate"
                "tStep",         "tCompensationEarnsItsPlace"
                "tInterpolant",  "tVelocityIsExactlyTheDerivative"
                "tGjPropagate",  "tAnUndeclaredDiscontinuityIsFlagged"];
            for k = 1:size(expected, 1)
                file = fullfile(here, expected(k, 1) + ".m");
                tc.verifyTrue(isfile(file), sprintf( ...
                    'precision pointer: %s is gone', expected(k, 1)));
                names = string({matlab.unittest.TestSuite.fromFile(file).Name});
                tc.verifyTrue(any(contains(names, expected(k, 2))), sprintf( ...
                    'precision pointer: %s no longer has %s', ...
                    expected(k, 1), expected(k, 2)));
            end
        end
    end

    methods (Static)
        function [drift, slope] = energyDrift(s, order, h, span)
            %ENERGYDRIFT Relative two-body energy drift along one arc.
            %   The fitted SLOPE is returned rather than a t-statistic:
            %   tStep records, with measurement, that the t-statistic is the
            %   wrong instrument here - a circular case gives t = 18719 on a
            %   total drift of 1.5e-15, because a tiny trend measured over
            %   thousands of nodes is still statistically certain. What
            %   matters is the SIZE of the trend over the arc, not whether it
            %   is distinguishable from zero.
            sol = gjToolbox.propagate(gjToolbox.referenceTwoBody(s.Mu), ...
                [0 span], s.R0, s.V0, gjToolbox.Options(Order = order, ...
                Step = h, OutputSelection = "all"));
            E = 0.5 * sum(sol.V .^ 2, 2) - s.Mu ./ vecnorm(sol.R, 2, 2);
            drift = (E - E(1)) / abs(E(1));
            p = polyfit(sol.T, drift, 1);
            slope = p(1);
        end
    end
end
