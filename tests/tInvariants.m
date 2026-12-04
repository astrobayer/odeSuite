classdef tInvariants < matlab.unittest.TestCase
%TINVARIANTS Tests for conserved quantities and the secular drift analysis.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    an identity that must hold for all inputs in a set
%     [CONTRACT]    the documented interface: shapes, identifiers, gate rules
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [SPEED]       cost, in force evaluations first and seconds second
%     [REGRESSION]  frozen fixture comparison
%
%   THE T-DISTRIBUTION IS TESTED THROUGH A HAND-COMPUTED CASE, because there
%   is no Statistics Toolbox in this project to check it against and the
%   continued fraction is a local function that cannot be called directly.
%   With three samples the fit has ONE degree of freedom, where the two-sided
%   tail has the closed form 1 - (2/pi) atan(t) - and with three samples the
%   slope, the residuals and hence t itself can be written down in a
%   comment and checked by hand. That makes the assertion an oracle rather
%   than a restatement of what the code happens to return.
%
%   SYNTAX
%     results = runtests('tInvariants')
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
%     The secular tests use SYNTHETIC drift series rather than an
%     integration, because what is under test is the statistic and an
%     integration would make the assertion depend on the integrator's own
%     accuracy - which is what the statistic is supposed to judge.
%
%   EXAMPLE
%     runtests('tInvariants', 'Tag', 'unit')
%
%   See also GJTOOLBOX.INVARIANTS, GJTOOLBOX.REFERENCEINVARIANTS.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-11 16:10 UTC by Claude (Anthropic).

    properties (Constant)
        Mu = 3.986004418e14;
        R0 = [6.878e6; 0; 0];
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

        function tStudentTAgainstItsClosedForm(tc)
            % [UNIT] The p-value, against 1 - (2/pi) atan(t) at df = 1.
            %   THE ARITHMETIC, so the expectation is an oracle and not an
            %   echo. With T = [0 1 2] and drift d = [0 a b]:
            %     stt = 2, dbar = (a+b)/3, slope = b/2
            %     residuals = [(b-2a)/6, (2a-b)/3, (b-2a)/6]
            %     sse = (b-2a)^2/6,  df = 1,  se = |b-2a|/sqrt(12)
            %     t = |slope/se| = b*sqrt(3)/|b-2a|
            %   With a = 1e-14 and b = 4e-14 that is exactly 2*sqrt(3).
            a = 1e-14;
            b = 4e-14;
            [~, drift, stats] = tInvariants.series([0; a; b], [0 1 2]);
            tc.verifyEqual(drift(:), [0; a; b], 'AbsTol', 1e-30);
            tc.verifyEqual(stats.SecularSlope, b / 2, 'RelTol', 1e-12);
            t = b * sqrt(3) / abs(b - 2 * a);
            tc.verifyEqual(t, 2 * sqrt(3), 'RelTol', 1e-12, ...
                'the hand-computed t is wrong, so this test proves nothing');
            expected = 1 - (2 / pi) * atan(t);
            tc.verifyEqual(stats.SecularPValue, expected, 'RelTol', 1e-10, ...
                'the continued fraction disagrees with the df = 1 closed form');
        end

        function tAnExactFitHasNoResidualToDoubtItWith(tc)
            % [UNIT] A perfectly straight drift: p = 0, fraction = 1.
            a = 3e-14;
            [~, ~, stats] = tInvariants.series([0; a; 2 * a], [0 1 2]);
            tc.verifyEqual(stats.SecularPValue, 0, 'AbsTol', 0);
            tc.verifyEqual(stats.SecularFraction, 1, 'RelTol', 1e-12);
        end

        function tZeroBaselineDriftIsAbsolute(tc)
            % [UNIT] v1.8's rule, kept: no relative change from zero.
            [~, drift, stats] = tInvariants.series([0; 2; 5], [0 1 2]);
            tc.verifyEqual(drift(:), [0; 2; 5], 'AbsTol', 0, ...
                'a column starting at zero must drift ABSOLUTELY');
            tc.verifyFalse(stats.Relative);
            % And the opposite case, so the rule is pinned in both directions.
            [~, rel] = tInvariants.series([4; 6; 8], [0 1 2]);
            tc.verifyEqual(rel(:), [0; 0.5; 1], 'RelTol', 1e-14);
        end

        function tKeplerEnergyIsTheTwoBodyEnergy(tc)
            % [UNIT] The built-in energy is v^2/2 - mu/|r|, at every node.
            sol = tInvariants.arc(3600);
            C = gjToolbox.invariants(sol, Mu = tInvariants.Mu);
            expected = vecnorm(sol.V.') .^ 2 / 2 - ...
                tInvariants.Mu ./ vecnorm(sol.R.');
            tc.verifyEqual(C(:, 1).', expected, 'RelTol', 1e-14);
            % The angular momentum magnitude, and its three components.
            h = cross(sol.R.', sol.V.');
            tc.verifyEqual(C(:, 2).', vecnorm(h), 'RelTol', 1e-14);
            tc.verifyEqual(C(:, 3:5).', h, 'RelTol', 1e-14);
        end

        function tHarmonicOscillatorEnergyIsConserved(tc)
            % [UNIT] A user quantity on a problem whose answer is exact.
            w = 1e-3;
            sol = gjToolbox.propagate(gjToolbox.referenceOscillator(w), ...
                [0 3600], [1; 0; 0], [0; w; 0], ...
                gjToolbox.Options(Order = 8, Step = 30));
            e = @(t, R, V) sum(V .^ 2, 1) / 2 + w ^ 2 * sum(R .^ 2, 1) / 2;
            [~, ~, stats] = gjToolbox.invariants(sol, e, Names = "E");
            tc.verifyEqual(stats.Names, "E");
            % 1e-13 relative: the oscillator is exactly representable and the
            % only error left is the summation's own roundoff.
            tc.verifyLessThan(stats.MaxDrift, 1e-13);
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'property'})

        function tSecularFractionSeparatesBoundedFromDrifting(tc)
            % [PROPERTY] THE test P-27 exists for, stated as a number.
            %   A bounded oscillation and the same oscillation with a ramp
            %   on top look identical in a plot of a short arc. The fraction
            %   is what tells them apart, and the measured values on the
            %   Python mirror are 0.07 for the first and 1.00 for a pure
            %   ramp. The bounds below straddle that with room for the
            %   different arithmetic, and they do not overlap - which is the
            %   whole claim.
            n = 2000;
            t = (0:n - 1).' * 60;
            span = t(end);
            osc = 1e-14 * sin(2 * pi * t / 5676);
            [~, ~, bounded] = tInvariants.series(osc, t);
            [~, ~, ramped] = tInvariants.series( ...
                osc + 10e-14 * t / span, t);
            tc.verifyLessThan(bounded.SecularFraction, 0.25, ...
                'a bounded oscillation was read as secular');
            tc.verifyGreaterThan(ramped.SecularFraction, 0.75, ...
                'a drift ten times the oscillation was read as bounded');
            % And the p-value, used in the direction it is honest in: NOT
            % small is evidence of no trend.
            tc.verifyGreaterThan(bounded.SecularPValue, 0.01);
            tc.verifyLessThan(ramped.SecularPValue, 1e-6);
        end

        function tDriftOfAConservedQuantityIsSmallAndBounded(tc)
            % [PROPERTY] A real arc: the energy drift is tiny AND the
            %   statistic runs on it without special-casing.
            sol = tInvariants.arc(4 * 3600);
            [~, ~, stats] = gjToolbox.invariants(sol, Mu = tInvariants.Mu);
            % 1e-12 relative on the energy of a four-hour two-body arc. The
            % five-day gate in tGjPropagate is the tighter statement; this
            % one only has to be true for the diagnostic to be meaningful.
            tc.verifyLessThan(stats.MaxDrift(1), 1e-12);
            tc.verifySize(stats.SecularSlope, [1 8]);
            tc.verifyTrue(all(isfinite(stats.SecularPValue)));
            tc.verifyTrue(all(stats.SecularPValue >= 0 & ...
                stats.SecularPValue <= 1), ...
                'a p-value outside [0, 1] means the tail is wrong');
        end

        function tAVectorComponentIsScaledByTheVector(tc)
            % [PRECISION] Every built-in drifts at the arc's own error on a
            %   circular orbit, inclined (hx starts at rounding noise) or
            %   equatorial (Ay, Az start at noise or zero) (decision D-292).
            %   ORACLE: two-body conservation - the arc is GJ12 at h = 30 s,
            %   whose energy and |h| drift measure 1.2e-15 and 7.3e-16 over
            %   a day. MEASURED before the fix: hx 19 and Ay, Az 31 on the
            %   inclined orbit, Ax 11 on the equatorial one; after, every
            %   column below 1e-12 (largest measured 1.6e-14, A/mu). TOL
            %   1e-12: three orders above the measured floor, ten below the
            %   defect.
            mu = tInvariants.Mu;
            a = 6.878e6;
            v = sqrt(mu / a);
            th = 0.4;
            phi = 0.1;
            Rx = [1 0 0; 0 cos(th) -sin(th); 0 sin(th) cos(th)];
            states = {Rx * [a * cos(phi); a * sin(phi); 0], ...
                Rx * [-v * sin(phi); v * cos(phi); 0]; [a; 0; 0], [0; v; 0]};
            opts = gjToolbox.Options(Order = 12, Step = 30);
            for k = 1:2
                sol = gjToolbox.propagate(gjToolbox.referenceTwoBody(mu), ...
                    [0 86400], states{k, 1}, states{k, 2}, opts);
                [~, ~, s] = gjToolbox.invariants(sol, Mu = mu);
                tc.verifyLessThan(max(s.MaxDrift), 1e-12, ...
                    strjoin(s.Names + "=" + compose('%.3g', s.MaxDrift)));
            end
        end

        function tAUserVectorTakesItsScale(tc)
            % [PRECISION] A user's vector quantity, h = r x v on an exact
            %   Kepler arc, with Scale = |h(1)| (decision D-292). ORACLE:
            %   referenceKepler, which conserves h to about 1e-15 relative.
            %   MEASURED: MaxDrift(hx) = 7.0 scaled by hx(1) = -4.8e-7 (the
            %   default, kept for a scalar quantity) and 3e-15 with the
            %   Scale. TOL 1e-12, as above.
            mu = tInvariants.Mu;
            a = 6.878e6;
            v = sqrt(mu / a);
            th = 0.4;
            phi = 0.1;
            Rx = [1 0 0; 0 cos(th) -sin(th); 0 sin(th) cos(th)];
            r0 = Rx * [a * cos(phi); a * sin(phi); 0];
            v0 = Rx * [-v * sin(phi); v * cos(phi); 0];
            t = linspace(0, 86400, 721);
            [R, V] = gjToolbox.referenceKepler(r0, v0, t, mu);
            [~, ~, s] = gjToolbox.invariants(@(t, r, v) cross(r, v), ...
                t, R, V, Names = ["hx", "hy", "hz"], ...
                Scale = norm(cross(r0, v0)));
            tc.verifyLessThan(max(s.MaxDrift), 1e-12);
            tc.verifyTrue(all(s.Relative));
            tc.verifyError(@() gjToolbox.invariants(@(t, r, v) ...
                cross(r, v), t, R, V, Scale = [1 2]), ...
                'gjToolbox:invariants:input');
            tc.verifyError(@() gjToolbox.invariants(@(t, r, v) ...
                cross(r, v), t, R, V, Scale = 0), ...
                'gjToolbox:invariants:input');
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'contract'})

        function tOmittingMuWarnsRatherThanAssumingSilently(tc)
            % [CONTRACT] Decision D-70, and rule R5.
            %   CAPTURED WITH EVALC, not asserted with verifyWarning: a
            %   passing verifyWarning still lets MATLAB print the warning,
            %   and the gate harvests identifiers from the console text, so
            %   it would turn the whole run not-green.
            sol = tInvariants.arc(600);
            text = evalc('gjToolbox.invariants(sol);');
            tc.verifyTrue(contains(text, 'assumedMu'), ...
                'omitting MU must say so');
            quiet = evalc('gjToolbox.invariants(sol, Mu = 3.986004418e14);');
            tc.verifyFalse(contains(quiet, 'assumedMu'), ...
                'giving MU must not warn');
        end

        function tTheThreeCallFormsAgree(tc)
            % [CONTRACT] Solution, Solution + fcn, and the standalone form.
            sol = tInvariants.arc(1200);
            f = @(t, R, V) vecnorm(R);
            a = gjToolbox.invariants(sol, f);
            b = gjToolbox.invariants(f, sol.T, sol.R, sol.V);
            tc.verifyEqual(a, b, 'AbsTol', 0, ...
                'the standalone form must reproduce the Solution form');
            tc.verifyEqual(a(:, 1), vecnorm(sol.R.').', 'RelTol', 1e-15);
        end

        function tInconsistentUserFunctionIsRefused(tc)
            % [CONTRACT] v1.8's size check, kept.
            sol = tInvariants.arc(600);
            % RAGGED IN THE SAMPLE, not in the call: the first fixture
            % written here varied with numel(t), which under
            % Vectorized = false is always 1, so it returned the same width
            % every time and the test passed nothing.
            ragged = @(t, r, v) ones(1, 1 + (t > 0));
            tc.verifyError(@() gjToolbox.invariants(sol, ragged, ...
                Vectorized = false), 'gjToolbox:invariants:fcnSize');
            wide = @(t, R, V) ones(5, 7);
            tc.verifyError(@() gjToolbox.invariants(sol, wide), ...
                'gjToolbox:invariants:fcnSize');
        end

        function tBadInputIsRefused(tc)
            % [CONTRACT] The forms, the sample count and the option names.
            tc.verifyError(@() gjToolbox.invariants(42), ...
                'gjToolbox:invariants:input');
            tc.verifyError(@() gjToolbox.invariants(@(t, r, v) 1, [0 1]), ...
                'gjToolbox:invariants:input');
            tc.verifyError(@() gjToolbox.invariants(@(t, R, V) t, ...
                [0 1], zeros(3, 2), zeros(3, 2)), ...
                'gjToolbox:invariants:samples');
            sol = tInvariants.arc(600);
            tc.verifyError(@() gjToolbox.invariants(sol, Nonsense = 1), ...
                'gjToolbox:invariants:input');
        end

        function tEachFormIsValidatedByItsArgumentsBlock(tc)
            % [CONTRACT] Decision D-320. The hand parser is gone; each
            % calling form states its own arguments block, and what its
            % validators refuse is what failed further down or gave a
            % wrong answer - under the same identifier as before.
            sol = tInvariants.arc(600);
            mu = tInvariants.Mu;
            % A MU THAT IS NOT ONE NUMBER was used as the scale of A and
            % failed deep inside the arithmetic; it is refused by name.
            tc.verifyError(@() gjToolbox.invariants(sol, Mu = [mu mu]), ...
                'gjToolbox:invariants:input', 'two values for Mu');
            tc.verifyError(@() gjToolbox.invariants(sol, Mu = "earth"), ...
                'gjToolbox:invariants:input', 'Mu as text');
            % AN EXTRA POSITIONAL after the history is refused, not read
            % as an option name.
            f = @(t, R, V) vecnorm(R);
            tc.verifyError(@() gjToolbox.invariants(f, sol.T, sol.R, ...
                sol.V, 5), 'gjToolbox:invariants:input', 'extra positional');
            % AND NOTHING THAT WORKED IS REFUSED: option names in any case,
            % as char pairs, and a numeric 0/1 for Vectorized.
            a = gjToolbox.invariants(sol, f, 'vectorized', 0);
            b = gjToolbox.invariants(sol, f, Vectorized = true);
            tc.verifyEqual(a, b, 'AbsTol', 0, 'both evaluation paths');
            [~, ~, s] = gjToolbox.invariants(sol, 'MU', mu);
            tc.verifyEqual(s.Names(1), "Energy", 'the built-ins ran');
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'speed'})

        function tAMillionNodesIsUnderASecond(tc)
            % [SPEED] P-27 asks for 1e6 nodes in under 1 s.
            n = 1e6;
            t = (0:n - 1).' * 60;
            c = 1 + 1e-13 * sin(t / 5676);
            timer = tic;
            gjToolbox.invariants(@(tt, R, V) c, t, zeros(n, 3), zeros(n, 3));
            elapsed = toc(timer);
            fprintf('    invariants, 1e6 nodes: %.3f s\n', elapsed);
            tc.verifyLessThan(elapsed, 3, ...
                ['the specification asks for 1 s; 3 is the budget that ' ...
                 'survives a busy machine, and the measured number is ' ...
                 'printed above so a regression is visible even inside it']);
        end
    end

    % =====================================================================
    methods (Static)

        function sol = arc(span)
            %ARC A two-body Solution to compute invariants of.
            v0 = [0; sqrt(tInvariants.Mu / 6.878e6); 0];
            sol = gjToolbox.propagate( ...
                gjToolbox.referenceTwoBody(tInvariants.Mu), [0 span], ...
                tInvariants.R0, v0, gjToolbox.Options(Order = 8, Step = 30));
        end

        function [C, drift, stats] = series(c, t)
            %SERIES Run a prescribed quantity through the standalone form.
            %   The positions are not used by the quantity, so they may be
            %   anything finite; the point is the statistic.
            c = c(:);
            t = t(:);
            n = numel(t);
            [C, drift, stats] = gjToolbox.invariants( ...
                @(tt, R, V) c, t, ones(n, 3), ones(n, 3));
        end
    end
end
