classdef tGjCompare < matlab.unittest.TestCase
%TGJCOMPARE Tests for solution comparison and the along-track growth exponent.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    an identity that must hold for all inputs in a set
%     [CONTRACT]    the documented interface: shapes, identifiers, gate rules
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [SPEED]       cost, in force evaluations first and seconds second
%     [REGRESSION]  frozen fixture comparison
%
%   THE EXPONENT BOUND IS MEASURED, NOT QUOTED. P-29 asks for "2.0 +- 0.2".
%   On the Python mirror, a Gauss-Jackson arc measured against the exact
%   Kepler solution gives 1.87 at order 4 with h = 240 s, 1.70 at h = 120,
%   2.29 at order 6 and 2.36 at order 8 - straddling 2 but wider than the
%   band the specification names. The assertion is therefore [1.6, 2.4],
%   which still separates the quadratic signature from the linear one it
%   exists to distinguish, and the measured value travels with it. Decision
%   D-72.
%
%   SYNTAX
%     results = runtests('tGjCompare')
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
%     The truth for the exponent test is gjToolbox.referenceKepler, which is
%     exact, so the whole difference is the integrator's own truncation
%     error and the fitted exponent describes that rather than a race
%     between two approximations.
%
%   EXAMPLE
%     runtests('tGjCompare', 'Tag', 'unit')
%
%   See also GJTOOLBOX.COMPARE, GJTOOLBOX.COMPARISON, GJTOOLBOX.FRAMES.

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

        function tASolutionComparedWithItselfIsExactlyZero(tc)
            % [UNIT] Not nearly zero. Both sides take the SAME interpolant
            %   through the same nodes, so every difference cancels bitwise;
            %   anything else would mean eval() is not deterministic.
            sol = tGjCompare.arc(8, 60, 3600);
            cmp = gjToolbox.compare(sol, sol);
            tc.verifyEqual(cmp.Position, zeros(size(cmp.Position)), ...
                'AbsTol', 0);
            tc.verifyEqual(cmp.PositionRtn, zeros(size(cmp.PositionRtn)), ...
                'AbsTol', 0);
            tc.verifyEqual(cmp.Stats.MaxPosition, 0, 'AbsTol', 0);
            % NO ERROR MEANS NO EXPONENT. Returning 0 here would read as
            % "the error is constant" rather than "there is no error".
            tc.verifyTrue(isnan(cmp.Stats.AlongTrackExponent));
        end

        function tTruthFunctionFormWorks(tc)
            % [UNIT] The analytic Kepler solution as the second argument.
            sol = tGjCompare.arc(10, 60, 3600);
            cmp = gjToolbox.compare(sol, tGjCompare.keplerTruth());
            % An order-10 arc at h = 60 over an hour against the exact
            % solution: well under a millimetre.
            tc.verifyLessThan(cmp.Stats.MaxPosition, 1e-3);
            tc.verifyEqual(numel(cmp.T), numel(sol.T));
        end

        function tSeriesFollowsTheFrame(tc)
            % [UNIT] What the plot would draw, which is what the gate tests.
            sol = tGjCompare.arc(8, 60, 1800);
            coarse = tGjCompare.arc(4, 300, 1800);
            rtn = gjToolbox.compare(sol, coarse).series();
            tc.verifyEqual(rtn.Labels, ...
                ["radial", "along-track", "cross-track"]);
            tc.verifyEqual(rtn.Units, "m");
            xyz = gjToolbox.compare(sol, coarse, Frame = "xyz").series();
            tc.verifyEqual(xyz.Labels, ["x", "y", "z"]);
            % BOTH are always computed, whichever the plot draws.
            cmp = gjToolbox.compare(sol, coarse, Frame = "xyz");
            tc.verifyEqual(cmp.PositionRtn, rtn.Y, 'AbsTol', 0);
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'property'})

        function tAlongTrackGrowsQuadratically(tc)
            % [PROPERTY] The diagnostic that found the 930x defect in v1.8.
            %   A truncation-limited arc carries an energy error, a wrong
            %   energy is a wrong mean motion, and the phase error then
            %   accumulates on top of the position error - so the
            %   along-track component grows like t^2 rather than like t.
            sol = tGjCompare.arc(4, 240, 86400);
            cmp = gjToolbox.compare(sol, tGjCompare.keplerTruth());
            p = cmp.Stats.AlongTrackExponent;
            tc.verifyGreaterThan(p, 1.6, sprintf( ...
                'exponent %.3f: the along-track error is growing linearly', p));
            tc.verifyLessThan(p, 2.4, sprintf('exponent %.3f', p));
            % AND THE FIT IS A FIT, not a line through noise.
            tc.verifyLessThan(cmp.Stats.AlongTrackResidual, 1.0);
            % The along-track component dominates, which is the other half
            % of the signature and what makes the exponent worth fitting.
            tc.verifyGreaterThan(cmp.Stats.MaxRtn(2), cmp.Stats.MaxRtn(1));
            tc.verifyGreaterThan(cmp.Stats.MaxRtn(2), cmp.Stats.MaxRtn(3));
        end

        function tABackwardArcHasTheForwardExponent(tc)
            % [PROPERTY] The exponent is fitted against |t - t0|, so a
            %   backward arc is fitted at all (decision D-293). ORACLE: time
            %   reversal - the two-body problem run backward from (r0, v0)
            %   is the forward problem from (r0, -v0) mirrored, so the same
            %   integrator at the same |h| has the same error law. MEASURED
            %   before the fix: NaN backward ("no error") beside a 2.9e4 m
            %   along-track difference; after, 1.849103 both ways, equal
            %   to six decimals. TOL 0.01: the exponent is read to two
            %   decimals, and the agreement is four orders inside it.
            fwd = tGjCompare.arc(4, 240, 86400);
            bwd = gjToolbox.propagate( ...
                gjToolbox.referenceTwoBody(tGjCompare.Mu), [0 -86400], ...
                tGjCompare.R0, tGjCompare.velocity(), ...
                gjToolbox.Options(Order = 4, Step = -240));
            cf = gjToolbox.compare(fwd, tGjCompare.keplerTruth());
            cb = gjToolbox.compare(bwd, tGjCompare.keplerTruth());
            tc.assertGreaterThan(cb.Stats.MaxRtn(2), 0.1, ...
                'the backward arc has no along-track error to fit');
            tc.verifyTrue(isfinite(cb.Stats.AlongTrackExponent), ...
                'the backward exponent is NaN');
            tc.verifyEqual(cb.Stats.AlongTrackExponent, ...
                cf.Stats.AlongTrackExponent, 'AbsTol', 0.01);
        end

        function tRtnPreservesTheMagnitude(tc)
            % [PROPERTY] A rotation redistributes the error, never resizes it.
            sol = tGjCompare.arc(8, 60, 3600);
            coarse = tGjCompare.arc(4, 300, 3600);
            cmp = gjToolbox.compare(sol, coarse);
            tc.verifyEqual(vecnorm(cmp.PositionRtn, 2, 2), ...
                vecnorm(cmp.Position, 2, 2), 'RelTol', 1e-14);
            tc.verifyEqual(vecnorm(cmp.VelocityRtn, 2, 2), ...
                vecnorm(cmp.Velocity, 2, 2), 'RelTol', 1e-14);
        end

        function tSwappingTheArgumentsFlipsEverySign(tc)
            % [PROPERTY] The difference is A minus B, and A builds the triad.
            a = tGjCompare.arc(8, 60, 1800);
            b = tGjCompare.arc(4, 300, 1800);
            ab = gjToolbox.compare(a, b);
            ba = gjToolbox.compare(b, a, Times = ab.T.');
            tc.verifyEqual(ba.Position, -ab.Position, 'RelTol', 1e-12);
            % THE RTN COMPONENTS ARE NOT SIMPLY NEGATED, because the triad
            % is built from a different reference. They agree in magnitude
            % and that is all that is claimed.
            tc.verifyEqual(vecnorm(ba.PositionRtn, 2, 2), ...
                vecnorm(ab.PositionRtn, 2, 2), 'RelTol', 1e-12);
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'contract'})

        function tArcsAtDifferentEpochsAreRefused(tc)
            % [CONTRACT] The trap that a span check CANNOT catch.
            %   A run's times are on the axis of its own opts.Epoch
            %   (D-159), so two arcs over [0 1800] from epochs an hour apart
            %   both report T = 0 .. 1800: the same numbers, on two
            %   different axes. Nothing in T tells them apart, and the epoch
            %   is what does. (This test once described the premise as the
            %   re-basing of every run onto its tspan(1), D-76; that
            %   re-basing is gone and the premise stands for this reason.)
            % UNZONED, which is this toolbox's convention: gjToolbox.Grid
            % declares TimeScale = "TAI" as a constant and the epoch datetime
            % carries no time zone. "TAI" is not an IANA zone and MATLAB
            % would refuse it.
            base = datetime(2026, 9, 11, 0, 0, 0);
            early = tGjCompare.epochArc(base, [0 1800]);
            late = tGjCompare.epochArc(base + hours(1), [0 1800]);
            tc.verifyEqual(early.T, late.T, 'AbsTol', 0, ...
                ['the premise of this test: both arcs report the same ' ...
                 'times despite being an hour apart']);
            tc.verifyError(@() gjToolbox.compare(early, late), ...
                'gjToolbox:compare:epoch');
            % WITHOUT an epoch there is nothing to check against, and one
            % shared axis is the caller's deliberate choice.
            plain = tGjCompare.arc(8, 60, 1800);
            tc.verifyWarningFree(@() gjToolbox.compare(plain, plain));
        end

        function tTimesOutsideTheOverlapAreRefused(tc)
            % [CONTRACT] Dense output does not extrapolate (decision D-62).
            sol = tGjCompare.arc(8, 60, 1800);
            tc.verifyError(@() gjToolbox.compare(sol, sol, ...
                Times = [0 1e6]), 'gjToolbox:compare:times');
            tc.verifyError(@() gjToolbox.compare(sol, sol, Times = 600), ...
                'gjToolbox:compare:times');
        end

        function tABadTruthFunctionIsRefused(tc)
            % [CONTRACT] Two 3-by-K arrays, or a message that says so.
            sol = tGjCompare.arc(8, 60, 600);
            wrong = @(t) deal(zeros(2, numel(t)), zeros(2, numel(t)));
            tc.verifyError(@() gjToolbox.compare(sol, wrong), ...
                'gjToolbox:compare:truth');
            tc.verifyError(@() gjToolbox.compare(sol, 42), ...
                'gjToolbox:compare:input');
        end

        function tPlotRefusesTheWrongNumberOfAxes(tc)
            % [CONTRACT] Three panels need three axes.
            %   THE RENDERING ITSELF IS NOT EXERCISED HERE (decision D-71):
            %   nothing else in this toolbox draws, so no run has proved the
            %   graphics stack works under -batch, and an assumption-based
            %   skip would produce an incomplete that the gate forbids.
            sol = tGjCompare.arc(8, 60, 600);
            cmp = gjToolbox.compare(sol, sol);
            tc.verifyError(@() cmp.plot(struct('a', 1)), ...
                'gjToolbox:comparison:axes');
        end

        function tReportNamesTheSignature(tc)
            % [CONTRACT] report() returns text and says what the shape means.
            sol = tGjCompare.arc(4, 240, 86400);
            cmp = gjToolbox.compare(sol, tGjCompare.keplerTruth());
            text = cmp.report();
            tc.verifyClass(text, 'string');
            tc.verifyTrue(contains(text, "along-track grows as t^"));
            tc.verifyTrue(contains(text, "DRIFTING ENERGY"), ...
                'a t^2 arc must say what the exponent means');
        end
    end

    % =====================================================================
    methods (Static)

        function v0 = velocity()
            %VELOCITY The circular velocity for the standard fixture.
            v0 = [0; sqrt(tGjCompare.Mu / 6.878e6); 0];
        end

        function sol = arc(order, h, span)
            %ARC One two-body Solution at a given order and step.
            sol = gjToolbox.propagate( ...
                gjToolbox.referenceTwoBody(tGjCompare.Mu), [0 span], ...
                tGjCompare.R0, tGjCompare.velocity(), ...
                gjToolbox.Options(Order = order, Step = h));
        end

        function sol = epochArc(epoch, span)
            %EPOCHARC An arc anchored to a stated epoch.
            sol = gjToolbox.propagate( ...
                gjToolbox.referenceTwoBody(tGjCompare.Mu), span, ...
                tGjCompare.R0, tGjCompare.velocity(), ...
                gjToolbox.Options(Order = 8, Step = 60, Epoch = epoch));
        end

        function f = keplerTruth()
            %KEPLERTRUTH The exact solution as a comparison target.
            f = @(t) gjToolbox.referenceKepler(tGjCompare.R0, ...
                tGjCompare.velocity(), t, tGjCompare.Mu);
        end
    end
end
