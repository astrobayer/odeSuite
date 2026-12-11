classdef tGrid < matlab.unittest.TestCase
%TGRID Tests for gjToolbox.Grid, the two-part time grid.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    an identity that must hold for all inputs in a set
%     [CONTRACT]    the documented interface: shapes, identifiers, gate rules
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [SPEED]       cost, in force evaluations first and seconds second
%     [REGRESSION]  frozen fixture comparison
%
%   WHAT THIS CLASS IS REALLY GUARDING. Grid exists because two of v1.8's
%   four silent wrong numbers came from absolute time meeting a small
%   increment in one double. Neither showed up as a failure; both showed up
%   as sub-millimetre along-track bias in a product, months later. So the
%   precision tests here are not decoration - they are the only place those
%   two defects can be caught before they are re-introduced, and they are
%   written to fail against the v1.8 formulation.
%
%   SYNTAX
%     results = runtests('tGrid')
%     results = runTest_odeSuite("Suite", "tGrid")
%
%   INPUTS
%     (none) A test class takes no arguments.
%
%   OUTPUTS
%     (none) Results are reported through the MATLAB unit-test framework.
%
%   ERRORS
%     (none) This class raises no errors of its own; it asserts that
%     gjToolbox.Grid raises the identifiers documented in its ERRORS section.
%
%   ALGORITHM
%     The awkward step sizes are the point. h = 5 s makes k*h an integer
%     below 2^53 for every k a real arc reaches, so it is exact by accident
%     and proves nothing about the two-product. h = 1/3 and h = 0.1 are not
%     representable at all, and are what separate a correct implementation
%     from k*h.
%
%   EXAMPLE
%     runtests('tGrid', 'Tag', 'precision')
%
%   See also GJTOOLBOX.GRID, GJTOOLBOX.INTERNAL.COREPLAN.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-10 12:40 UTC by Claude Opus 5 (Anthropic).

    properties (TestParameter)
        awkwardStep = {5, 0.1, 1/3, 60, -5, 2.5};
    end

    properties (Constant)
        % A real POD epoch, 2026, which is where eps(t0) is 1.2e-7 s.
        Epoch2026 = datetime(2026, 3, 1, 0, 0, 0);
    end

    methods (Static)
        function tol = datetimeTolerance()
            %DATETIMETOLERANCE datetime's OWN resolution at a 2026 epoch.
            %   MEASURED, not assumed. Every comparison in this class that
            %   goes through a datetime is limited by MathWorks' internal
            %   representation, not by anything gjToolbox.Grid does, and
            %   this project does not get to choose that number. Asserting
            %   a hard 1 ns through a datetime would be asserting something
            %   about MATLAB; measuring the floor and requiring a small
            %   multiple of it asserts something about the grid.
            %
            %   The authoritative time base is (Epoch, offset), and THAT is
            %   asserted exactly, without a datetime, in
            %   tTwoProductMatchesAnExactOracle.
            base = tGrid.Epoch2026;
            probe = 1e-9;
            floorAt = abs(seconds((base + seconds(probe)) - base) - probe);
            tol = max(1e-9, 100 * max(floorAt, eps(1)));
        end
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
    methods (Test, TestTags = {'precision'})

        function tTwoProductMatchesAnExactOracle(tc)
            % [REGRESSION] The two-product, against arbitrary-precision
            %   rationals computed outside MATLAB.
            %
            %   THE OBVIOUS TEST IS CIRCULAR. Asserting t + tLo == k*h in
            %   double compares the two-product against the very rounding it
            %   exists to capture, and passes for any implementation that
            %   returns tLo = 0. The reference therefore comes from Python's
            %   Fraction arithmetic: t is the correctly rounded product and
            %   tLo is the exact remainder, both round-tripped through
            %   %.17g. Eight of the thirty rows have a nonzero residual, so
            %   a tLo = 0 stub fails.
            %
            %   Columns: h, k, t, tLo.
            fixture = [ ...
                5,                    1,        5,                0; ...
                5,                    1000,     5000,             0; ...
                5,                    1e7,      5e7,              0; ...
                5,                    12345678, 61728390,         0; ...
                0.1,                  1,        0.1,              0; ...
                0.1,                  1000,     100,     5.551115123125783e-15; ...
                0.1,                  1e6,      100000,  5.551115123125783e-12; ...
                0.1,                  1e7,      1000000, 5.551115123125783e-11; ...
                0.1,                  12345678, 1234567.8000000001, ...
                                                         2.196615112026734e-11; ...
                0.33333333333333331,  1,        0.33333333333333331,      0; ...
                0.33333333333333331,  1000,     333.33333333333331, ...
                                                         4.440892098500626e-16; ...
                0.33333333333333331,  1e6,      333333.33333333331, ...
                                                         8.988365607365267e-13; ...
                0.33333333333333331,  1e7,      3333333.3333333330, ...
                                                         1.2540368743430008e-10; ...
                0.33333333333333331,  12345678, 4115226, ...
                                                        -2.2844093283680422e-10; ...
                2.5,                  12345678, 30864195,         0; ...
                60,                   1e7,      6e8,              0; ...
                60,                   12345678, 740740680,        0; ...
                -5,                   1e7,     -5e7,              0; ...
                -5,                   12345678, -61728390,        0];
            for row = 1:size(fixture, 1)
                h = fixture(row, 1);
                k = fixture(row, 2);
                g = gjToolbox.Grid(tGrid.Epoch2026, h, 2e7);
                [t, tLo] = g.offset(k);
                tc.verifyEqual(t, fixture(row, 3), 'AbsTol', 0, sprintf( ...
                    'h = %.17g, k = %g: rounded product', h, k));
                tc.verifyEqual(tLo, fixture(row, 4), 'AbsTol', 0, sprintf( ...
                    'h = %.17g, k = %g: exact residual', h, k));
            end
            tc.verifyEqual(nnz(fixture(:, 4)), 8, ...
                'the fixture lost its nonzero residuals and proves nothing');
        end

        function tOffsetMeetsTheNanosecondGate(tc, awkwardStep)
            % [PRECISION] L2's gate: offset(k) exact to < 1 ns at k = 1e7.
            %   Measured as the residual the two-product reports, which IS
            %   the error of the single-double form - so this is a statement
            %   about the worst case, not a sample of it.
            g = gjToolbox.Grid(tGrid.Epoch2026, awkwardStep, 2e7);
            [~, tLo] = g.offset([1, 1e3, 1e6, 1e7]);
            tc.verifyLessThan(max(abs(tLo)), 1e-9, sprintf( ...
                'h = %.17g: the offset is not exact to a nanosecond', ...
                awkwardStep));
        end

        function tRoundTripIsExactForIntegerNodes(tc, awkwardStep)
            % [PRECISION] indexOf(offset(k)) == k, exactly, for 1e6 indices.
            g = gjToolbox.Grid(tGrid.Epoch2026, awkwardStep, 2e7);
            rng(20260910);
            k = sort(randi([0 1e7], 1, 1e6));
            [t, tLo] = g.offset(k);
            back = g.indexOf(t, tLo);
            tc.verifyEqual(back, double(k), 'AbsTol', 0, ...
                'the two-part round trip is not exact');
        end

        function tSingleDoubleRoundTripIsAsDocumented(tc)
            % [PRECISION] Without the residual, exact to eps*|k| and no more.
            %   The help says so; this is what makes that claim checkable
            %   rather than a hedge. A snap would make it pass and would be
            %   defect F-01 all over again.
            h = 1 / 3;
            g = gjToolbox.Grid(tGrid.Epoch2026, h, 2e7);
            k = 1e7;
            t = g.offset(k);
            back = g.indexOf(t);
            tc.verifyLessThanOrEqual(abs(back - k), eps * k, ...
                'the single-double round trip is worse than eps*|k|');
        end

        function tOriginOffsetIsTheMirrorsBitForBit(tc)
            % [REGRESSION] ORIGIN + k*h on the caller's axis (D-159).
            %   The pair is the two-product followed by a two-sum with the
            %   origin, and its EXACTNESS is proved where it can be: in
            %   rationals, by TestGrid in tools/python/test_l0_mirror.py.
            %   What MATLAB owes is to compute the same two doubles, which
            %   is what these rows, generated by gj_grid_mirror.offset, pin.
            %   Seven of the ten have a nonzero low part, so a stub that
            %   dropped either residual fails.
            %
            %   Columns: origin, h, k, t, tLo.
            fixture = [ ...
                3600.0, 60.0, 30, 5400.0, 0.0; ...
                3600.0, 0.1, 12345678, 1238167.8, 2.196615112026734e-11; ...
                1000000.1, 0.3333333333333333, 1000, 1000333.4333333333, ...
                    -3.8823610992722024e-11; ...
                1000000.1, 0.3333333333333333, 12345678, 5115226.1, ...
                    1.2080503264400022e-10; ...
                -7200.5, 5.0, 1000000, 4992799.5, 0.0; ...
                -7200.5, -5.0, 12345678, -61735590.5, 0.0; ...
                2592000.3333333335, 0.1, 1000, 2592100.3333333335, ...
                    5.551115123125783e-15; ...
                2592000.3333333335, 60.0, 12345678, 743332680.3333334, ...
                    -3.958120942115784e-08; ...
                0.0, 0.1, 1000, 100.0, 5.551115123125783e-15; ...
                0.0, 0.3333333333333333, 12345678, 4115226.0, ...
                    -2.2844093283680422e-10];
            for row = 1:size(fixture, 1)
                g = gjToolbox.Grid.fromSeconds(fixture(row, 2), 2e7, ...
                    Origin = fixture(row, 1));
                [t, tLo] = g.offset(fixture(row, 3));
                tc.verifyEqual([t, tLo], fixture(row, 4:5), 'AbsTol', 0, ...
                    sprintf('origin = %.17g, h = %.17g, k = %d', ...
                    fixture(row, 1:3)));
            end
            tc.verifyEqual(nnz(fixture(:, 5)), 7, ...
                'the fixture lost its nonzero low parts and proves nothing');
        end

        function tOriginRoundTripIsExact(tc)
            % [PRECISION] indexOf(offset(k)) == k on the axis, exactly.
            %   The origins are the awkward ones - a fraction that does not
            %   terminate in binary, a negative half-second, thirty days and
            %   a third - because an origin of 3600 would round-trip under
            %   an implementation that ignored the residuals.
            rng(20260915);
            k = sort(randi([0 1e7], 1, 1e5));
            for origin = [1e6 + 0.1, -7200.5, 2592000 + 1 / 3]
                for h = [0.1, 1 / 3, -5]
                    g = gjToolbox.Grid.fromSeconds(h, 2e7, Origin = origin);
                    [t, tLo] = g.offset(k);
                    tc.verifyEqual(g.indexOf(t, tLo), double(k), ...
                        'AbsTol', 0, sprintf(['the round trip on the ' ...
                        'axis is not exact: origin = %.17g, h = %.17g'], ...
                        origin, h));
                end
            end
        end

        function tNoToleranceScalesWithTheEpoch(tc)
            % [PRECISION] The F-01 regression, stated directly.
            %   Two grids differing only in epoch - 2000 and 2026, twenty-
            %   six years and 8.2e8 s apart - must agree bit for bit on
            %   every offset, every index and every containment verdict.
            %   Against the v1.8 formulation this test fails.
            h = 5;
            N = 17280;
            g1 = gjToolbox.Grid(datetime(2000, 1, 1), h, N);
            g2 = gjToolbox.Grid(tGrid.Epoch2026, h, N);
            k = 0:37:N;
            tc.verifyEqual(g2.offset(k), g1.offset(k), 'AbsTol', 0);
            probe = [0, 0.5, 1e-9, 86400 - 1e-9, 86400, 86400 + 1e-3];
            tc.verifyEqual(g2.contains(probe), g1.contains(probe));
            tc.verifyEqual(g2.indexOf(probe), g1.indexOf(probe), ...
                'AbsTol', 0);
        end

        function tMjdIsTwoPart(tc)
            % [PRECISION] The MJD round trip keeps sub-microsecond time.
            %   A single-double MJD near 61000 has eps of 1.5e-11 d, which
            %   is 1.3 microseconds - so the fraction is stored separately
            %   and recomputed from seconds, not by subtracting the day.
            epoch = tGrid.Epoch2026 + seconds(0.123456789);
            g = gjToolbox.Grid(epoch, 5, 10);
            % ASSERTED ON THE NUMBER, NOT THROUGH A ROUND TRIP. The
            % fraction must still carry the sub-second part: taking it as
            % d - whole instead, with d a duration in milliseconds near
            % 5.3e12, loses about 6e-7 s - which is the defect this exists
            % to catch, and which a microsecond-scale tolerance would let
            % through.
            tc.verifyEqual(g.EpochMjd(2) * 86400, 0.123456789, ...
                'AbsTol', 1e-8);
            back = gjToolbox.Grid.fromMjd(g.EpochMjd, 5, 10);
            tc.verifyLessThan(abs(seconds(back.Epoch - epoch)), ...
                tGrid.datetimeTolerance());
        end

        function tLeapSecondCountsFromTheEndOfItsDay(tc)
            % [PRECISION] TAI - UTC on and after an insertion day.
            %   ORACLE: IERS Bulletin C. The leap second is inserted at
            %   23:59:60 of its day, so TAI - UTC is 36 s throughout
            %   2016-12-31 and 37 s from 2017-01-01 00:00; 10 s throughout
            %   1972-06-30 and 11 s from 1972-07-01. utcToTai gave the whole
            %   insertion day the new offset, a 1 s epoch error, and no test
            %   epoch fell on such a day (decision D-260). Integers, so the
            %   tolerance is zero.
            cases = {datetime(2016, 12, 31, 12, 0, 0), 36; ...
                datetime(2016, 12, 31, 23, 59, 59), 36; ...
                datetime(2017, 1, 1, 0, 0, 0), 37; ...
                datetime(1972, 6, 30, 12, 0, 0), 10; ...
                datetime(1972, 6, 30, 23, 59, 59), 10; ...
                datetime(1972, 7, 1, 0, 0, 0), 11};
            for i = 1:size(cases, 1)
                utc = cases{i, 1};
                got = seconds(gjToolbox.Grid.utcToTai(utc) - utc);
                tc.verifyEqual(got, cases{i, 2}, sprintf('TAI - UTC at %s', ...
                    string(utc)));
            end
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'property'})

        function tReverseIsAnInvolution(tc)
            % [PROPERTY] reverse().reverse() is the original grid.
            g = gjToolbox.Grid(tGrid.Epoch2026, 5, 240, ...
                Breakpoints = [300 600 1050]);
            gg = g.reverse().reverse();
            tc.verifyEqual(gg.Step, g.Step, 'AbsTol', 0);
            tc.verifyEqual(gg.N, g.N);
            tc.verifyEqual(seconds(gg.Epoch - g.Epoch), 0, ...
                'AbsTol', tGrid.datetimeTolerance());
            % The breakpoints are re-derived from integer node indices, so
            % they carry no datetime rounding and are compared exactly.
            tc.verifyEqual(sort(gg.Breakpoints), sort(g.Breakpoints), ...
                'AbsTol', 0);
        end

        function tReverseVisitsTheSameInstants(tc)
            % [PROPERTY] Node k forward is node N-k backward, as an instant.
            g = gjToolbox.Grid(tGrid.Epoch2026, 5, 240);
            r = g.reverse();
            k = 0:240;
            forward = g.datetime(k);
            backward = r.datetime(g.N - k);
            tc.verifyLessThan(max(abs(seconds(forward - backward))), ...
                tGrid.datetimeTolerance());
        end

        function tSegmentsTileTheArcExactly(tc)
            % [PROPERTY] The segments partition 0..N with no gap or overlap.
            g = gjToolbox.Grid(tGrid.Epoch2026, 5, 1000, ...
                Breakpoints = [500 2500 4000]);
            S = g.Segments;
            tc.verifyEqual(S.FirstNode(1), 0);
            tc.verifyEqual(S.LastNode(end), g.N);
            tc.verifyEqual(S.FirstNode(2:end), S.LastNode(1:end - 1));
            tc.verifyTrue(all(S.LastNode > S.FirstNode));
        end

        function tSegmentGridsCoverTheSameNodes(tc)
            % [PROPERTY] Each sub-grid's nodes are the parent's, shifted.
            g = gjToolbox.Grid(tGrid.Epoch2026, 5, 1000, ...
                Breakpoints = [500 2500]);
            for i = 1:height(g.Segments)
                sub = g.segment(i);
                first = g.Segments.FirstNode(i);
                tc.verifyEqual(sub.N, ...
                    g.Segments.LastNode(i) - first);
                tol = tGrid.datetimeTolerance();
                tc.verifyLessThan(abs(seconds( ...
                    sub.datetime(0) - g.datetime(first))), tol);
                tc.verifyLessThan(abs(seconds( ...
                    sub.datetime(sub.N) - ...
                    g.datetime(g.Segments.LastNode(i)))), tol);
            end
        end

        function tBackwardArcsWork(tc)
            % [PROPERTY] A negative step is a first-class grid, not a hack.
            g = gjToolbox.Grid(tGrid.Epoch2026, -5, 100);
            tc.verifyEqual(g.span(), [0 -500], 'AbsTol', 0);
            tc.verifyTrue(g.contains(-250));
            tc.verifyFalse(g.contains(250));
            tc.verifyEqual(g.indexOf(-250), 50, 'AbsTol', 0);
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'unit'})

        function tConstructionFromEveryTimeForm(tc)
            % [UNIT] datetime, MJD, two-part MJD, UTC and bare seconds.
            g1 = gjToolbox.Grid(tGrid.Epoch2026, 5, 10);
            g2 = gjToolbox.Grid.fromMjd(g1.EpochMjd, 5, 10);
            g3 = gjToolbox.Grid.fromMjd(sum(g1.EpochMjd), 5, 10);
            tc.verifyLessThan(abs(seconds(g2.Epoch - g1.Epoch)), ...
                tGrid.datetimeTolerance());
            tc.verifyLessThan(abs(seconds(g3.Epoch - g1.Epoch)), 1e-3);

            g4 = gjToolbox.Grid.fromSeconds(5, 10);
            tc.verifyTrue(isnat(g4.Epoch));
            tc.verifyTrue(all(isnan(g4.EpochMjd)));
            tc.verifyEqual(g4.offset(10), 50, 'AbsTol', 0);

            utc = datetime(2026, 3, 1, 'TimeZone', 'UTC');
            g5 = gjToolbox.Grid.fromUTC(utc, 5, 10);
            % TAI - UTC has been 37 s since 2017-01-01 and no leap second
            % has been announced since; the assertion is a band, so a
            % future leap second is a finding rather than a false failure.
            offsetSeconds = seconds(g5.Epoch - tGrid.Epoch2026);
            tc.verifyGreaterThanOrEqual(offsetSeconds, 37);
            tc.verifyLessThanOrEqual(offsetSeconds, 40);
        end

        function tFromSpanDerivesN(tc)
            % [UNIT] A commensurate span gives the expected node count.
            g = gjToolbox.Grid.fromSpan(tGrid.Epoch2026, 5, [0 86400]);
            tc.verifyEqual(g.N, 17280);
            g2 = gjToolbox.Grid.fromSpan(tGrid.Epoch2026, -5, [0 -3600]);
            tc.verifyEqual(g2.N, 720);
        end

        function tFromSpanKeepsTheEpochAndSetsTheOrigin(tc)
            % [UNIT] ONE AXIS: node 0 of [3600 7200] is AT 3600 (D-159).
            %   The grid used to be re-based onto epoch + tspan(1), which put
            %   node 0 at offset 0 and every time the run handed back an hour
            %   early. The epoch now stays the caller's and the span's start
            %   is the origin, so the axis the caller wrote tspan on is the
            %   one every offset is read on.
            g = gjToolbox.Grid.fromSpan(tGrid.Epoch2026, 60, [3600 7200]);
            tc.verifyEqual(g.Epoch, tGrid.Epoch2026);
            tc.verifyEqual(g.Origin, 3600, 'AbsTol', 0);
            tc.verifyEqual(g.N, 60);
            tc.verifyEqual(g.offset(0), 3600, 'AbsTol', 0);
            tc.verifyEqual(g.span(), [3600 7200], 'AbsTol', 0);
            tc.verifyEqual(g.indexOf(5400), 30, 'AbsTol', 0);
            tc.verifyEqual(g.contains([3599, 3600, 7200, 7201]), ...
                [false, true, true, false]);
            tc.verifyLessThan(abs(seconds(g.datetime(0) - ...
                (tGrid.Epoch2026 + seconds(3600)))), ...
                tGrid.datetimeTolerance());
            back = gjToolbox.Grid.fromSpan(NaT, -60, [7200 3600]);
            tc.verifyEqual(back.span(), [7200 3600], 'AbsTol', 0);
            tc.verifyEqual(back.indexOf(3600), 60, 'AbsTol', 0);
        end

        function tBreakpointsSegmentsAndReverseStayOnTheAxis(tc)
            % [UNIT] Nothing derived from a grid leaves its axis (D-159).
            %   Breakpoints are given and stored as times on the axis; a
            %   segment starts where it starts on it; a reversed grid keeps
            %   the epoch and moves only the origin to the far end.
            g = gjToolbox.Grid(tGrid.Epoch2026, 5, 240, Origin = 1000, ...
                Breakpoints = [1300 1600]);
            tc.verifyEqual(g.Breakpoints, [1300 1600], 'AbsTol', 0);
            tc.verifyEqual(g.Segments.StartOffset.', [1000 1300 1600], ...
                'AbsTol', 0);
            tc.verifyEqual(g.Segments.EndOffset(end), 2200, 'AbsTol', 0);
            tc.verifyError(@() gjToolbox.Grid(tGrid.Epoch2026, 5, 240, ...
                Origin = 1000, Breakpoints = 900), 'gjToolbox:grid:outsideSpan');
            sub = g.segment(2);
            tc.verifyEqual(sub.Epoch, g.Epoch);
            tc.verifyEqual(sub.span(), [1300 1600], 'AbsTol', 0);
            r = g.reverse();
            tc.verifyEqual(r.Epoch, g.Epoch);
            tc.verifyEqual(r.Step, -5);
            tc.verifyEqual(r.span(), [2200 1000], 'AbsTol', 0);
            tc.verifyEqual(sort(r.Breakpoints), [1300 1600], 'AbsTol', 0);
        end

        function tTimeScaleIsCarried(tc)
            % [UNIT] The scale travels with the object, not by convention.
            g = gjToolbox.Grid(tGrid.Epoch2026, 5, 10);
            tc.verifyEqual(g.TimeScale, "TAI");
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'contract'})

        function tIncommensurateSpanErrorsAndNamesTwoSteps(tc)
            % [CONTRACT] The documented identifier, and a usable message.
            f = @() gjToolbox.Grid.fromSpan(tGrid.Epoch2026, 7, [0 86400]);
            tc.verifyError(f, 'gjToolbox:grid:incommensurate');
            try
                f();
            catch err
                msg = err.message;
            end
            tc.verifyTrue(contains(msg, 'NOT truncated'));
            % The two named step sizes must actually work.
            numbers = regexp(msg, '(\d+\.?\d*(?:e[-+]?\d+)?) s \((\d+) steps\)', ...
                'tokens');
            tc.verifyNumElements(numbers, 2);
            for i = 1:2
                hSuggested = str2double(numbers{i}{1});
                nSuggested = str2double(numbers{i}{2});
                gOk = gjToolbox.Grid.fromSpan(tGrid.Epoch2026, ...
                    hSuggested, [0 86400]);
                tc.verifyEqual(gOk.N, nSuggested, sprintf( ...
                    'the message suggested h = %.17g, which does not fit', ...
                    hSuggested));
            end
        end

        function tZonedEpochIsRefused(tc)
            % [CONTRACT] A time scale is never reinterpreted.
            utc = datetime(2026, 3, 1, 'TimeZone', 'UTC');
            tc.verifyError(@() gjToolbox.Grid(utc, 5, 10), ...
                'gjToolbox:grid:timeScale');
            local = datetime(2026, 3, 1, 'TimeZone', 'Europe/Berlin');
            tc.verifyError(@() gjToolbox.Grid(local, 5, 10), ...
                'gjToolbox:grid:timeScale');
        end

        function tBadStepAndNodeCountError(tc)
            % [CONTRACT] Every documented refusal, with its identifier.
            e = tGrid.Epoch2026;
            tc.verifyError(@() gjToolbox.Grid(e, 0, 10), ...
                'gjToolbox:grid:step');
            tc.verifyError(@() gjToolbox.Grid(e, NaN, 10), ...
                'gjToolbox:grid:step');
            tc.verifyError(@() gjToolbox.Grid(e, Inf, 10), ...
                'gjToolbox:grid:step');
            tc.verifyError(@() gjToolbox.Grid(e, 5, 0), ...
                'gjToolbox:grid:nodeCount');
            tc.verifyError(@() gjToolbox.Grid(e, 5, 2.5), ...
                'gjToolbox:grid:nodeCount');
        end

        function tNoEpochRefusesAbsoluteTime(tc)
            % [CONTRACT] A grid without an epoch never invents one.
            g = gjToolbox.Grid.fromSeconds(5, 10);
            tc.verifyError(@() g.datetime(3), 'gjToolbox:grid:noEpoch');
        end

        function tOutOfRangeBreakpointErrors(tc)
            % [CONTRACT] Outside the arc is a planning mistake, not a clamp.
            tc.verifyError(@() gjToolbox.Grid(tGrid.Epoch2026, 5, 10, ...
                Breakpoints = 500), 'gjToolbox:grid:outsideSpan');
            tc.verifyError(@() gjToolbox.Grid(tGrid.Epoch2026, 5, 10, ...
                Breakpoints = -5), 'gjToolbox:grid:outsideSpan');
        end

        function tNonFiniteBreakpointAndEpochAreRefused(tc)
            % [CONTRACT] Not a time is not a time on the axis (D-285).
            %   Measured before: Breakpoints = NaN was dropped with a
            %   "snapped by NaN s" warning, and fromMjd(NaN) built a grid
            %   whose epoch was NaT; fromUTC(NaT) did the same. A grid with
            %   no instant is fromSeconds, which says so.
            e = tGrid.Epoch2026;
            for bad = [NaN Inf -Inf]
                tc.verifyError(@() gjToolbox.Grid(e, 5, 10, ...
                    Breakpoints = [20 bad]), 'gjToolbox:grid:outsideSpan');
            end
            tc.verifyError(@() gjToolbox.Grid.fromMjd(NaN, 5, 10), ...
                'gjToolbox:grid:epoch');
            tc.verifyError(@() gjToolbox.Grid.fromMjd([61000 Inf], 5, 10), ...
                'gjToolbox:grid:epoch');
            tc.verifyError(@() gjToolbox.Grid.fromUTC(NaT, 5, 10), ...
                'gjToolbox:grid:epoch');
        end

        function tFromSpanRefusesAMisfitAboveTheSpansRoundoff(tc)
            % [CONTRACT] "Errors rather than truncating", at any length.
            %   ORACLE: the roundoff a whole-step span can carry, 4 eps
            %   max|tspan| / |h| steps (derived in Grid.stepsInSpan). The
            %   tolerance was 1e-9 |ratio| and grew with N: thirty days of
            %   5 s steps with 2 ms over, 4e-4 steps, was accepted and
            %   truncated (D-284). Now 4.6e-10 steps there. The accepted
            %   spans are whole numbers of steps whose ratio is not exact in
            %   binary - 0.3 / 0.1 is 2.9999999999999996 - and one at a
            %   large origin, where the tolerance is the roundoff of 7.5e8.
            e = tGrid.Epoch2026;
            tc.verifyError(@() gjToolbox.Grid.fromSpan(e, 5, ...
                [0 2592000.002]), 'gjToolbox:grid:incommensurate');
            tc.verifyError(@() gjToolbox.Grid.fromSpan(e, 5, ...
                [0 86400 + 1e-6]), 'gjToolbox:grid:incommensurate');
            tc.verifyEqual(gjToolbox.Grid.fromSpan(e, 0.1, [0 0.3]).N, 3);
            tc.verifyEqual(gjToolbox.Grid.fromSpan(e, 1 / 3, [0 2592000]).N, ...
                7776000);
            tc.verifyEqual(gjToolbox.Grid.fromSpan(e, 60, ...
                [7.5e8 7.5e8 + 86400]).N, 1440);
            tc.verifyEqual(gjToolbox.Grid.fromSpan(e, -0.1, [0.3 0]).N, 3);
        end

        function tOffNodeBreakpointWarnsWithTheShift(tc)
            % [CONTRACT] Snapping happens, and says so with a number.
            tc.verifyWarning(@() gjToolbox.Grid(tGrid.Epoch2026, 5, 100, ...
                Breakpoints = 123), 'gjToolbox:grid:breakpointSnapped');
            w = warning('off', 'gjToolbox:grid:breakpointSnapped');
            restore = onCleanup(@() warning(w));
            g = gjToolbox.Grid(tGrid.Epoch2026, 5, 100, Breakpoints = 123);
            tc.verifyEqual(g.Breakpoints, 125, 'AbsTol', 0);
        end

        function tArcEndsAreNotBreakpoints(tc)
            % [CONTRACT] Node 0 and node N are never interior restarts.
            g = gjToolbox.Grid(tGrid.Epoch2026, 5, 100, ...
                Breakpoints = [0 250 500]);
            tc.verifyEqual(g.Breakpoints, 250, 'AbsTol', 0);
            tc.verifyEqual(height(g.Segments), 2);
        end

        function tSegmentIndexIsChecked(tc)
            % [CONTRACT] An out-of-range segment errors by name.
            g = gjToolbox.Grid(tGrid.Epoch2026, 5, 100);
            tc.verifyError(@() g.segment(0), 'gjToolbox:grid:segment');
            tc.verifyError(@() g.segment(2), 'gjToolbox:grid:segment');
        end

        function tImmutability(tc)
            % [CONTRACT] A grid cannot be edited after construction.
            g = gjToolbox.Grid(tGrid.Epoch2026, 5, 100);
            tc.verifyError(@() setStep(g), 'MATLAB:class:SetProhibited');

            function setStep(grid)
                grid.Step = 10;
            end
        end

        function tPreLeapSecondUtcIsRefused(tc)
            % [CONTRACT] Before 1972 no leap-second table applies. Say so.
            utc = datetime(1970, 1, 1, 'TimeZone', 'UTC');
            tc.verifyError(@() gjToolbox.Grid.fromUTC(utc, 5, 10), ...
                'gjToolbox:grid:timeScale');
        end
    end
end
