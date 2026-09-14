classdef tGrid < matlab.unittest.TestCase
%TGRID Tests for gjToolbox.Grid.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    a mathematical identity that must hold for all inputs
%     [CONTRACT]    the documented interface: shapes, identifiers, counts
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [PERF]        cost, in force evaluations first and seconds second
%     [REGRESSION]  frozen fixture comparison

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-09-14 07:40 UTC by Claude Fable 5.1 (Anthropic).

    methods (TestClassSetup)
        function addRepoToPath(tc)
            root = fileparts(fileparts(mfilename('fullpath')));
            tc.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                {fullfile(root, 'toolbox'), fullfile(root, 'tools')}));
        end
    end

    methods (Test, TestTags = {'unit'})

        function tConstructFromUnzonedDatetime(tc)
            % [UNIT] An unzoned datetime is the TAI clock; day and seconds
            % of day follow; the datetime round-trips.
            g = gjToolbox.Grid(datetime(2026, 3, 1, 6, 0, 0), 5, 17280);
            tc.verifyEqual(g.TimeScale, "TAI");
            tc.verifyEqual(g.EpochDay, 61100);          % MJD of 2026-03-01
            tc.verifyEqual(g.EpochSec, 21600);
            tc.verifyEqual(g.EpochMjd, 61100 + 0.25);
            tc.verifyEqual(g.Step, 5);
            tc.verifyEqual(g.N, 17280);
            tc.verifyEmpty(g.Breakpoints);
            tc.verifyEqual(height(g.Segments), 1);
            tc.verifyEqual(seconds(g.Epoch - datetime(2026, 3, 1, 6, 0, 0)), 0);
            tc.verifyEmpty(g.Epoch.TimeZone);
        end

        function tConstructFromMjdForms(tc)
            % [UNIT] A scalar MJD and a two-part [mjdInt mjdFrac] both land
            % on day + seconds; the scalar loses only what one double holds.
            g1 = gjToolbox.Grid(61100.25, 5, 10);
            g2 = gjToolbox.Grid([61100, 0.25], 5, 10);
            tc.verifyEqual(g1.EpochDay, 61100);
            tc.verifyEqual(g1.EpochSec, 21600);
            tc.verifyEqual(g2.EpochDay, g1.EpochDay);
            tc.verifyEqual(g2.EpochSec, g1.EpochSec);
            tc.verifyEqual(seconds(g2.Epoch - datetime(2026, 3, 1, 6, 0, 0)), 0);
            g0 = gjToolbox.Grid(0, 60, 3);                  % unit-test epoch
            tc.verifyEqual(g0.Epoch, datetime(1858, 11, 17), 'AbsTol', seconds(0));
        end

        function tSpanDerivesN(tc)
            % [UNIT] Span = 86400 with h = 5 gives N = 17280, and the last
            % node is the span.
            g = gjToolbox.Grid(0, 5, Span = 86400);
            tc.verifyEqual(g.N, 17280);
            tc.verifyEqual(g.span(), [0 86400]);
            gb = gjToolbox.Grid(0, -30, Span = -3600);       % backward arc
            tc.verifyEqual(gb.N, 120);
            tc.verifyEqual(gb.span(), [0 -3600]);
        end

        function tBreakpointsMakeSegments(tc)
            % [UNIT] Two breakpoints give three segments that partition the
            % nodes; segment(i) is a grid starting at the segment's node.
            g = gjToolbox.Grid(datetime(2026, 3, 1), 5, 17280, ...
                Breakpoints = [7200 3600]);
            tc.verifyEqual(g.Breakpoints, [3600 7200]);
            T = g.Segments;
            tc.verifyEqual(T.Segment.', [1 2 3]);
            tc.verifyEqual(T.FirstNode.', [0 720 1440]);
            tc.verifyEqual(T.LastNode.', [720 1440 17280]);
            tc.verifyEqual(T.Steps.', [720 720 15840]);
            tc.verifyEqual(T.StartOffset.', [0 3600 7200]);
            tc.verifyEqual(T.EndOffset.', [3600 7200 86400]);
            s = g.segment(2);
            tc.verifyEqual(seconds(s.Epoch - datetime(2026, 3, 1, 1, 0, 0)), 0);
            tc.verifyEqual(s.N, 720);
            tc.verifyEqual(s.Step, 5);
            tc.verifyEmpty(s.Breakpoints);
            % a breakpoint on node 0 or N is a no-op and is dropped
            g2 = gjToolbox.Grid(0, 5, 100, Breakpoints = [0 250 500]);
            tc.verifyEqual(g2.Breakpoints, 250);
        end

        function tOriginShiftsTheNodeAxisNotTheEpoch(tc)
            % [UNIT] Origin = 3600 puts node 0 an hour after the epoch: the
            % offsets, the span, contains, indexOf, the datetimes and the
            % segment offsets all carry it; the epoch does not move; the
            % two-part offset stays exact with a non-representable origin
            % (D-50). segment() and reverse() fold the origin into their
            % epochs and start from Origin 0.
            g = gjToolbox.Grid(datetime(2026, 3, 1), 60, 10, Origin = 3600, ...
                Breakpoints = 3900);
            tc.verifyEqual(g.Origin, 3600);
            tc.verifyEqual(g.offset(0), 3600);
            tc.verifyEqual(g.offset(10), 4200);
            tc.verifyEqual(g.span(), [3600 4200]);
            tc.verifyEqual(g.indexOf([3600 3660 3690]), [0 1 1.5]);
            tc.verifyEqual(g.contains([3599 3600 4200 4201]), [false true true false]);
            tc.verifyEqual(seconds(g.datetime(0) - g.Epoch), 3600);
            tc.verifyEqual(seconds(g.Epoch - datetime(2026, 3, 1)), 0);
            tc.verifyEqual(g.Breakpoints, 3900);
            tc.verifyEqual(g.Segments.StartOffset.', [3600 3900]);
            tc.verifyEqual(g.Segments.EndOffset.', [3900 4200]);
            s = g.segment(2);
            tc.verifyEqual(s.Origin, 0);
            tc.verifyEqual(seconds(s.Epoch - datetime(2026, 3, 1, 1, 5, 0)), 0);
            r = g.reverse();
            tc.verifyEqual(r.Origin, 0);
            tc.verifyEqual(r.datetime(10), g.datetime(0));
            tc.verifyEqual(r.Breakpoints, -300);
            g2 = gjToolbox.Grid(0, 1 + 2^-40, 2^21, Origin = 0.1);
            [t, e] = g2.offset(2^20 + 1);
            tc.verifyEqual(t + e, 0.1 + (2^20 + 1) * (1 + 2^-40), 'AbsTol', 0);
            tc.verifyEqual(t, 0.1 + 2^20 + 1 + 2^-20);
            tc.verifyEqual(g2.indexOf(t), 2^20 + 1);
        end

        function tReverseTraversesTheSameNodes(tc)
            % [UNIT] Epoch at node N, negative step, mirrored breakpoints.
            g = gjToolbox.Grid(datetime(2026, 3, 1), 5, 17280, ...
                Breakpoints = 3600);
            r = g.reverse();
            tc.verifyEqual(r.Step, -5);
            tc.verifyEqual(r.N, 17280);
            tc.verifyEqual(seconds(r.Epoch - datetime(2026, 3, 2)), 0);
            tc.verifyEqual(r.Breakpoints, -(86400 - 3600));
            tc.verifyEqual(r.datetime(17280), g.datetime(0));
            tc.verifyEqual(r.datetime(720), g.datetime(17280 - 720));
        end

        function tContainsIsJudgedInStepUnits(tc)
            % [UNIT] The last node is inside; one step past it is not; the
            % tolerance is 4*eps*|h|*N (help ALGORITHM), not a fraction of t.
            g = gjToolbox.Grid(datetime(2026, 3, 1), 5, 17280);
            tol = 4 * eps * 5 * 17280;
            tc.verifyTrue(g.contains(86400));
            tc.verifyTrue(g.contains(0));
            tc.verifyTrue(g.contains(86400 + tol / 2));
            tc.verifyFalse(g.contains(86400 + 10 * tol));
            tc.verifyFalse(g.contains(-1));
            tc.verifyEqual(g.contains([0 1 86400 86405]), [true true true false]);
        end

        function tFromUtcAppliesTheLeapTable(tc)
            % [UNIT] TAI - UTC is 37 s from 2017-01-01 and 36 s just
            % before; a UTCLeapSeconds instant inside the inserted second
            % maps to the TAI second that exists there.
            g = gjToolbox.Grid.fromUTC(datetime(2026, 3, 1), 5, 10);
            tc.verifyEqual(seconds(g.Epoch - datetime(2026, 3, 1)), 37);
            gz = gjToolbox.Grid.fromUTC(datetime(2026, 3, 1, 'TimeZone', 'UTC'), 5, 10);
            tc.verifyEqual(gz.Epoch, g.Epoch);
            gPre = gjToolbox.Grid.fromUTC(datetime(2016, 12, 31, 23, 59, 59), 5, 10);
            tc.verifyEqual( ...
                seconds(gPre.Epoch - datetime(2016, 12, 31, 23, 59, 59)), 36);
            leap = datetime(2016, 12, 31, 23, 59, 60, 'TimeZone', 'UTCLeapSeconds');
            gLeap = gjToolbox.Grid.fromUTC(leap, 5, 10);
            tc.verifyEqual(seconds(gLeap.Epoch - datetime(2017, 1, 1, 0, 0, 36)), 0);
            g72 = gjToolbox.Grid.fromUTC(datetime(1972, 1, 1), 5, 10);
            tc.verifyEqual(seconds(g72.Epoch - datetime(1972, 1, 1)), 10);
        end

    end

    methods (Test, TestTags = {'precision'})

        function tOffsetIsExactAtTenMillionSteps(tc)
            % [PRECISION] k = 1e7, h = 5 s, epoch 2026: the product is an
            % integer and both parts are exact (residual 0). With a step
            % that is not representable the residual carries the rest: h =
            % 1 + 2^-40 and k = 2^20 + 1 give t = 2^20 + 1 + 2^-20 and e =
            % 2^-40, both exactly (the product needs 61 bits, a double
            % holds 53).
            g = gjToolbox.Grid(datetime(2026, 3, 1), 5, 1e7);
            [t, e] = g.offset(1e7);
            tc.verifyEqual(t, 5e7);
            tc.verifyEqual(e, 0);
            tc.verifyLessThan(abs(seconds(g.datetime(1e7) - g.Epoch) - 5e7), 1e-9);
            h = 1 + 2^-40;
            g2 = gjToolbox.Grid(datetime(2026, 3, 1), h, 2^21);
            [t, e] = g2.offset(2^20 + 1);
            tc.verifyEqual(t, 2^20 + 1 + 2^-20);
            tc.verifyEqual(e, 2^-40);
        end

        function tIndexOfRoundTripsOneMillionNodes(tc)
            % [PRECISION] indexOf(offset(k)) == k bitwise for 1e6 random
            % integer k, with an integer step and with h = 0.1, whose
            % products round.
            rng(20260914, 'twister');
            for h = [5, 0.1, -30]
                N = 1e7;
                g = gjToolbox.Grid(datetime(2026, 3, 1), h, N);
                k = floor(rand(1, 1e6) * (N + 1));
                tc.verifyEqual(g.indexOf(g.offset(k)), k, sprintf('h = %g', h));
            end
            g = gjToolbox.Grid(0, 5, 100);
            tc.verifyEqual(g.indexOf(12.5), 2.5);       % off-node stays fractional
        end

        function tOffsetsDoNotDependOnTheEpoch(tc)
            % [PRECISION] Epoch invariance (R3): the same offsets from MJD 0
            % and from 2026, bitwise.
            g0 = gjToolbox.Grid(0, 0.1, 1e6);
            g1 = gjToolbox.Grid(datetime(2026, 3, 1, 12, 34, 56.789), 0.1, 1e6);
            k = 0:1000:1e6;
            [t0, e0] = g0.offset(k);
            [t1, e1] = g1.offset(k);
            tc.verifyEqual(t1, t0);
            tc.verifyEqual(e1, e0);
        end

    end

    methods (Test, TestTags = {'property'})

        function tReverseTwiceIsTheIdentity(tc)
            % [PROPERTY] reverse().reverse() == original. Bitwise for an
            % integer-valued epoch shift (h = 5, h = -30); for h = 0.1 the
            % epoch seconds are moved by N*h and back, so they agree to
            % 2*eps(86400) = 2.9e-11 s (two roundings of a seconds-of-day
            % value below 86400).
            for h = [5, -30]
                g = gjToolbox.Grid(datetime(2026, 3, 1, 6, 0, 0), h, 1000, ...
                    Breakpoints = [100 400] * h);
                rr = g.reverse().reverse();
                tc.verifyEqual(rr.EpochDay, g.EpochDay);
                tc.verifyEqual(rr.EpochSec, g.EpochSec);
                tc.verifyEqual(rr.Step, g.Step);
                tc.verifyEqual(rr.N, g.N);
                tc.verifyEqual(rr.Breakpoints, g.Breakpoints);
                tc.verifyEqual(rr.Segments, g.Segments);
            end
            g = gjToolbox.Grid(datetime(2026, 3, 1, 6, 0, 0), 0.1, 12345);
            rr = g.reverse().reverse();
            tc.verifyEqual(rr.EpochDay, g.EpochDay);
            tc.verifyEqual(rr.EpochSec, g.EpochSec, 'AbsTol', 2 * eps(86400));
        end

        function tSegmentsPartitionTheNodes(tc)
            % [PROPERTY] For random breakpoint sets the segments tile 0..N
            % without gap or overlap and the steps sum to N.
            rng(1, 'twister');
            for trial = 1:20
                N = 1000;
                bp = unique(randi([1, N - 1], 1, randi(6))) * 5;
                g = gjToolbox.Grid(0, 5, N, Breakpoints = bp);
                T = g.Segments;
                tc.verifyEqual(T.FirstNode(1), 0);
                tc.verifyEqual(T.LastNode(end), N);
                tc.verifyEqual(T.FirstNode(2:end), T.LastNode(1:end - 1));
                tc.verifyEqual(sum(T.Steps), N);
                tc.verifyEqual(T.EndOffset - T.StartOffset, T.Steps * 5);
            end
        end

    end

    methods (Test, TestTags = {'contract'})

        function tZonedDatetimeIsRefused(tc)
            % [CONTRACT] Any TimeZone is refused with the documented id and
            % the message names fromUTC.
            for z = {'UTC', 'UTCLeapSeconds', 'Europe/Berlin'}
                d = datetime(2026, 3, 1, 'TimeZone', z{1});
                tc.verifyError(@() gjToolbox.Grid(d, 5, 10), ...
                    'gjToolbox:grid:timeScale');
            end
            dz = datetime(2026, 3, 1, 'TimeZone', 'UTC');
            e = iCatch(@() gjToolbox.Grid(dz, 5, 10));
            tc.verifySubstring(e.message, 'fromUTC');
            id = 'gjToolbox:grid:epochForm';
            tc.verifyError(@() gjToolbox.Grid(NaT, 5, 10), id);
            tc.verifyError(@() gjToolbox.Grid("2026-03-01", 5, 10), id);
            tc.verifyError(@() gjToolbox.Grid([1 2 3], 5, 10), id);
        end

        function tIncommensurateSpanNamesTwoSteps(tc)
            % [CONTRACT] Span 100 s with h = 7 s errors, and the message
            % names 100/14 and 100/15 as the two nearest admissible steps.
            tc.verifyError(@() gjToolbox.Grid(0, 7, Span = 100), ...
                'gjToolbox:grid:incommensurate');
            e = iCatch(@() gjToolbox.Grid(0, 7, Span = 100));
            tc.verifySubstring(e.message, sprintf('%.17g', 100 / 14));
            tc.verifySubstring(e.message, sprintf('%.17g', 100 / 15));
            % within 1e-9 relative is accepted, beyond is not
            g = gjToolbox.Grid(0, 5, Span = 86400 * (1 + 5e-10));
            tc.verifyEqual(g.N, 17280);
            tc.verifyError(@() gjToolbox.Grid(0, 5, Span = 86400 * (1 + 5e-9)), ...
                'gjToolbox:grid:incommensurate');
        end

        function tStepsAreValidated(tc)
            % [CONTRACT] N and Span: exactly one, integer >= 1; h through
            % mustBeStepSize.
            id = 'gjToolbox:grid:steps';
            tc.verifyError(@() gjToolbox.Grid(0, 5), id);
            tc.verifyError(@() gjToolbox.Grid(0, 5, 10, Span = 50), id);
            tc.verifyError(@() gjToolbox.Grid(0, 5, 2.5), id);
            tc.verifyError(@() gjToolbox.Grid(0, 5, 0), id);
            tc.verifyError(@() gjToolbox.Grid(0, 5, Span = 2), id);
            tc.verifyError(@() gjToolbox.Grid(0, 0, 10), ...
                'gjToolbox:validator:stepSize');
        end

        function tBreakpointSnappingWarnsWithTheShift(tc)
            % [CONTRACT] An off-node breakpoint moves to the nearest node
            % with the documented warning naming the shift; one outside the
            % span is an error.
            g = tc.verifyWarning(@() gjToolbox.Grid(0, 5, 100, Breakpoints = 251.2), ...
                'gjToolbox:grid:breakpointSnapped');
            tc.verifyEqual(g.Breakpoints, 250);
            e = [];
            try
                warning('error', 'gjToolbox:grid:breakpointSnapped');   %#ok<CTPCT>
                gjToolbox.Grid(0, 5, 100, Breakpoints = 251.2);
            catch e
            end
            warning('on', 'gjToolbox:grid:breakpointSnapped');
            tc.assertNotEmpty(e);
            tc.verifySubstring(e.message, '1.2');           % the shift in seconds
            tc.verifyWarningFree(@() gjToolbox.Grid(0, 5, 100, Breakpoints = 250));
            tc.verifyError(@() gjToolbox.Grid(0, 5, 100, Breakpoints = 505), ...
                'gjToolbox:grid:breakpointOutside');
            tc.verifyError(@() gjToolbox.Grid(0, 5, 100, Breakpoints = -5), ...
                'gjToolbox:grid:breakpointOutside');
            tc.verifyError(@() g.segment(3), 'gjToolbox:grid:segment');   % S = 2
            tc.verifyError(@() gjToolbox.Grid.fromUTC(datetime(1971, 6, 1), 5, 10), ...
                'gjToolbox:grid:beforeLeapTable');
        end

        function tEveryDocumentedErrorIdentifierExists(tc)
            % [CONTRACT] Documented equals raised (errors and warnings),
            % both directions.
            file  = string(which('gjToolbox.Grid'));
            lines = readlines(file);
            [kind, ~, block] = gjToolboxBuild.helpBlock(file);
            tc.assertEqual(kind, "classdef");
            pat = 'gjToolbox:grid:[a-zA-Z]\w*';
            documented = unique(string(regexp(strjoin(block, newline), pat, 'match')));
            isComment = startsWith(strtrim(lines), "%");
            thrown = unique(string(regexp( ...
                strjoin(lines(~isComment), newline), pat, 'match')));
            tc.verifyEqual(sort(documented(:)), sort(thrown(:)));
        end

        function tGridIsImmutable(tc)
            % [CONTRACT] Every property is SetAccess = immutable.
            g = gjToolbox.Grid(0, 5, 10);
            for p = ["Epoch", "Step", "N", "Breakpoints", "Segments", "EpochDay"]
                tc.verifyError(@() iAssign(g, p), 'MATLAB:class:SetProhibited', p);
            end
        end

        function tShapesFollowTheIndex(tc)
            % [CONTRACT] offset, datetime, indexOf and contains keep the
            % shape of their argument; span is 1x2.
            g = gjToolbox.Grid(datetime(2026, 3, 1), 5, 100);
            [t, e] = g.offset((0:4).');
            tc.verifySize(t, [5 1]); tc.verifySize(e, [5 1]);
            tc.verifySize(g.datetime([1 2; 3 4]), [2 2]);
            tc.verifySize(g.indexOf(zeros(2, 3)), [2 3]);
            tc.verifySize(g.contains(zeros(1, 7)), [1 7]);
            tc.verifySize(g.span(), [1 2]);
            tc.verifyEqual(g.datetime(0), g.Epoch);
        end

    end
end

% -------------------------------------------------------------------------
function e = iCatch(f)
%ICATCH The error f raises, or [].
e = [];
try
    f();
catch e
end
end

function iAssign(g, p)
%IASSIGN Attempt to assign a property (must fail).
g.(p) = 0;
end
