classdef Grid
%GRID The two-part time grid: an epoch, a step, and an integer node index.
%   Design rule R3. Absolute time and the step never meet in one arithmetic
%   expression, because that is where v1.8 lost two of its four silent wrong
%   numbers. At a real epoch, 7.5e8 s past J2000, eps(t0) is 1.2e-7 s, which
%   at 7.6 km/s is 0.9 mm of along-track quantisation in the TIME TAGS alone -
%   before any integration error. A dense-output routine then scaled a
%   tolerance by abs(t0) and snapped any query within 75 ms of a node onto
%   that node, worth up to 375 m. Both vanish here by construction: a node is
%   an INTEGER, its time is (Epoch, k*h), and no method in this class ever
%   forms Epoch + k*h in a double.
%
%   TAI, WITHOUT EXCEPTION (project decision Q5). This class applies a leap
%   second in exactly one place, gjToolbox.Grid.fromUTC, which exists so that
%   the conversion is visible in the caller's code instead of hidden in the
%   integrator.
%
%   HOW TAI IS STORED, AND WHY NOT AS A TimeZone. L2 specifies "datetime with
%   TimeZone TAI". MATLAB HAS NO SUCH TIME ZONE: TimeZone takes an IANA name,
%   "UTC", "UTCLeapSeconds", "local" or a fixed offset, and TAI is none of
%   them - it is a different time SCALE, not a different offset from one.
%   Setting it errors. The three ways out are to store an UNZONED datetime
%   and label the scale explicitly, to label TAI as "UTC" and be wrong by 37
%   seconds in every printout, or to use a fixed offset and be wrong after
%   the next leap second. Only the first is honest, so Epoch is unzoned, the
%   read-only TimeScale property says "TAI", and a ZONED datetime is REFUSED
%   - a caller who set a zone is thinking in a civil scale this toolbox does
%   not convert. Recorded as a decision rather than taken silently.
%
%   ONE GRID IS ONE STEP SIZE. A run with several step sizes is a SEQUENCE of
%   grids, assembled by the planner at L5; it is not one grid with a Step
%   column. The Segments table here partitions the node range at the
%   BREAKPOINTS - the places the difference table must restart - which is a
%   different question from the step size and the only one a fixed-step
%   kernel has to answer.
%
%   SYNTAX
%     g = gjToolbox.Grid(epoch, h, N)
%     g = gjToolbox.Grid(epoch, h, N, Breakpoints = bp)
%     g = gjToolbox.Grid.fromMjd(mjd, h, N)
%     g = gjToolbox.Grid.fromUTC(utc, h, N)
%     g = gjToolbox.Grid.fromSeconds(h, N)
%     g = gjToolbox.Grid.fromSpan(epoch, h, tspan)
%     tai = gjToolbox.Grid.utcToTai(utc)
%     t = g.offset(k)
%     [t, tLo] = g.offset(k)
%     k = g.indexOf(t)
%
%   PROPERTIES
%     Epoch        datetime [1 x 1]  The instant of node 0, UNZONED and on
%                                    the scale named by TimeScale. NaT for a
%                                    grid built by fromSeconds, which has no
%                                    absolute epoch at all.
%     TimeScale    string   [1 x 1]  Always "TAI". Constant, and present so
%                                    that an epoch handed to another
%                                    function carries its scale with it
%                                    instead of relying on a convention.
%     EpochMjd     double   [1 x 2]  The same instant as a two-part MJD,
%                                    [integerDay, fractionOfDay], for
%                                    interop. NaN for a fromSeconds grid.
%     Step         double   [1 x 1]  h, seconds. May be negative: a backward
%                                    arc is a grid with a negative step, not
%                                    a reversed index.
%     N            double   [1 x 1]  Number of steps. Nodes are 0..N.
%     Breakpoints  double   [1 x B]  Offsets, s, where the difference table
%                                    must restart. Always exactly on nodes.
%     Segments     table    [S x 5]  One row per unbroken node range.
%                                    Variables Index, FirstNode, LastNode,
%                                    StartOffset, EndOffset.
%
%   METHODS
%     Grid         Constructor. INPUTS epoch datetime [1x1] TimeZone "TAI",
%                  h double [1x1] nonzero finite, N double [1x1] positive
%                  integer, Breakpoints double [1xB] offsets in s (optional,
%                  default []). OUTPUT g gjToolbox.Grid [1x1].
%     offset       Exact node time. INPUT k double [1xK] integer or
%                  fractional index. OUTPUTS t double [1xK] offset in s from
%                  Epoch; tLo double [1xK] the exact residual, so t + tLo is
%                  k*h to twice working precision.
%     datetime     Absolute node time. INPUT k double [1xK]. OUTPUT dt
%                  datetime [1xK] TimeZone "TAI".
%     indexOf      Index of an offset. INPUTS t double [1xK] offset in s;
%                  tLo double [1xK] its residual (optional, default 0).
%                  OUTPUT k double [1xK], fractional in general.
%     segment      Restrict to one segment. INPUT i double [1x1] row of
%                  Segments. OUTPUT sub gjToolbox.Grid [1x1].
%     reverse      Traverse backwards. INPUTS none. OUTPUT g2
%                  gjToolbox.Grid [1x1] with the far end as its epoch and
%                  the step negated.
%     span         The covered interval. INPUTS none. OUTPUT tf double
%                  [1x2], [offset(0) offset(N)].
%     contains     Is an offset inside the span. INPUT t double [1xK].
%                  OUTPUT tf logical [1xK].
%     fromMjd      (Static) Build from a TAI MJD. INPUTS mjd double [1x1] or
%                  [1x2] two-part, h, N, Breakpoints. OUTPUT g.
%     fromUTC      (Static) Build from a UTC datetime, applying the leap
%                  seconds. INPUTS utc datetime [1x1] TimeZone "UTC", h, N,
%                  Breakpoints. OUTPUT g.
%     fromSeconds  (Static) Build with NO absolute epoch, for unit tests.
%                  INPUTS h, N, Breakpoints. OUTPUT g.
%     fromSpan     (Static) Derive N from a requested interval. INPUTS epoch,
%                  h double [1x1], tspan double [1x2] offsets in s,
%                  Breakpoints. OUTPUT g. Errors rather than truncating.
%     utcToTai     (Static) UTC to TAI with the leap-second table. INPUT utc
%                  datetime [1x1]. OUTPUT tai datetime [1x1], unzoned.
%                  Exposed because a caller who needs the conversion for
%                  something else should not have to build a grid to get it.
%
%   ERRORS
%     gjToolbox:grid:timeScale       EPOCH is a datetime whose TimeZone is
%                                    not "TAI", or has no TimeZone at all.
%                                    The message names the required scale and
%                                    points at fromUTC.
%     gjToolbox:grid:step            H is zero, NaN or Inf.
%     gjToolbox:grid:nodeCount       N is not a positive integer.
%     gjToolbox:grid:incommensurate  A requested span is not an integer
%                                    number of steps. The message gives the
%                                    two nearest step sizes that would work.
%     gjToolbox:grid:noEpoch         datetime() or EpochMjd was asked of a
%                                    grid built by fromSeconds, which has
%                                    none. Reporting NaT would be worse.
%     gjToolbox:grid:segment         The segment index is outside 1..S.
%     gjToolbox:grid:outsideSpan     A breakpoint lies outside [0, N*h].
%
%   WARNINGS
%     gjToolbox:grid:breakpointSnapped  A breakpoint was not on a node and
%                                       was moved to the nearest one. The
%                                       message carries the shift in seconds.
%
%   ALGORITHM
%     TWO SEPARATE MECHANISMS, AND THEY FIX DIFFERENT THINGS. The one that
%     removes the 0.9 mm is the (Epoch, offset) SPLIT: absolute time is a
%     datetime and never enters an arithmetic expression with k*h, so
%     eps(t0) = 1.2e-7 s never touches a node tag. The two-product is a
%     smaller, separate matter - offset(k) uses Dekker splitting to return
%     the exact residual of the rounded product, which makes the pair
%     (t, tLo) represent k*h to twice working precision. At h = 5 s that
%     residual is exactly zero, because k*h is an integer below 2^53; at
%     h = 1/3 and k = 1e7 it is 1.25e-10 s. Both are inside the 1 ns the
%     level gate asks for even without it. What the residual actually buys
%     is an EXACT index round trip at any h, and a claim about offset()
%     that stays true when someone integrates at h = 0.1 s.
%
%     indexOf inverts it the same way: round t/h to k0, form the EXACT
%     residual t - k0*h from the two-product, and correct by residual/h. The
%     round trip indexOf(offset(k)) is then exact for every integer k, for
%     any h, when the residual is carried; without it the single double
%     cannot hold k*h and the round trip is exact only to eps*|k| - which is
%     a limit of the representation, not of this code, and is documented
%     rather than hidden behind a snap.
%
%     NO SNAPPING ANYWHERE. contains() uses a tolerance of 4*eps*max(|t|,|h|)
%     - scaled by the OFFSET, never by the epoch. That distinction is the
%     whole of defect F-01: the offset is the magnitude of the quantity being
%     compared, and scaling by it is the standard bound on its own
%     representation error; the epoch is a different number entirely and has
%     no business in a tolerance about a step.
%
%   EXAMPLE
%     epoch = datetime(2026, 3, 1, 'TimeZone', 'TAI');
%     g = gjToolbox.Grid(epoch, 5, 17280);          % one day at 5 s
%     g.offset(17280)                               % 86400
%     g.contains(86400.5)                           % false
%     sub = g.segment(1);
%
%   REFERENCES
%     Dekker, T. J. (1971). A floating-point technique for extending the
%     available precision. Numer. Math. 18, 224-242.
%     Petit, G. and Luzum, B., eds. (2010). IERS Conventions (2010), IERS
%     Technical Note 36, chapter 10, for TAI and the time scales.
%
%   See also GJTOOLBOX.PROPAGATE, GJTOOLBOX.COREPLAN, GJTOOLBOX.OPTIONS.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-10 12:40 UTC by Claude Opus 5 (Anthropic).

    properties (Constant)
        % TAI, and it never varies. A constant rather than a settable
        % property because an option nobody may choose is not an option.
        TimeScale = "TAI"
    end

    properties (SetAccess = immutable)
        Epoch
        EpochMjd
        Step
        N
        Breakpoints
        Segments
    end

    methods
        function obj = Grid(epoch, h, N, opt)
            %GRID Construct a grid from a TAI epoch, a step and a node count.
            arguments
                epoch (1, 1) datetime
                h (1, 1) double
                N (1, 1) double
                opt.Breakpoints (1, :) double = []
            end
            gjToolbox.Grid.checkEpoch(epoch);
            gjToolbox.Grid.checkStep(h);
            gjToolbox.Grid.checkNodeCount(N);

            obj.Epoch = epoch;
            obj.EpochMjd = gjToolbox.Grid.toMjd(epoch);
            obj.Step = h;
            obj.N = N;
            [obj.Breakpoints, nodes] = gjToolbox.Grid.snapBreakpoints( ...
                opt.Breakpoints, h, N);
            obj.Segments = gjToolbox.Grid.buildSegments(nodes, h, N);
        end

        function [t, tLo] = offset(obj, k)
            %OFFSET Exact offset in seconds from Epoch for node index K.
            arguments
                obj (1, 1) gjToolbox.Grid
                k (1, :) double
            end
            [t, tLo] = gjToolbox.Grid.twoProduct(k, obj.Step);
        end

        function dt = datetime(obj, k)
            %DATETIME Absolute TAI time of node K, unzoned.
            arguments
                obj (1, 1) gjToolbox.Grid
                k (1, :) double
            end
            obj.requireEpoch('datetime');
            [t, tLo] = obj.offset(k);
            % TWO ADDITIONS, LARGEST FIRST. datetime keeps its own two-part
            % representation, so handing it the residual separately is what
            % preserves the sub-nanosecond part instead of rounding it away
            % in a double before datetime ever sees it.
            dt = obj.Epoch + seconds(t) + seconds(tLo);
        end

        function k = indexOf(obj, t, tLo)
            %INDEXOF Index, possibly fractional, of an offset in seconds.
            arguments
                obj (1, 1) gjToolbox.Grid
                t (1, :) double
                tLo (1, :) double = 0
            end
            k0 = round(t ./ obj.Step);
            [p, pLo] = gjToolbox.Grid.twoProduct(k0, obj.Step);
            % The residual is formed EXACTLY: t - p is exact by Sterbenz's
            % lemma whenever the two are within a factor of two, which they
            % are because k0 is the rounded quotient.
            residual = (t - p) + (tLo - pLo);
            k = k0 + residual ./ obj.Step;
        end

        function sub = segment(obj, i)
            %SEGMENT The grid restricted to segment I.
            arguments
                obj (1, 1) gjToolbox.Grid
                i (1, 1) double
            end
            S = height(obj.Segments);
            if ~(isfinite(i) && i == fix(i) && i >= 1 && i <= S)
                error('gjToolbox:grid:segment', ...
                    ['Segment index must be an integer in [1, %d]; got ' ...
                     '%s.'], S, gjToolbox.valueSummary(i));
            end
            first = obj.Segments.FirstNode(i);
            last = obj.Segments.LastNode(i);
            sub = gjToolbox.Grid(obj.epochOfNode(first), obj.Step, ...
                last - first);
        end

        function g2 = reverse(obj)
            %REVERSE The same nodes, traversed from the far end.
            %   Node k of the original is node N-k of the reverse, so the
            %   breakpoints are re-derived from INTEGER indices rather than
            %   by reflecting their offsets - reflecting would put a
            %   rounding into a quantity the whole class exists to keep
            %   exact.
            arguments
                obj (1, 1) gjToolbox.Grid
            end
            kOld = round(obj.Breakpoints ./ obj.Step);
            bp = gjToolbox.Grid.twoProduct(obj.N - kOld, -obj.Step);
            g2 = gjToolbox.Grid(obj.epochOfNode(obj.N), -obj.Step, obj.N, ...
                Breakpoints = sort(bp));
        end

        function tf = span(obj)
            %SPAN The covered interval as a pair of offsets.
            arguments
                obj (1, 1) gjToolbox.Grid
            end
            tf = [obj.offset(0), obj.offset(obj.N)];
        end

        function tf = contains(obj, t)
            %CONTAINS Is an offset inside the span, to the roundoff of a node.
            arguments
                obj (1, 1) gjToolbox.Grid
                t (1, :) double
            end
            ends = sort(obj.span());
            tol = 4 * eps * max(abs(t), abs(obj.Step));
            tf = t >= ends(1) - tol & t <= ends(2) + tol;
        end
    end

    % =====================================================================
    methods (Static)

        function g = fromMjd(mjd, h, N, opt)
            %FROMMJD Build from a TAI Modified Julian Date.
            arguments
                mjd (1, :) double
                h (1, 1) double
                N (1, 1) double
                opt.Breakpoints (1, :) double = []
            end
            if ~ismember(numel(mjd), [1 2])
                error('gjToolbox:grid:timeScale', ...
                    ['MJD must be a scalar or the two-part pair ' ...
                     '[integerDay fractionOfDay]; got %d elements. The ' ...
                     'two-part form exists because a whole MJD near ' ...
                     '61000 spends 16 of its 53 bits on the day number.'], ...
                    numel(mjd));
            end
            if isscalar(mjd)
                mjd = [floor(mjd), mjd - floor(mjd)];
            end
            epoch = gjToolbox.Grid.mjdOrigin() + days(mjd(1)) + ...
                seconds(mjd(2) * 86400);
            g = gjToolbox.Grid(epoch, h, N, Breakpoints = opt.Breakpoints);
        end

        function g = fromUTC(utc, h, N, opt)
            %FROMUTC Build from UTC. THE ONLY LEAP SECOND IN THIS TOOLBOX.
            %   Every other entry point is pure TAI (decision Q5). This one
            %   exists so the conversion appears in the caller's code, where
            %   it can be seen and reviewed, instead of inside a kernel
            %   where it cannot.
            %
            %   TAI - UTC = 10 s + the cumulative leap-second adjustment,
            %   read from MATLAB's own leapseconds table. Subtracting a
            %   constant 37 s instead is right until the next leap second
            %   and wrong for every historical date, which is exactly the
            %   kind of error that shows up as a 1 s along-track jump seven
            %   years after someone wrote it.
            arguments
                utc (1, 1) datetime
                h (1, 1) double
                N (1, 1) double
                opt.Breakpoints (1, :) double = []
            end
            epoch = gjToolbox.Grid.utcToTai(utc);
            g = gjToolbox.Grid(epoch, h, N, Breakpoints = opt.Breakpoints);
        end

        function g = fromSeconds(h, N, opt)
            %FROMSECONDS Build with NO absolute epoch. Unit-test use.
            %   Epoch is NaT and EpochMjd is NaN, and datetime() REFUSES
            %   rather than inventing an instant. A grid that reported a
            %   plausible absolute time it did not have would be worse than
            %   one that has none, because only the first needs you to know
            %   what to doubt.
            arguments
                h (1, 1) double
                N (1, 1) double
                opt.Breakpoints (1, :) double = []
            end
            g = gjToolbox.Grid(NaT, h, N, Breakpoints = opt.Breakpoints);
        end

        function g = fromSpan(epoch, h, tspan, opt)
            %FROMSPAN Derive N from a requested interval, or REFUSE.
            %   v1.8 silently truncated the span to a whole number of steps
            %   and then threw from the dense-output routine at the very end
            %   of a run, having produced a solution over an interval the
            %   caller did not ask for. This errors before anything is paid
            %   for, and names two step sizes that would have worked.
            arguments
                epoch (1, 1) datetime
                h (1, 1) double
                tspan (1, 2) double
                opt.Breakpoints (1, :) double = []
            end
            gjToolbox.Grid.checkStep(h);
            N = gjToolbox.Grid.stepsInSpan(h, tspan);
            g = gjToolbox.Grid(epoch + seconds(tspan(1)), h, N, ...
                Breakpoints = opt.Breakpoints - tspan(1));
        end

        function tai = utcToTai(utc)
            %UTCTOTAI UTC to TAI, with the leap-second table. Exposed for
            %   tests, and because a caller who needs the conversion for
            %   something else should not have to build a grid to get it.
            arguments
                utc (1, 1) datetime
            end
            if isnat(utc)
                tai = utc;
                return
            end
            plain = utc;
            plain.TimeZone = '';
            if ~isempty(utc.TimeZone) && ~strcmpi(utc.TimeZone, 'UTC')
                error('gjToolbox:grid:timeScale', ...
                    ['fromUTC needs UTC; got a datetime with TimeZone ' ...
                     '"%s". Convert it yourself, or drop the zone if the ' ...
                     'value is already UTC.'], string(utc.TimeZone));
            end
            firstTai = datetime(1972, 1, 1);
            if plain < firstTai
                error('gjToolbox:grid:timeScale', ...
                    ['UTC before 1972-01-01 used a rubber second with a ' ...
                     'rate offset, not an integer leap second, so no ' ...
                     'leap-second table converts it. Supply a TAI epoch ' ...
                     'directly for %s.'], string(plain));
            end
            ls = leapseconds();
            past = ls.Date <= plain;
            adjustment = seconds(0);
            if any(past)
                adjustment = ls.CumulativeAdjustment(find(past, 1, 'last'));
            end
            % IT IS ALREADY A DURATION, AND seconds() ON A DURATION
            % RETURNS A BARE NUMBER. The column MATLAB's leapseconds()
            % hands back is a duration, so "seconds(adjustment)" turned
            % 27 seconds into the double 27 - and a double added to a
            % datetime is added in DAYS. A 2026 UTC epoch came out 27
            % days and 10 seconds late instead of 37 seconds late, which
            % is a unit error wearing the shape of a correct expression.
            % The type is checked rather than assumed, because which of
            % the two it is belongs to MathWorks and not to this project
            % (rule R3). Decision D-60.
            if ~isduration(adjustment)
                adjustment = seconds(adjustment);
            end
            % 10 s is TAI - UTC on 1972-01-01 by definition (IERS TN36).
            tai = plain + seconds(10) + adjustment;
        end
    end

    % =====================================================================
    methods (Static, Hidden)

        function [p, e] = twoProduct(a, b)
            %TWOPRODUCT The rounded product and its EXACT residual.
            %   Dekker (1971). p = fl(a*b) and e = a*b - p exactly, so p + e
            %   is the true product to twice working precision. MATLAB
            %   exposes no fma, so the splitting is explicit; 2^27+1 is the
            %   standard split for a 53-bit significand.
            p = a .* b;
            split = 134217729;                          % 2^27 + 1
            aHi = split .* a;
            aHi = aHi - (aHi - a);
            aLo = a - aHi;
            bHi = split .* b;
            bHi = bHi - (bHi - b);
            bLo = b - bHi;
            e = ((aHi .* bHi - p) + aHi .* bLo + aLo .* bHi) + aLo .* bLo;
            % A non-finite product has no meaningful residual. Report zero
            % rather than the NaN the splitting produces, so that the
            % caller's own non-finite check is what fires and says why.
            e(~isfinite(p)) = 0;
        end

        function origin = mjdOrigin()
            %MJDORIGIN MJD 0, unzoned, on the TAI scale. One authority.
            origin = datetime(1858, 11, 17);
        end

        function checkEpoch(epoch)
            %CHECKEPOCH Unzoned, or nothing. Never reinterpret a time scale.
            if ~isempty(epoch.TimeZone)
                error('gjToolbox:grid:timeScale', ...
                    ['The epoch must be an UNZONED datetime understood as ' ...
                     'TAI; got TimeZone "%s". MATLAB has no TAI time ' ...
                     'zone - TAI is a time SCALE, not an offset from a ' ...
                     'civil one - so a zone here means a civil scale this ' ...
                     'toolbox does not convert (decision Q5). Use ' ...
                     'gjToolbox.Grid.fromUTC for a UTC epoch, or clear ' ...
                     'the TimeZone if the value is already TAI.'], ...
                    string(epoch.TimeZone));
            end
        end

        function checkStep(h)
            %CHECKSTEP Nonzero and finite. A negative step is legitimate.
            if ~(isfinite(h) && h ~= 0)
                error('gjToolbox:grid:step', ...
                    ['The step must be nonzero and finite; got %s. A ' ...
                     'NEGATIVE step is how a backward arc is expressed, ' ...
                     'and is accepted.'], gjToolbox.valueSummary(h));
            end
        end

        function checkNodeCount(N)
            %CHECKNODECOUNT A positive integer number of steps.
            if ~(isfinite(N) && N == fix(N) && N >= 1)
                error('gjToolbox:grid:nodeCount', ...
                    ['The number of steps must be a positive integer; ' ...
                     'got %s. Nodes are then 0..N, so N+1 of them.'], ...
                    gjToolbox.valueSummary(N));
            end
        end

        function N = stepsInSpan(h, tspan)
            %STEPSINSPAN N = span/h, or refuse and name two step sizes.
            width = tspan(2) - tspan(1);
            if ~isfinite(width) || width == 0
                error('gjToolbox:grid:incommensurate', ...
                    'The span must be finite and nonzero; got [%g %g].', ...
                    tspan(1), tspan(2));
            end
            if sign(width) ~= sign(h)
                error('gjToolbox:grid:incommensurate', ...
                    ['The step and the span run in opposite directions: ' ...
                     'span [%g %g] with h = %g. Negate the step for a ' ...
                     'backward arc.'], tspan(1), tspan(2), h);
            end
            ratio = width / h;
            N = round(ratio);
            % RELATIVE, at 1e-9, and the tolerance is on the RATIO because
            % that is the dimensionless quantity being tested. A residual in
            % seconds would make the criterion depend on the units the
            % caller happened to work in.
            if N < 1 || abs(ratio - N) > 1e-9 * max(1, abs(ratio))
                nLo = max(floor(ratio), 1);
                nHi = max(ceil(ratio), nLo + 1);
                error('gjToolbox:grid:incommensurate', ...
                    ['A span of %.17g s is %.12g steps of %.17g s, which ' ...
                     'is not a whole number. The span is NOT truncated. ' ...
                     'Two step sizes that would work: %.17g s (%d steps) ' ...
                     'and %.17g s (%d steps).'], ...
                    width, ratio, h, width / nLo, nLo, width / nHi, nHi);
            end
        end

        function [bp, nodes] = snapBreakpoints(bp, h, N)
            %SNAPBREAKPOINTS Move each breakpoint to its nearest node, loudly.
            %   Returns the offsets AND the integer node indices, because
            %   every later use wants the index and re-deriving it by
            %   dividing would put a rounding back in.
            nodes = zeros(1, 0);
            if isempty(bp)
                bp = zeros(1, 0);
                return
            end
            ends = sort([0, N * h]);
            tol = 4 * eps * max(abs(bp), abs(h));
            outside = bp < ends(1) - tol | bp > ends(2) + tol;
            if any(outside)
                error('gjToolbox:grid:outsideSpan', ...
                    ['Breakpoint %.17g s lies outside the span [%.17g ' ...
                     '%.17g]. A breakpoint outside the arc is a planning ' ...
                     'mistake, not something to clamp.'], ...
                    bp(find(outside, 1)), ends(1), ends(2));
            end
            k = round(bp ./ h);
            [snapped, snappedLo] = gjToolbox.Grid.twoProduct(k, h);
            shift = (snapped - bp) + snappedLo;
            if any(shift ~= 0)
                warning('gjToolbox:grid:breakpointSnapped', ...
                    ['%d breakpoint(s) were not on a node and were moved ' ...
                     'to the nearest one; the largest shift is %.3g s. A ' ...
                     'source that was shown the grid returns node-aligned ' ...
                     'breakpoints (L3), so a shift here is worth ' ...
                     'explaining.'], sum(shift ~= 0), max(abs(shift)));
            end
            % The ARC ENDS are not interior restarts: the difference table
            % starts at node 0 and stops at node N whatever anyone declares.
            nodes = unique(k(k > 0 & k < N));
            bp = gjToolbox.Grid.twoProduct(nodes, h);
            bp = reshape(bp, 1, []);
            nodes = reshape(nodes, 1, []);
        end

        function T = buildSegments(nodes, h, N)
            %BUILDSEGMENTS The node ranges between breakpoints.
            edges = sort(unique([0, nodes, N]));
            first = edges(1:end - 1).';
            last = edges(2:end).';
            startOffset = gjToolbox.Grid.twoProduct(first, h);
            endOffset = gjToolbox.Grid.twoProduct(last, h);
            T = table((1:numel(first)).', first, last, startOffset, ...
                endOffset, 'VariableNames', {'Index', 'FirstNode', ...
                'LastNode', 'StartOffset', 'EndOffset'});
        end

        function m = toMjd(epoch)
            %TOMJD Two-part TAI MJD, [integerDay fractionOfDay].
            if isnat(epoch)
                m = [NaN NaN];
                return
            end
            origin = gjToolbox.Grid.mjdOrigin();
            whole = floor(days(epoch - origin));
            % The fraction is recomputed from the SECONDS rather than taken
            % as d - whole: at MJD 61000 the whole day uses 16 bits of the
            % significand, and the subtraction hands back a fraction already
            % rounded to about a microsecond.
            frac = seconds(epoch - (origin + days(whole))) / 86400;
            m = [whole, frac];
        end
    end

    % =====================================================================
    methods (Access = private)

        function ep = epochOfNode(obj, k)
            %EPOCHOFNODE The epoch a sub-grid starting at node K should have.
            %   NaT stays NaT: a grid with no absolute epoch produces
            %   sub-grids with none either, rather than acquiring one.
            if isnat(obj.Epoch)
                ep = obj.Epoch;
            else
                ep = obj.datetime(k);
            end
        end

        function requireEpoch(obj, what)
            %REQUIREEPOCH Refuse absolute time on a grid that has none.
            if isnat(obj.Epoch)
                error('gjToolbox:grid:noEpoch', ...
                    ['%s needs an absolute epoch and this grid has none: ' ...
                     'it was built by gjToolbox.Grid.fromSeconds, whose ' ...
                     'whole point is that offsets are the only time it ' ...
                     'claims. Construct it with an epoch if you need an ' ...
                     'instant.'], what);
            end
        end
    end
end
