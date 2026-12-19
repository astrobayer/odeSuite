classdef Grid
%GRID Two-part time grid: an epoch, a step, an integer node index.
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
%   ONE TIME AXIS, AND NODE 0 SITS ON IT AT Origin (decision D-159). Every
%   time this class takes or returns is seconds from Epoch - the axis a
%   caller writes tspan on - and node k is at Origin + k*Step. fromSpan keeps
%   the caller's epoch and sets Origin = tspan(1), so the grid, the
%   force-model contract and the next arc all measure from the same epoch.
%
%   ONE GRID IS ONE STEP SIZE, AND A RUN IS ONE STEP SIZE: gjToolbox.Options
%   accepts Step only as a single number (decision D-175). The Segments
%   table here partitions the node range at the BREAKPOINTS - the places the
%   difference table must restart - which is a different question from the
%   step size and the only one a fixed-step kernel has to answer.
%
%   SYNTAX
%     g = gjToolbox.Grid(epoch, h, N)
%     g = gjToolbox.Grid(epoch, h, N, Breakpoints = bp)
%     g = gjToolbox.Grid(epoch, h, N, Origin = t0)
%     g = gjToolbox.Grid.fromMjd(mjd, h, N)
%     g = gjToolbox.Grid.fromUTC(utc, h, N)
%     g = gjToolbox.Grid.fromSeconds(h, N)
%     g = gjToolbox.Grid.fromSpan(epoch, h, tspan)
%     tai = gjToolbox.Grid.utcToTai(utc)
%     t = g.offset(k)
%     [t, tLo] = g.offset(k)
%     k = g.indexOf(t)
%     k = g.indexOf(t, tLo)
%     dt = g.datetime(k)
%     sub = g.segment(i)
%     g2 = g.reverse()
%     tf = g.span()
%     tf = g.contains(t)
%
%   PROPERTIES
%     Epoch        datetime [1 x 1]  The instant the axis counts from, which
%                                    is node 0 only when Origin is 0.
%                                    UNZONED and on the scale named by
%                                    TimeScale. NaT for a grid with no
%                                    absolute epoch: one built by
%                                    fromSeconds, or by fromSpan for a run
%                                    whose opts.Epoch is NaT (the default).
%     TimeScale    string   [1 x 1]  Always "TAI". Constant, and present so
%                                    that an epoch handed to another
%                                    function carries its scale with it
%                                    instead of relying on a convention.
%     EpochMjd     double   [1 x 2]  The same instant as a two-part MJD,
%                                    [integerDay, fractionOfDay], for
%                                    interop. [NaN NaN] when Epoch is NaT.
%     Origin       double   [1 x 1]  The time of node 0 on the axis, s from
%                                    Epoch. tspan(1) for a grid built by
%                                    fromSpan; 0 by default.
%     Step         double   [1 x 1]  h, seconds. May be negative: a backward
%                                    arc is a grid with a negative step, not
%                                    a reversed index.
%     N            double   [1 x 1]  Number of steps. Nodes are 0..N.
%     Breakpoints  double   [1 x B]  Times on the axis, s, where the
%                                    difference table must restart. Always
%                                    exactly on nodes.
%     Segments     table    [S x 5]  One row per unbroken node range.
%                                    Variables Index, FirstNode, LastNode,
%                                    StartOffset, EndOffset - the last two
%                                    times on the axis.
%
%   METHODS
%     Grid         Constructor. INPUTS epoch datetime [1x1], UNZONED and read
%                  as TAI (NaT for no absolute epoch), h double [1x1]
%                  nonzero finite, s, N double [1x1] positive integer,
%                  Breakpoints double [1xB] times on the axis in s
%                  (optional, default []), Origin double [1x1] the time of
%                  node 0 in s (optional, default 0). OUTPUT g
%                  gjToolbox.Grid [1x1].
%     offset       Exact node time on the axis. INPUT k double [1xK] integer
%                  or fractional index. OUTPUTS t double [1xK] Origin + k*h,
%                  s from Epoch; tLo double [1xK] its residual, so t + tLo
%                  is the node time to twice working precision.
%     datetime     Absolute node time. INPUT k double [1xK]. OUTPUT dt
%                  datetime [1xK], unzoned, on the TAI scale.
%     indexOf      Index of a time on the axis. INPUTS t double [1xK] s from
%                  Epoch; tLo double [1xK] its residual (optional, default
%                  0). OUTPUT k double [1xK], fractional in general.
%     segment      Restrict to one segment, on the same axis. INPUT i double
%                  [1x1] row of Segments. OUTPUT sub gjToolbox.Grid [1x1]
%                  with the same Epoch and its Origin at the segment's first
%                  node.
%     reverse      Traverse backwards. INPUTS none. OUTPUT g2
%                  gjToolbox.Grid [1x1] with the same Epoch, the far end as
%                  its Origin and the step negated.
%     span         The covered interval. INPUTS none. OUTPUT tf double
%                  [1x2], [offset(0) offset(N)].
%     contains     Is a time on the axis inside the span. INPUT t double
%                  [1xK]. OUTPUT tf logical [1xK].
%     fromMjd      (Static) Build from a TAI MJD. INPUTS mjd double [1x1] or
%                  [1x2] two-part, h, N, Breakpoints. OUTPUT g.
%     fromUTC      (Static) Build from a UTC datetime, applying the leap
%                  seconds. INPUTS utc datetime [1x1] TimeZone "UTC", h, N,
%                  Breakpoints. OUTPUT g.
%     fromSeconds  (Static) Build with NO absolute epoch (Epoch NaT).
%                  INPUTS h, N, Breakpoints, Origin. OUTPUT g.
%     fromSpan     (Static) Derive N from a requested interval. INPUTS epoch
%                  datetime [1x1] unzoned TAI or NaT, h double [1x1],
%                  tspan double [1x2] times on the axis in s, Breakpoints.
%                  OUTPUT g with Epoch = epoch and Origin = tspan(1).
%                  Errors rather than truncating.
%     utcToTai     (Static) UTC to TAI with the leap-second table. INPUT utc
%                  datetime [1x1], TimeZone "UTC" or unzoned and read as
%                  UTC. OUTPUT tai datetime [1x1], unzoned; NaT for NaT.
%                  Exposed because a caller who needs the conversion for
%                  something else should not have to build a grid to get it.
%
%   ERRORS
%     gjToolbox:grid:timeScale       EPOCH carries a TimeZone - any zone,
%                                    since TAI is a scale and not a zone;
%                                    the message points at fromUTC. Also:
%                                    fromMjd was given neither one nor two
%                                    elements; utcToTai was given a zone
%                                    other than "UTC", or a UTC instant
%                                    before 1972-01-01, which no
%                                    leap-second table converts.
%     gjToolbox:grid:step            H is zero, NaN or Inf.
%     gjToolbox:grid:origin          Origin is NaN or Inf.
%     gjToolbox:grid:nodeCount       N is not a positive integer.
%     gjToolbox:grid:incommensurate  A requested span is not an integer
%                                    number of steps (the message gives the
%                                    two nearest step sizes that would
%                                    work), is zero or not finite, or runs
%                                    against the sign of the step.
%     gjToolbox:grid:noEpoch         datetime() was asked of a grid whose
%                                    Epoch is NaT. Reporting NaT would be
%                                    worse.
%     gjToolbox:grid:segment         The segment index is outside 1..S.
%     gjToolbox:grid:outsideSpan     A breakpoint lies outside the span
%                                    [offset(0), offset(N)], or is not
%                                    finite.
%     gjToolbox:grid:epoch           fromMjd was given a non-finite MJD, or
%                                    fromUTC a NaT. A grid with no absolute
%                                    epoch is built by fromSeconds.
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
%     THE ORIGIN IS ADDED THE SAME WAY. offset(k) is the two-product for
%     k*h followed by a TWO-SUM with Origin, so the high part is
%     fl(Origin + fl(k*h)) - exactly what a C kernel computes as t0 + node*h
%     with t0 = Origin - and the low part carries both residuals. The pair
%     is the node time to twice working precision; with Origin = 0 both
%     parts are the two-product's own, bit for bit. The mirror,
%     tools/python/gj_grid_mirror.offset, proves the claim in rationals. The
%     datetime Epoch still never meets k*h in a double: Origin is an offset
%     the caller chose, and one near zero keeps eps(t) small - at Origin =
%     1e6 s it is 1.2e-10 s, 0.9 um along-track at 7.6 km/s.
%
%     indexOf inverts it the same way: take Origin off with a two-sum, round
%     the quotient to k0, form the EXACT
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
%     epoch = datetime(2026, 3, 1);                 % unzoned, read as TAI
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
%   See also GJTOOLBOX.PROPAGATE, GJTOOLBOX.INTERNAL.COREPLAN, GJTOOLBOX.OPTIONS.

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
        Origin
        Step
        N
        Breakpoints
        Segments
    end

    methods
        function obj = Grid(epoch, h, N, varargin)
            %GRID Construct a grid from a TAI epoch, a step and a node count.
            arguments
                epoch (1, 1) datetime
                h (1, 1) double
                N (1, 1) double
            end
            arguments (Repeating)
                varargin
            end
            opt = gjToolbox.internal.optionsEntry("Grid", string.empty, varargin);
            gjToolbox.Grid.checkEpoch(epoch);
            gjToolbox.Grid.checkStep(h);
            gjToolbox.Grid.checkNodeCount(N);
            gjToolbox.Grid.checkOrigin(opt.Origin);

            obj.Epoch = epoch;
            obj.EpochMjd = gjToolbox.Grid.toMjd(epoch);
            obj.Origin = opt.Origin;
            obj.Step = h;
            obj.N = N;
            [obj.Breakpoints, nodes] = gjToolbox.Grid.snapBreakpoints( ...
                opt.Breakpoints, h, N, opt.Origin);
            obj.Segments = gjToolbox.Grid.buildSegments(nodes, h, N, ...
                opt.Origin);
        end

        function [t, tLo] = offset(obj, k)
            %OFFSET Exact time of node K on the axis: Origin + K*Step, in s.
            arguments
                obj (1, 1) gjToolbox.Grid
                k (1, :) double
            end
            [t, tLo] = gjToolbox.Grid.nodeTime(obj.Origin, k, obj.Step);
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
            %INDEXOF Index, possibly fractional, of a time on the axis, in s.
            arguments
                obj (1, 1) gjToolbox.Grid
                t (1, :) double
                tLo (1, :) double = 0
            end
            % THE ORIGIN COMES OFF FIRST, AND EXACTLY. A two-sum, so t -
            % Origin is carried as a pair and nothing is rounded before the
            % quotient; with Origin = 0 it is t itself and a zero residual,
            % and the arithmetic below is the arithmetic this method always
            % did (D-159).
            [d, dLo] = gjToolbox.Grid.twoSum(t, -obj.Origin);
            dLo = dLo + tLo;
            k0 = round(d ./ obj.Step);
            [p, pLo] = gjToolbox.Grid.twoProduct(k0, obj.Step);
            % The residual is formed EXACTLY: d - p is exact by Sterbenz's
            % lemma whenever the two are within a factor of two, which they
            % are because k0 is the rounded quotient.
            residual = (d - p) + (dLo - pLo);
            k = k0 + residual ./ obj.Step;
        end

        function sub = segment(obj, i)
            %SEGMENT The grid restricted to segment I, on the same axis.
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
            sub = gjToolbox.Grid(obj.Epoch, obj.Step, last - first, ...
                Origin = obj.offset(first));
        end

        function g2 = reverse(obj)
            %REVERSE The same nodes, traversed from the far end.
            %   Node k of the original is node N-k of the reverse, so the
            %   breakpoints are re-derived from INTEGER indices rather than
            %   by reflecting their offsets - reflecting would put a
            %   rounding into a quantity the whole class exists to keep
            %   exact. The epoch stays; the origin moves to the far end.
            arguments
                obj (1, 1) gjToolbox.Grid
            end
            kOld = round(obj.indexOf(obj.Breakpoints));
            origin = obj.offset(obj.N);
            bp = gjToolbox.Grid.nodeTime(origin, obj.N - kOld, -obj.Step);
            g2 = gjToolbox.Grid(obj.Epoch, -obj.Step, obj.N, ...
                Origin = origin, Breakpoints = sort(bp));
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

        function g = fromMjd(mjd, h, N, varargin)
            %FROMMJD Build from a TAI Modified Julian Date.
            arguments
                mjd (1, :) double
                h (1, 1) double
                N (1, 1) double
            end
            arguments (Repeating)
                varargin
            end
            opt = gjToolbox.internal.optionsEntry("Grid_fromMjd", ...
                string.empty, varargin);
            if ~ismember(numel(mjd), [1 2])
                error('gjToolbox:grid:timeScale', ...
                    ['MJD must be a scalar or the two-part pair ' ...
                     '[integerDay fractionOfDay]; got %d elements. The ' ...
                     'two-part form exists because a whole MJD near ' ...
                     '61000 spends 16 of its 53 bits on the day number.'], ...
                    numel(mjd));
            end
            % A GRID WITH NO INSTANT IS fromSeconds, and says so. A NaN MJD
            % built a grid whose epoch was NaT without being asked to
            % (decision D-285).
            if ~all(isfinite(mjd))
                error('gjToolbox:grid:epoch', ...
                    ['The MJD must be finite; got %s. A grid with no ' ...
                     'absolute epoch is gjToolbox.Grid.fromSeconds.'], ...
                    gjToolbox.valueSummary(mjd));
            end
            if isscalar(mjd)
                mjd = [floor(mjd), mjd - floor(mjd)];
            end
            epoch = gjToolbox.Grid.mjdOrigin() + days(mjd(1)) + ...
                seconds(mjd(2) * 86400);
            g = gjToolbox.Grid(epoch, h, N, Breakpoints = opt.Breakpoints);
        end

        function g = fromUTC(utc, h, N, varargin)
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
            end
            arguments (Repeating)
                varargin
            end
            opt = gjToolbox.internal.optionsEntry("Grid_fromUTC", ...
                string.empty, varargin);
            if isnat(utc)
                error('gjToolbox:grid:epoch', ...
                    ['The UTC epoch is NaT. A grid with no absolute epoch ' ...
                     'is gjToolbox.Grid.fromSeconds (decision D-285).']);
            end
            epoch = gjToolbox.Grid.utcToTai(utc);
            g = gjToolbox.Grid(epoch, h, N, Breakpoints = opt.Breakpoints);
        end

        function g = fromSeconds(h, N, varargin)
            %FROMSECONDS Build with NO absolute epoch: offsets only.
            %   Epoch is NaT and EpochMjd is NaN, and datetime() REFUSES
            %   rather than inventing an instant. A grid that reported a
            %   plausible absolute time it did not have would be worse than
            %   one that has none, because only the first needs you to know
            %   what to doubt. It still has an AXIS: Origin places node 0 on
            %   it, as for any other grid.
            arguments
                h (1, 1) double
                N (1, 1) double
            end
            arguments (Repeating)
                varargin
            end
            opt = gjToolbox.internal.optionsEntry("Grid_fromSeconds", ...
                string.empty, varargin);
            g = gjToolbox.Grid(NaT, h, N, Breakpoints = opt.Breakpoints, ...
                Origin = opt.Origin);
        end

        function g = fromSpan(epoch, h, tspan, varargin)
            %FROMSPAN Derive N from a requested interval, or REFUSE.
            %   A span that is not a whole number of steps is refused before
            %   anything is paid for, and the message names two step sizes
            %   that would work: truncating it would return a solution over
            %   an interval the caller did not ask for.
            %
            %   THE EPOCH IS THE CALLER'S AND THE SPAN'S START IS THE ORIGIN,
            %   so every time is measured from the epoch, as the force-model
            %   contract, the caller and the next arc measure it (D-159).
            arguments
                epoch (1, 1) datetime
                h (1, 1) double
                tspan (1, 2) double
            end
            arguments (Repeating)
                varargin
            end
            opt = gjToolbox.internal.optionsEntry("Grid_fromSpan", ...
                string.empty, varargin);
            gjToolbox.Grid.checkStep(h);
            N = gjToolbox.Grid.stepsInSpan(h, tspan);
            g = gjToolbox.Grid(epoch, h, N, Origin = tspan(1), ...
                Breakpoints = opt.Breakpoints);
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
            % A LEAP SECOND COUNTS FROM THE END OF ITS DAY. leapseconds()
            % dates each one by the day it is inserted at the END of
            % (23:59:60), so "Date <= epoch" gave the whole insertion day
            % the new offset: 37 s on 2016-12-31 where IERS says 36 s, a
            % one-second epoch error (decision D-260).
            past = ls.Date + days(1) <= plain;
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

        function [s, e] = twoSum(a, b)
            %TWOSUM The rounded sum and its EXACT residual, for any a and b.
            %   Knuth (1969). s = fl(a+b) and e = a+b - s exactly, with no
            %   ordering requirement on the magnitudes - which is why this
            %   and not Dekker's fast two-sum: the origin and k*h can be
            %   either way round.
            s = a + b;
            bb = s - a;
            e = (a - (s - bb)) + (b - bb);
            e(~isfinite(s)) = 0;
        end

        function [t, tLo] = nodeTime(origin, k, h)
            %NODETIME ORIGIN + K*H as a two-part pair. THE formula (D-159).
            %   The two-product first, then a two-sum with the origin. The
            %   high part is fl(origin + fl(k*h)), which is exactly what a C
            %   kernel evaluating t0 + node*h computes with t0 = origin, and
            %   the low part carries both residuals, so the pair represents
            %   the node time to twice working precision. With origin = 0
            %   both the high and the low part are the two-product's own,
            %   bit for bit. tools/python/gj_grid_mirror.offset is its mirror
            %   and proves the claim in rationals.
            [p, pLo] = gjToolbox.Grid.twoProduct(k, h);
            [t, sLo] = gjToolbox.Grid.twoSum(origin, p);
            tLo = sLo + pLo;
        end

        function checkOrigin(origin)
            %CHECKORIGIN A finite offset. Node 0 has to be somewhere.
            if ~isfinite(origin)
                error('gjToolbox:grid:origin', ...
                    ['Origin, the time of node 0 on the axis, must be ' ...
                     'finite; got %s.'], gjToolbox.valueSummary(origin));
            end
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
            % THE ROUNDOFF OF THE SPAN, IN STEPS, AND NOTHING MORE (decision
            % D-284). The tolerance is on the RATIO, the dimensionless
            % quantity being tested. It bounds the error a whole-step span
            % can carry, in steps: the two ends rounded to doubles,
            % eps/2*|tspan(i)| each, so eps*max|tspan|/|h| together; the
            % subtraction, eps/2*|width|/|h| <= eps*max|tspan|/|h|; h
            % rounded and the quotient rounded, eps/2*|ratio| each, so
            % eps*|width|/|h| <= 2*eps*max|tspan|/|h| together. That sums
            % to 4*eps*max|tspan|/|h|. The former 1e-9*max(1, |ratio|)
            % grew with N: at 30 days of 5 s steps it let a 2 ms misfit
            % through and truncated the span to the whole steps.
            tol = 4 * eps * max(abs(tspan)) / abs(h);
            if N < 1 || abs(ratio - N) > tol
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

        function [bp, nodes] = snapBreakpoints(bp, h, N, origin)
            %SNAPBREAKPOINTS Move each breakpoint to its nearest node, loudly.
            %   Returns the times on the axis AND the integer node indices,
            %   because every later use wants the index and re-deriving it
            %   by dividing would put a rounding back in.
            nodes = zeros(1, 0);
            if isempty(bp)
                bp = zeros(1, 0);
                return
            end
            ends = sort(gjToolbox.Grid.nodeTime(origin, [0, N], h));
            tol = 4 * eps * max(abs(bp), abs(h));
            % NOT FINITE IS OUTSIDE. NaN failed both comparisons and was
            % "snapped by NaN s" out of the list with a warning (D-285).
            outside = ~isfinite(bp) | bp < ends(1) - tol | bp > ends(2) + tol;
            if any(outside)
                error('gjToolbox:grid:outsideSpan', ...
                    ['Breakpoint %.17g s is not a time inside the span ' ...
                     '[%.17g %.17g]. A breakpoint outside the arc is a ' ...
                     'planning mistake, not something to clamp.'], ...
                    bp(find(outside, 1)), ends(1), ends(2));
            end
            [d, dLo] = gjToolbox.Grid.twoSum(bp, -origin);
            k = round((d + dLo) ./ h);
            [snapped, snappedLo] = gjToolbox.Grid.nodeTime(origin, k, h);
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
            bp = gjToolbox.Grid.nodeTime(origin, nodes, h);
            bp = reshape(bp, 1, []);
            nodes = reshape(nodes, 1, []);
        end

        function T = buildSegments(nodes, h, N, origin)
            %BUILDSEGMENTS The node ranges between breakpoints, on the axis.
            edges = sort(unique([0, nodes, N]));
            first = edges(1:end - 1).';
            last = edges(2:end).';
            startOffset = gjToolbox.Grid.nodeTime(origin, first.', h).';
            endOffset = gjToolbox.Grid.nodeTime(origin, last.', h).';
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

        function requireEpoch(obj, what)
            %REQUIREEPOCH Refuse absolute time on a grid that has none.
            if isnat(obj.Epoch)
                error('gjToolbox:grid:noEpoch', ...
                    ['%s needs an absolute epoch and this grid has none ' ...
                     '(its Epoch is NaT): offsets are the only time it ' ...
                     'claims. Set opts.Epoch for a run, or build the grid ' ...
                     'with an epoch, if you need an instant.'], what);
            end
        end
    end
end
