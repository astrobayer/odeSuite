classdef Grid
%GRID Two-part time grid: a TAI epoch and an integer step index.
%   Design rule R3. Node k of the grid is the instant Epoch + k*Step, and
%   the two parts are never added in one double: the epoch is kept as a
%   calendar instant (integer MJD plus seconds of day), the node as an
%   integer index, and an offset is formed from the index alone. At a real
%   epoch (7.5e8 s past J2000) eps of one double is 1.2e-7 s - 0.9 mm along
%   track at 7.6 km/s - and v1.8 also scaled a tolerance by that magnitude
%   and snapped queries 75 ms away onto a node (375 m). Nothing here scales
%   by absolute time; every tolerance is in units of the step (decision Q5,
%   D-36).
%
%   TIME SCALE. The epoch is TAI, and only TAI. MATLAB has no TAI time zone,
%   so the epoch is an UNZONED datetime whose numerals are the TAI clock
%   reading (TAI has no leap seconds, so the unzoned proleptic Gregorian
%   calendar IS the TAI calendar). A datetime that carries a TimeZone is
%   refused: the grid never converts a time scale and never applies a leap
%   second. A caller holding UTC, GPS, TT or UT1 converts BEFORE building
%   the grid; gjToolbox.Grid.fromUTC is the one convenience that does the
%   UTC conversion, and it is the only place in the toolbox where a leap
%   second is applied.
%
%   ORIGIN (D-50). The node axis may start at an offset from the epoch:
%   node k is the instant Epoch + Origin + k*Step. The segment grids of one
%   arc then share ONE epoch and one offset axis, so a force model sees the
%   same t across a step change (gjToolbox.corePlan). Origin is one double
%   (an arc is at most days long; eps of 2.6e6 s is 6e-10 s) and the
%   product k*Step stays two-part; the sum is compensated once.
%
%   SYNTAX
%     g = gjToolbox.Grid(epoch, h, N)
%     g = gjToolbox.Grid(epoch, h, Span = tEnd)
%     g = gjToolbox.Grid(..., Breakpoints = bp)
%     g = gjToolbox.Grid(..., Origin = t0)
%     g = gjToolbox.Grid.fromUTC(utc, h, N)
%     [t, e] = g.offset(k)
%     d  = g.datetime(k)
%     k  = g.indexOf(t)
%     s  = g.segment(i)
%     r  = g.reverse()
%     tf = g.span()
%     ok = g.contains(t)
%
%   PROPERTIES
%     Epoch        datetime [1 x 1]  Unzoned; the TAI instant of index 0.
%     TimeScale    string   [1 x 1]  "TAI", always.
%     EpochDay     double   [1 x 1]  Integer MJD (TAI) of the epoch day.
%     EpochSec     double   [1 x 1]  Seconds into that day, 0 <= s < 86400.
%     EpochMjd     double   [1 x 1]  EpochDay + EpochSec/86400, for interop
%                                    only (one double: 1e-6 s resolution).
%     Step         double   [1 x 1]  h, s. Negative for a backward arc.
%     N            double   [1 x 1]  Number of steps; nodes are 0..N.
%     Origin       double   [1 x 1]  Offset of node 0 from the epoch, s.
%                                    Default 0.
%     Breakpoints  double   [1 x B]  Offsets, s, at which the difference
%                                    table restarts; every one lies exactly
%                                    on a node strictly inside the span.
%     Segments     table    [S x 6]  One row per constant-h segment:
%                                    Segment, FirstNode, LastNode, Steps,
%                                    StartOffset, EndOffset. Derived from
%                                    Breakpoints; S = B + 1.
%
%   METHODS
%     Grid       Constructor. INPUTS epoch (unzoned datetime | double MJD |
%                double [mjdInt mjdFrac]), h double [1x1] nonzero finite
%                (gjToolbox.mustBeStepSize), N double [1x1] integer >= 1 or
%                [] with Span. OPTIONS Span double [1x1] length of the
%                axis, s (N = Span/h, which must be an integer to 1e-9
%                relative); Breakpoints double [1xB] offsets; Origin
%                double [1x1] offset of node 0, default 0.
%     fromUTC    (Static) Same signature with a UTC epoch: an unzoned
%                datetime (taken as UTC), or one in zone "UTC" or
%                "UTCLeapSeconds". Applies TAI - UTC from MATLAB's
%                leapseconds table.
%     offset     INPUT k double [any shape], integer or fractional index.
%                OUTPUTS t double, the offset in s rounded to double, and e
%                double, the exact residual: t + e == Origin + k*h in
%                exact arithmetic (Dekker two-product, TwoSum). Same shape
%                as k.
%     datetime   INPUT k as offset. OUTPUT datetime [same shape], unzoned
%                TAI, Epoch + t + e.
%     indexOf    INPUT t double [any shape], offsets in s. OUTPUT k double,
%                the index; an integer when t lies within the grid
%                tolerance of a node (see ALGORITHM), else fractional.
%     segment    INPUT i double [1x1] in 1..S. OUTPUT a Grid whose epoch is
%                the segment's first node (Origin 0) and whose N is its
%                step count, with no breakpoints.
%     reverse    OUTPUT the same nodes traversed backwards: epoch at node
%                N (Origin 0), Step = -h, breakpoints mirrored.
%     span       OUTPUT [Origin, Origin + N*h] as offsets, s.
%     contains   INPUT t double [any shape]. OUTPUT logical [same shape]:
%                t within the span, to the grid tolerance.
%
%   ERRORS
%     gjToolbox:grid:timeScale          The epoch datetime carries a
%                                       TimeZone. Convert to TAI first, or
%                                       use gjToolbox.Grid.fromUTC.
%     gjToolbox:grid:epochForm          The epoch is none of the documented
%                                       forms (or is NaT / not finite).
%     gjToolbox:grid:steps              N is not an integer >= 1, or N and
%                                       Span were both given or both
%                                       omitted.
%     gjToolbox:grid:incommensurate     Span/h is not an integer to 1e-9
%                                       relative. The message names the
%                                       two nearest step sizes that are.
%     gjToolbox:grid:breakpointOutside  A breakpoint lies outside the span.
%     gjToolbox:grid:segment            Segment index outside 1..S.
%     gjToolbox:grid:beforeLeapTable    fromUTC: the instant precedes
%                                       1972-01-01, before which TAI - UTC
%                                       is not an integer.
%   Warnings:
%     gjToolbox:grid:breakpointSnapped  A breakpoint was not on a node and
%                                       was moved to the nearest one; the
%                                       message gives the shift in seconds.
%
%   ALGORITHM
%     offset: t = fl(k*h); e from Dekker's two-product with the 2^27+1
%     splitting constant, so t + e is the exact product (Dekker 1971,
%     Numer. Math. 18, eq. 5.5; no fma in MATLAB); a nonzero Origin is
%     added with Knuth's TwoSum so t + e stays exact.
%     Grid tolerance: tol = 4*eps*|h|*max(1, N), i.e. eps-level in the
%     LARGEST OFFSET of the grid and independent of the epoch (R3). It is
%     the bound on |fl(k*h) - k*h| over the grid, so a node's own rounded
%     offset always maps back to its integer index.
%     Span: N = Span/h; accepted when |N - round(N)| <= 1e-9*max(1,|N|),
%     the rule the L2 prompt fixes; otherwise the two nearest admissible
%     steps Span/floor(N) and Span/ceil(N) are named.
%     Breakpoints: k = bp/h; snapped to round(k) when |bp - round(k)*h| >
%     tol, with a warning giving the shift; k = 0 and k = N are dropped;
%     duplicates merged; sorted.
%     fromUTC: the input in zone UTCLeapSeconds; elapsed = seconds since
%     1972-01-01T00:00:00 in that zone (which counts every inserted
%     second); TAI = 1972-01-01T00:00:10 + elapsed (IERS Bulletin C
%     convention: TAI - UTC = 10 s at 1972-01-01, +1 per leap second).
%
%   EXAMPLE
%     g = gjToolbox.Grid(datetime(2026, 3, 1), 5, Span = 86400);   % TAI
%     [t, e] = g.offset(17280);            % 86400, 0
%     g.datetime(720)                      % 2026-03-01 01:00:00 TAI
%     g2 = gjToolbox.Grid.fromUTC(datetime(2026, 3, 1), 5, 17280);
%     seconds(g2.Epoch - g.Epoch)          % 37: TAI - UTC in 2026
%
%   REFERENCES
%     Dekker, T. J. (1971). A floating-point technique for extending the
%     available precision. Numer. Math. 18, 224-242.
%     IERS Conventions (2010), Technical Note 36, chapter 5 (time scales).
%
%   See also GJTOOLBOX.MUSTBESTEPSIZE, GJTOOLBOX.PROPAGATE.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-09-14 07:40 UTC by Claude Fable 5.1 (Anthropic).

    properties (SetAccess = immutable)
        Epoch       datetime = NaT
        TimeScale   (1, 1) string = "TAI"
        EpochDay    (1, 1) double = 0
        EpochSec    (1, 1) double = 0
        EpochMjd    (1, 1) double = 0
        Step        (1, 1) double = 1
        N           (1, 1) double = 1
        Origin      (1, 1) double = 0
        Breakpoints (1, :) double = zeros(1, 0)
        Segments    table = table()
    end

    methods
        function obj = Grid(epoch, h, N, options)
            %GRID Construct a two-part time grid.
            arguments
                epoch
                h (1, 1) double {gjToolbox.mustBeStepSize}
                N double = []
                % An empty default, not NaN: a validator also checks the
                % default, and mustBeFinite rejects NaN (measured R2026a).
                options.Span double {mustBeFinite} = []
                options.Breakpoints (1, :) double {mustBeFinite} = zeros(1, 0)
                options.Origin (1, 1) double {mustBeFinite} = 0
            end
            [obj.EpochDay, obj.EpochSec] = iParseEpoch(epoch);
            obj.Epoch    = iToDatetime(obj.EpochDay, obj.EpochSec);
            obj.EpochMjd = obj.EpochDay + obj.EpochSec / 86400;
            obj.Step     = h;
            obj.Origin   = options.Origin;

            haveN = ~isempty(N);
            haveSpan = ~isempty(options.Span);
            if haveSpan && ~isscalar(options.Span)
                error('gjToolbox:grid:steps', 'Span must be a scalar offset in s.');
            end
            if haveN == haveSpan
                error('gjToolbox:grid:steps', ...
                    'Give exactly one of N (positional) and Span (option).');
            end
            if haveSpan
                N = iStepsFromSpan(options.Span, h);
            end
            if ~isscalar(N) || ~isfinite(N) || N < 1 || N ~= fix(N)
                error('gjToolbox:grid:steps', ...
                    'N must be an integer >= 1; got %s.', ...
                    gjToolbox.valueSummary(N));
            end
            obj.N = N;

            o = obj.Origin;
            obj.Breakpoints = iSnapBreakpoints(options.Breakpoints - o, h, N) + o;
            obj.Segments    = iSegments(obj.Breakpoints - o, h, N, o);
        end

        function [t, e] = offset(obj, k)
            %OFFSET Exact two-part offset Origin + k*h of index k, in seconds.
            arguments
                obj
                k double {mustBeFinite}
            end
            [t, e] = iTwoProduct(k, obj.Step);
            if obj.Origin ~= 0
                % TwoSum (Knuth): s + err == Origin + t exactly
                s = obj.Origin + t;
                z = s - obj.Origin;
                e = e + ((obj.Origin - (s - z)) + (t - z));
                t = s;
            end
        end

        function d = datetime(obj, k)
            %DATETIME The TAI instant of index k, unzoned.
            [t, e] = obj.offset(k);
            d = obj.Epoch + seconds(t) + seconds(e);
        end

        function k = indexOf(obj, t)
            %INDEXOF The (possibly fractional) index of an offset.
            arguments
                obj
                t double {mustBeFinite}
            end
            t   = t - obj.Origin;
            k   = t / obj.Step;
            kr  = round(k);
            tr  = iTwoProduct(kr, obj.Step);
            hit = abs(t - tr) <= iTolerance(obj.Step, obj.N);
            k(hit) = kr(hit);
        end

        function s = segment(obj, i)
            %SEGMENT The grid restricted to segment i.
            arguments
                obj
                i (1, 1) double
            end
            S = height(obj.Segments);
            if ~isfinite(i) || i < 1 || i > S || i ~= fix(i)
                error('gjToolbox:grid:segment', ...
                    'Segment index must be an integer in 1..%d; got %s.', ...
                    S, gjToolbox.valueSummary(i));
            end
            k0 = obj.Segments.FirstNode(i);
            [day, sec] = iShiftEpoch(obj.EpochDay, obj.EpochSec + obj.Origin, k0, ...
                obj.Step);
            % Through the datetime form, not [day, sec/86400]: a fraction
            % of a day in one double would round the seconds by ~1e-11 s.
            s = gjToolbox.Grid(iToDatetime(day, sec), obj.Step, ...
                obj.Segments.Steps(i));
        end

        function r = reverse(obj)
            %REVERSE The same nodes traversed backwards.
            [day, sec] = iShiftEpoch(obj.EpochDay, obj.EpochSec + obj.Origin, obj.N, ...
                obj.Step);
            bp = (obj.N - (obj.Breakpoints - obj.Origin) / obj.Step) * (-obj.Step);
            r = gjToolbox.Grid(iToDatetime(day, sec), -obj.Step, obj.N, ...
                Breakpoints = sort(bp));
        end

        function tf = span(obj)
            %SPAN [Origin, Origin + N*h] as offsets in seconds.
            tf = [obj.Origin, obj.Origin + iTwoProduct(obj.N, obj.Step)];
        end

        function ok = contains(obj, t)
            %CONTAINS True where t lies within the span, to the grid tolerance.
            arguments
                obj
                t double
            end
            tf  = obj.span();
            tol = iTolerance(obj.Step, obj.N);
            ok  = t >= min(tf) - tol & t <= max(tf) + tol;
        end
    end

    methods (Static)
        function g = fromUTC(utc, h, N, options)
            %FROMUTC A grid from a UTC epoch: the only leap-second site.
            arguments
                utc (1, 1) datetime
                h (1, 1) double
                N double = []
                options.Span double = []
                options.Breakpoints (1, :) double = zeros(1, 0)
            end
            [day, sec] = iUtcToTai(utc);
            args = {};
            if ~isempty(options.Span)
                args = [args, {'Span', options.Span}];
            end
            if ~isempty(options.Breakpoints)
                args = [args, {'Breakpoints', options.Breakpoints}];
            end
            g = gjToolbox.Grid(iToDatetime(day, sec), h, N, args{:});
        end
    end
end

% =========================================================================
function [day, sec] = iParseEpoch(epoch)
%IPARSEEPOCH Integer MJD and seconds of day from any documented form.
if isa(epoch, 'datetime')
    if ~isscalar(epoch) || isnat(epoch)
        error('gjToolbox:grid:epochForm', ...
            'The epoch datetime must be a scalar and not NaT.');
    end
    if ~isempty(epoch.TimeZone)
        error('gjToolbox:grid:timeScale', ...
            ['The epoch datetime carries TimeZone "%s"; the grid is TAI ' ...
             'and takes an UNZONED datetime read as TAI. Convert first, ' ...
             'or use gjToolbox.Grid.fromUTC for a UTC epoch.'], ...
            epoch.TimeZone);
    end
    % Whole days from MJD zero, then the remainder in seconds. datetime
    % arithmetic carries more than double precision internally, so the
    % remainder is exact to well below a nanosecond.
    mjd0 = datetime(1858, 11, 17);
    day  = floor(days(epoch - mjd0));
    sec  = seconds(epoch - (mjd0 + days(day)));
elseif isnumeric(epoch) && isscalar(epoch)
    if ~isfinite(epoch)
        error('gjToolbox:grid:epochForm', 'The MJD epoch must be finite.');
    end
    day = floor(epoch);
    sec = (epoch - day) * 86400;
elseif isnumeric(epoch) && isequal(size(epoch), [1 2])
    if ~all(isfinite(epoch)) || epoch(1) ~= fix(epoch(1))
        error('gjToolbox:grid:epochForm', ...
            'A two-part epoch is [integer MJD, fraction of day].');
    end
    day = epoch(1);
    sec = epoch(2) * 86400;
else
    error('gjToolbox:grid:epochForm', ...
        ['The epoch must be an unzoned datetime (TAI), a scalar MJD, or ' ...
         '[mjdInt mjdFrac]; got %s.'], gjToolbox.valueSummary(epoch));
end
[day, sec] = iNormalise(day, sec);
end

% -------------------------------------------------------------------------
function [day, sec] = iNormalise(day, sec)
%INORMALISE Carry seconds into days so that 0 <= sec < 86400.
carry = floor(sec / 86400);
day = day + carry;
sec = sec - carry * 86400;
end

% -------------------------------------------------------------------------
function d = iToDatetime(day, sec)
%ITODATETIME Unzoned datetime (TAI clock) of an integer MJD plus seconds.
d = datetime(1858, 11, 17) + days(day) + seconds(sec);
d.Format = 'uuuu-MM-dd HH:mm:ss.SSSSSSSSS';
end

% -------------------------------------------------------------------------
function [day, sec] = iShiftEpoch(day, sec, k, h)
%ISHIFTEPOCH The epoch moved to node k, in two parts.
[t, e] = iTwoProduct(k, h);
[day, sec] = iNormalise(day, sec + t + e);
end

% -------------------------------------------------------------------------
function [t, e] = iTwoProduct(a, b)
%ITWOPRODUCT Dekker's exact product: t = fl(a*b), t + e = a*b exactly.
t = a .* b;
% 2^27 + 1: the splitting constant for a 53-bit mantissa (Dekker 1971).
c  = 134217729;
ga = c .* a; ah = ga - (ga - a); al = a - ah;
gb = c .* b; bh = gb - (gb - b); bl = b - bh;
e  = ((ah .* bh - t) + ah .* bl + al .* bh) + al .* bl;
end

% -------------------------------------------------------------------------
function tol = iTolerance(h, N)
%ITOLERANCE The grid tolerance: eps-level in the largest offset (R3).
tol = 4 * eps * abs(h) * max(1, N);
end

% -------------------------------------------------------------------------
function N = iStepsFromSpan(span, h)
%ISTEPSFROMSPAN N = span/h, or an error naming two admissible steps.
q = span / h;
if q < 1 - 1e-9
    error('gjToolbox:grid:steps', ...
        'Span %g s and step %g s give fewer than one step.', span, h);
end
% 1e-9 relative: the tolerance the L2 prompt fixes for "commensurate".
if abs(q - round(q)) > 1e-9 * max(1, abs(q))
    lo = span / floor(q);
    hi = span / ceil(q);
    error('gjToolbox:grid:incommensurate', ...
        ['Span %.17g s is not an integer number of steps of %.17g s ' ...
         '(%.17g steps). The two nearest step sizes that fit are %.17g s ' ...
         '(%d steps) and %.17g s (%d steps).'], ...
        span, h, q, lo, floor(q), hi, ceil(q));
end
N = round(q);
end

% -------------------------------------------------------------------------
function bp = iSnapBreakpoints(bp, h, N)
%ISNAPBREAKPOINTS Node-align, warn on a shift, drop the ends, sort, dedupe.
if isempty(bp)
    bp = zeros(1, 0);
    return
end
tol = iTolerance(h, N);
k = bp / h;
if any(k < -1e-9 | k > N + 1e-9)
    error('gjToolbox:grid:breakpointOutside', ...
        'Every breakpoint must lie within the span [0, %g] s; got %s.', ...
        N * h, gjToolbox.valueSummary(bp));
end
kr = round(k);
tr = iTwoProduct(kr, h);
shift = tr - bp;
moved = abs(shift) > tol;
if any(moved)
    warning('gjToolbox:grid:breakpointSnapped', ...
        ['%d breakpoint(s) were not on a node and were moved to the ' ...
         'nearest one; largest shift %.6g s.'], nnz(moved), max(abs(shift)));
end
kr = unique(kr(kr > 0 & kr < N));
bp = iTwoProduct(kr(:).', h);
end

% -------------------------------------------------------------------------
function T = iSegments(bp, h, N, origin)
%ISEGMENTS One row per constant-step segment between the breakpoints.
edges = [0, bp / h, N];
edges = round(edges);
S = numel(edges) - 1;
first = edges(1:S).';
last  = edges(2:S + 1).';
T = table((1:S).', first, last, last - first, ...
    origin + iTwoProduct(first, h), origin + iTwoProduct(last, h), 'VariableNames', ...
    {'Segment', 'FirstNode', 'LastNode', 'Steps', 'StartOffset', 'EndOffset'});
end

% -------------------------------------------------------------------------
function [day, sec] = iUtcToTai(utc)
%IUTCTOTAI TAI two-part epoch from a UTC datetime, via leapseconds.
if isempty(utc.TimeZone)
    utc.TimeZone = 'UTC';
end
% The only formats the UTCLeapSeconds zone accepts (measured R2026a).
fmt = 'uuuu-MM-dd''T''HH:mm:ss.SSSSSSSSS''Z''';
u = datetime(utc, 'TimeZone', 'UTCLeapSeconds', 'Format', fmt);
origin = datetime(1972, 1, 1, 'TimeZone', 'UTCLeapSeconds', 'Format', fmt);
if u < origin
    error('gjToolbox:grid:beforeLeapTable', ...
        ['%s precedes 1972-01-01, before which TAI - UTC is not an ' ...
         'integer; give the epoch in TAI.'], string(u));
end
elapsed = seconds(u - origin);               % counts inserted seconds
% 1972-01-01T00:00:00 UTC == 1972-01-01T00:00:10 TAI (Bulletin C).
[day, sec] = iParseEpoch(datetime(1972, 1, 1, 0, 0, 10) + seconds(elapsed));
end
