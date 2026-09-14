function [te, ye, ie, stop] = coreEvents(eventFcn, state, C, tPrev, tCurr, options)
%COREEVENTS Locate events within the last step on the native interpolant.
%   Detects sign changes of an event function between the two newest nodes
%   of a kernel state and refines each one on the fractional index sigma
%   with Brent's method, evaluating the trajectory through
%   gjToolbox.coreInterpolant so that the located r and v come from ONE
%   polynomial and are consistent (handover L4.6). The tolerance is on
%   sigma, never on absolute time (rule R3, defect F-01): |dsigma| < 4 eps.
%   Brent needs ~8 iterations where bisection needs ~50; each iteration is
%   one interpolant evaluation and one event-function call, counted as
%   phase "event" when a Budget is given.
%
%   SYNTAX
%     [te, ye, ie, stop] = gjToolbox.coreEvents(eventFcn, state, C, tPrev, tCurr)
%     [...] = gjToolbox.coreEvents(..., Budget = b, MaxIter = 100)
%
%   INPUTS
%     eventFcn  function_handle  [value, isterminal, direction] =
%                                eventFcn(t, r, v), MATLAB's ODE convention:
%                                value [E x 1] (or [1 x E]), isterminal and
%                                direction likewise; direction +1 locates
%                                rising crossings, -1 falling, 0 both. r and
%                                v are [n x 1], the trajectory column.
%     state     struct  [1 x 1]  A kernel state after a step (the newest
%                                node is node n, the step is [n-1, n]).
%     C         struct  [1 x 1]  gjToolbox.coeffTables(order).
%     tPrev     double  [1 x 1]  Offset of node n-1, s (what eventFcn sees).
%     tCurr     double  [1 x 1]  Offset of node n, s; tCurr - tPrev must
%                                equal state.h.
%
%   OPTIONS
%     Budget   gjToolbox.Budget [1 x 1]  Counts every eventFcn call as one
%                                        evaluation in phase "event".
%                                        Default []: not counted.
%     MaxIter  double  [1 x 1]           Brent iterations per event before
%                                        gjToolbox:events:noConvergence.
%                                        Default 100.
%
%   OUTPUTS
%     te    double  [1 x L]  Event times as offsets, tPrev + sigma h, in
%                            order of occurrence; events after the first
%                            terminal one are dropped.
%     ye    struct  [1 x 1]  .r, .v double [n x L] the interpolated state
%                            at each event; .sigma double [1 x L].
%     ie    double  [1 x L]  Index of the event function component.
%     stop  logical [1 x 1]  A terminal event was located: the driver
%                            halts and truncates the history at te(end).
%
%   ERRORS
%     gjToolbox:events:shape          eventFcn did not return three
%                                     conformable vectors.
%     gjToolbox:events:step           tCurr - tPrev is not state.h.
%     gjToolbox:events:noConvergence  Brent did not reach the tolerance in
%                                     MaxIter iterations (a non-continuous
%                                     event function).
%
%   ALGORITHM
%     Values at sigma = 0 and 1 from the interpolant; a crossing is g0 < 0
%     <= g1 (rising) or g0 > 0 >= g1 (falling) with direction honoured; an
%     exact zero at sigma = 0 belongs to the previous step and is not
%     reported. Brent (1973): inverse quadratic interpolation with secant
%     and bisection safeguards on [0, 1], stopping when the bracket is
%     below 4 eps or the value is exactly zero. Located events are sorted
%     by sigma and cut after the first terminal one.
%
%   EXAMPLE
%     ev = @(t, r, v) deal(dot(r, v), 0, 1);        % perigee: r.v rises through 0
%     [te, ye, ie, stop] = gjToolbox.coreEvents(ev, state, C, (n-1)*h, n*h);
%
%   REFERENCES
%     Brent, R. P. (1973). Algorithms for Minimization without Derivatives,
%     Prentice-Hall, chapter 4.
%
%   See also GJTOOLBOX.COREINTERPOLANT, GJTOOLBOX.CORESTEP.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-09-14 17:00 UTC by Claude Fable 5.1 (Anthropic).

arguments
    eventFcn (1, 1) function_handle
    state (1, 1) struct
    C (1, 1) struct
    tPrev (1, 1) double {mustBeFinite}
    tCurr (1, 1) double {mustBeFinite}
    options.Budget = []
    options.MaxIter (1, 1) double {mustBePositive, mustBeInteger} = 100
end

h = state.h;
if abs((tCurr - tPrev) - h) > 4 * eps * abs(h)
    error('gjToolbox:events:step', ...
        'tCurr - tPrev = %.17g s but the state''s step is %.17g s.', tCurr - tPrev, h);
end
budget = options.Budget;
iEvent = double(gjToolbox.Phase.Event);
n = state.n;

    function [g, term, dir] = evaluate(sigma)
        [R, V] = gjToolbox.coreInterpolant(state, C, sigma);
        [g, term, dir] = eventFcn(tPrev + sigma * h, R(1:n, 1), V(1:n, 1));
        if ~isempty(budget)
            budget.count(iEvent, 1);
        end
        g = g(:); term = term(:); dir = dir(:);
        if numel(term) ~= numel(g) || numel(dir) ~= numel(g)
            error('gjToolbox:events:shape', ...
                'eventFcn must return value, isterminal and direction of one length.');
        end
    end

[g0, ~, ~] = evaluate(0);
[g1, term, dir] = evaluate(1);
E = numel(g0);
rising  = g0 < 0 & g1 >= 0 & dir >= 0;
falling = g0 > 0 & g1 <= 0 & dir <= 0;
hit = find(rising | falling).';                       % a row: FOR iterates columns

sig = zeros(1, 0); idx = zeros(1, 0);
for i = hit
    f = @(s) iComponent(@evaluate, s, i);
    sig(end + 1) = iBrent(f, 0, 1, g0(i), g1(i), options.MaxIter);      %#ok<AGROW>
    idx(end + 1) = i;                                                    %#ok<AGROW>
end
[sig, order] = sort(sig);
idx = idx(order);
if any(term(idx))
    last = find(term(idx), 1);
    sig = sig(1:last); idx = idx(1:last);
    stop = true;
else
    stop = false;
end
L = numel(sig);
te = tPrev + sig * h;
ye = struct('r', zeros(n, L), 'v', zeros(n, L), 'sigma', sig);
if L > 0
    [R, V] = gjToolbox.coreInterpolant(state, C, sig);
    ye.r = reshape(R(1:n, 1, :), n, L);
    ye.v = reshape(V(1:n, 1, :), n, L);
end
ie = idx;
if E == 0
    te = zeros(1, 0); ie = zeros(1, 0);
end
end

% =========================================================================
function g = iComponent(evaluate, s, i)
%ICOMPONENT One component of the event function at sigma = s.
[g, ~, ~] = evaluate(s);
g = g(i);
end

% -------------------------------------------------------------------------
function b = iBrent(f, a, b, fa, fb, maxIter)
%IBRENT Brent's zero finder on [a, b] with fa, fb of opposite sign (or 0).
if fa == 0
    b = a; return
end
if fb == 0
    return
end
c = a; fc = fa; d = b - a; e = d;
for it = 1:maxIter
    if sign(fb) == sign(fc)
        c = a; fc = fa; d = b - a; e = d;
    end
    if abs(fc) < abs(fb)
        a = b; b = c; c = a;
        fa = fb; fb = fc; fc = fa;
    end
    % 4 eps on sigma (rule R3: never a tolerance in absolute time)
    tol = 2 * eps * abs(b) + 2 * eps;
    m = 0.5 * (c - b);
    if abs(m) <= tol || fb == 0
        return
    end
    if abs(e) >= tol && abs(fa) > abs(fb)
        s = fb / fa;
        if a == c
            p = 2 * m * s; q = 1 - s;                       % secant
        else
            q = fa / fc; r = fb / fc;                       % inverse quadratic
            p = s * (2 * m * q * (q - r) - (b - a) * (r - 1));
            q = (q - 1) * (r - 1) * (s - 1);
        end
        if p > 0
            q = -q;
        else
            p = -p;
        end
        if 2 * p < min(3 * m * q - abs(tol * q), abs(e * q))
            e = d; d = p / q;
        else
            d = m; e = m;
        end
    else
        d = m; e = m;
    end
    a = b; fa = fb;
    if abs(d) > tol
        b = b + d;
    else
        b = b + sign(m) * tol;
    end
    fb = f(b);
end
error('gjToolbox:events:noConvergence', ...
    'Event refinement did not converge in %d iterations (|bracket| = %.3g).', ...
    maxIter, abs(c - b));
end
