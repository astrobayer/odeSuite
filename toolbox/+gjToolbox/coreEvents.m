function [te, ye, ie, stop, evals] = coreEvents(eventFcn, state, C, grid, opt)
%COREEVENTS Locate events on the integrator's OWN interpolant.
%   MATLAB's ODE event convention, refined on the native polynomial so that
%   the located state is CONSISTENT: r and v come from the same
%   interpolating polynomial rather than from two independent fits, which is
%   what makes an event on a range-rate observable mean anything.
%
%   BRENT, NOT BISECTION. Bisection needs about fifty iterations to reach
%   machine precision on the fractional step; Brent's method needs about
%   eight, and each iteration costs one interpolant evaluation plus one
%   event-function call. Over a 30-day arc with a node crossing every orbit
%   that is the difference between four hundred event calls and seventy.
%
%   THE TOLERANCE IS ON SIGMA, NOT ON TIME. Sigma is the fractional step and
%   is dimensionless, so 4*eps means the same thing at every epoch and every
%   step size. Converging on absolute time instead is defect F-01: at a real
%   epoch, 7.5e8 s past J2000, eps(t) is 1.2e-7 s, so a tolerance expressed
%   in seconds silently becomes a tolerance of a millimetre of along-track
%   position - or, if it is set tighter than eps(t), never converges at all.
%
%   SYNTAX
%     [te, ye, ie, stop] = gjToolbox.coreEvents(eventFcn, state, C, grid)
%     [te, ye, ie, stop, evals] = gjToolbox.coreEvents(..., Tol = 4*eps)
%
%   INPUTS
%     eventFcn  function_handle  [value, isterminal, direction] =
%                                f(t, r, v), MATLAB's ODE convention. VALUE
%                                may be a vector: several events at once.
%     state     struct [1 x 1]   The kernel state AFTER the step that may
%                                contain the event. Its newest node is the
%                                right-hand bracket.
%     C         struct [1 x 1]   Coefficient tables.
%     grid      gjToolbox.Grid [1 x 1]  For the node-to-offset mapping.
%     Tol       double [1 x 1]   Convergence tolerance on sigma. Default
%                                4*eps.
%     MaxIter   double [1 x 1]   Iteration cap per event. Default 60.
%
%   OUTPUTS
%     te     double [1 x E]      Offsets of the located events, s.
%     ye     struct [1 x 1]      Fields .R and .V, each [n x m x E].
%     ie     double [1 x E]      Which component of VALUE crossed.
%     stop   logical [1 x 1]     A terminal event was located.
%     evals  double [1 x 1]      Event-function calls made.
%
%   ERRORS
%     gjToolbox:events:signature  EVENTFCN did not return three outputs, or
%                                 returned inconsistent sizes.
%
%   ALGORITHM
%     1. Evaluate the event function at both bracketing nodes and keep the
%        components whose sign changed in the direction asked for.
%     2. Refine each with Brent's method on sigma in [-1, 0], measured back
%        from the newest node.
%     3. Report the interpolated state at the located sigma.
%
%     DIRECTION IS APPLIED BEFORE REFINEMENT, not after. Filtering
%     afterwards would spend eight interpolant evaluations locating a
%     crossing that was then discarded, which on a node-crossing detector
%     over a long arc is half the work.
%
%   EXAMPLE
%     apogee = @(t, r, v) deal(dot(r, v), 0, -1);
%     [te, ye, ie] = gjToolbox.coreEvents(apogee, state, C, grid);
%
%   REFERENCES
%     Brent, R. P. (1973). Algorithms for Minimization without Derivatives,
%     chapter 4.
%     Shampine, L. F., Gladwell, I. and Thompson, S. (2003). Solving ODEs
%     with MATLAB, section 4.4, for the event convention.
%
%   See also GJTOOLBOX.COREINTERPOLANT, GJTOOLBOX.CORESTEP.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-10 17:20 UTC by Claude Opus 5 (Anthropic).

arguments
    eventFcn function_handle
    state (1, 1) struct
    C (1, 1) struct
    grid (1, 1) gjToolbox.Grid
    opt.Tol (1, 1) double {mustBePositive} = 4 * eps
    opt.MaxIter (1, 1) double {mustBePositive} = 60
end

evals = 0;
te = zeros(1, 0);
ie = zeros(1, 0);
ye = struct('R', [], 'V', []);
stop = false;

node = state.Node;
[valueRight, isterminal, direction] = iCall(eventFcn, grid.offset(node), ...
    state.R, state.V);
evals = evals + 1;

[Rleft, Vleft] = gjToolbox.coreInterpolant(state, C, -1);
valueLeft = iCall(eventFcn, grid.offset(node - 1), Rleft(:, :, 1), ...
    Vleft(:, :, 1));
evals = evals + 1;

if numel(valueLeft) ~= numel(valueRight)
    error('gjToolbox:events:signature', ...
        ['The event function returned %d values at one node and %d at ' ...
         'the next. The number of events may not depend on the state.'], ...
        numel(valueLeft), numel(valueRight));
end

crossing = iSelect(valueLeft, valueRight, direction);
if ~any(crossing)
    return
end

found = struct('sigma', {}, 'index', {});
for k = find(crossing(:).')
    [sigma, used] = iBrent(@(s) iScalarAt(eventFcn, state, C, grid, s, k), ...
        -1, 0, valueLeft(k), valueRight(k), opt.Tol, opt.MaxIter);
    evals = evals + used;
    found(end + 1) = struct('sigma', sigma, 'index', k);          %#ok<AGROW>
end

% Earliest first: a terminal event must truncate the others.
[~, orderIdx] = sort([found.sigma]);
found = found(orderIdx);

n = state.n;
mCols = state.m;
E = numel(found);
ye.R = zeros(n, mCols, E);
ye.V = zeros(n, mCols, E);
for e = 1:E
    [Re, Ve] = gjToolbox.coreInterpolant(state, C, found(e).sigma);
    ye.R(:, :, e) = Re(:, :, 1);
    ye.V(:, :, e) = Ve(:, :, 1);
    te(e) = grid.offset(node) + found(e).sigma * state.h;
    ie(e) = found(e).index;
    if isterminal(found(e).index)
        stop = true;
        te = te(1:e);
        ie = ie(1:e);
        ye.R = ye.R(:, :, 1:e);
        ye.V = ye.V(:, :, 1:e);
        return
    end
end
end

% =========================================================================
function [value, isterminal, direction] = iCall(fcn, t, R, V)
%ICALL The event function on the TRAJECTORY column, with its contract checked.
try
    [value, isterminal, direction] = fcn(t, R(:, 1), V(:, 1));
catch err
    error('gjToolbox:events:signature', ...
        ['The event function must have the signature [value, ' ...
         'isterminal, direction] = f(t, r, v); calling it raised: %s'], ...
        err.message);
end
value = value(:).';
isterminal = isterminal(:).';
direction = direction(:).';
if numel(isterminal) ~= numel(value) || numel(direction) ~= numel(value)
    error('gjToolbox:events:signature', ...
        ['value, isterminal and direction must have the same length; ' ...
         'got %d, %d and %d.'], numel(value), numel(isterminal), ...
        numel(direction));
end
end

% =========================================================================
function v = iScalarAt(fcn, state, C, grid, sigma, k)
%ISCALARAT Component K of the event function at fractional step SIGMA.
[R, V] = gjToolbox.coreInterpolant(state, C, sigma);
t = grid.offset(state.Node) + sigma * state.h;
value = iCall(fcn, t, R(:, :, 1), V(:, :, 1));
v = value(k);
end

% =========================================================================
function keep = iSelect(left, right, direction)
%ISELECT Sign changes, filtered by direction BEFORE any refinement.
rising = left < 0 & right >= 0;
falling = left > 0 & right <= 0;
keep = (direction == 0 & (rising | falling)) | ...
    (direction > 0 & rising) | (direction < 0 & falling);
end

% =========================================================================
function [x, used] = iBrent(f, a, b, fa, fb, tol, maxIter)
%IBRENT Brent's method on a bracketed root. About eight calls, not fifty.
used = 0;
c = a;
fc = fa;
d = b - a;
e = d;
for iter = 1:maxIter                                              %#ok<NASGU>
    if fb * fc > 0
        c = a;
        fc = fa;
        d = b - a;
        e = d;
    end
    if abs(fc) < abs(fb)
        a = b; b = c; c = a;
        fa = fb; fb = fc; fc = fa;
    end
    tol1 = 2 * eps * abs(b) + 0.5 * tol;
    xm = 0.5 * (c - b);
    if abs(xm) <= tol1 || fb == 0
        break
    end
    if abs(e) >= tol1 && abs(fa) > abs(fb)
        s = fb / fa;
        if a == c
            p = 2 * xm * s;
            q = 1 - s;
        else
            q = fa / fc;
            r = fb / fc;
            p = s * (2 * xm * q * (q - r) - (b - a) * (r - 1));
            q = (q - 1) * (r - 1) * (s - 1);
        end
        if p > 0
            q = -q;
        end
        p = abs(p);
        if 2 * p < min(3 * xm * q - abs(tol1 * q), abs(e * q))
            e = d;
            d = p / q;
        else
            d = xm;
            e = d;
        end
    else
        d = xm;
        e = d;
    end
    a = b;
    fa = fb;
    if abs(d) > tol1
        b = b + d;
    else
        b = b + sign(xm) * tol1;
    end
    fb = f(b);
    used = used + 1;
end
x = b;
end
