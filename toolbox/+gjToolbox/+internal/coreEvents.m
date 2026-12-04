function [te, ye, ie, stop, evals, scan] = coreEvents(eventFcn, state, C, grid, opt)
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
%   TWO FORMS, ONE REFINEMENT.
%     The STEP form looks inside the newest step of STATE, and nowhere else.
%     The SCAN form looks inside every step of a stretch of the arc - the
%     nodes a stepper call produced, or the nodes a startup or a restart
%     converged - and is what gjToolbox.propagate uses (decision D-153). It
%     evaluates the event function ONCE PER NODE, in order, carrying the last
%     value from one call to the next in SCAN, and refines exactly the steps
%     whose two values cross. The left bracket is therefore the stored node
%     the previous step closed on, not the interpolant's reconstruction of
%     it, so a crossing that lies within the interpolation error of a node
%     is examined once - never by both of its steps, and never by neither.
%
%   SYNTAX
%     [te, ye, ie, stop] = gjToolbox.internal.coreEvents(eventFcn, state, C, grid)
%     [te, ye, ie, stop, evals] = gjToolbox.internal.coreEvents(..., Tol = 4*eps)
%     [te, ye, ie, stop, evals, scan] = gjToolbox.internal.coreEvents(eventFcn, ...
%         state, C, grid, Span = span, Scan = scan)
%
%   INPUTS
%     eventFcn  function_handle  [value, isterminal, direction] =
%                                f(t, r, v): MATLAB's ODE event outputs,
%                                but called with t, an offset in s, and r
%                                and v, the TRAJECTORY column only, each
%                                double [n x 1] in m and m/s (not the
%                                n-by-m block, and not ode45's f(t, y)).
%                                VALUE may be a vector: several events at
%                                once. DIRECTION is taken in integration
%                                order, as ode45 takes it: see ALGORITHM.
%     state     struct [1 x 1]   STEP form: the kernel state AFTER the step
%                                that may contain the event; its newest node
%                                is the right-hand bracket. SCAN form: the
%                                state the nodes of SPAN are read against. A
%                                node AFTER state.Node was stepped from it,
%                                and the window that closed that node is
%                                this state's window with SPAN's
%                                accelerations pushed in. A node AT OR BEFORE
%                                state.Node lies inside this state's window,
%                                as a startup or restart stencil does.
%     C         struct [1 x 1]   Coefficient tables.
%     grid      gjToolbox.Grid [1 x 1]  For the node-to-offset mapping.
%     Tol       double [1 x 1]   Convergence tolerance on sigma. Default
%                                4*eps.
%     MaxIter   double [1 x 1]   Iteration cap per event. Default 60.
%                                At the cap the last Brent iterate is
%                                returned as the event, WITHOUT a warning
%                                or an error.
%     Span      struct [1 x 1]   Selects the SCAN form. Fields:
%                 .Nodes  double [1 x K]      absolute node indices,
%                                             consecutive
%                 .R .V   double [n x m x K]  the state at each node, in the
%                                             coordinates STATE carries
%                 .A      double [n x m x K]  the acceleration at each node;
%                                             read only for nodes after
%                                             state.Node
%                 The out struct of gjToolbox.internal.coreStep and
%                 gjToolbox.internal.coreStepNative is such a struct, and
%                 so is the Stencil of gjToolbox.internal.coreStartup's
%                 report (decision D-318).
%     Scan      struct [1 x 1]   The SCAN output of the previous call, or []
%                                for the first: then SPAN's first node only
%                                starts the sequence and no step closes on
%                                it.
%
%   OUTPUTS
%     te     double [1 x E]      Offsets of the located events, s, earliest
%                                first.
%     ye     struct [1 x 1]      Fields .R and .V, each [n x m x E].
%     ie     double [1 x E]      Which component of VALUE crossed.
%     stop   logical [1 x 1]     A terminal event was located. Nothing after
%                                it is reported, and no node after the one
%                                closing its step was evaluated.
%     evals  double [1 x 1]      Event-function calls made.
%     scan   struct [1 x 1]      The last node examined: .Node, .Time and
%                                .Value, the event values there. When STOP
%                                is true, .Node is the node that closes the
%                                terminal event's step (decision D-154).
%
%   ERRORS
%     gjToolbox:events:signature  EVENTFCN did not return three outputs, or
%                                 returned inconsistent sizes.
%     gjToolbox:events:span       SPAN does not continue SCAN at the next
%                                 node, its nodes are not consecutive, a
%                                 stepped node leaves a gap after
%                                 state.Node, a step reaches outside the
%                                 window, or an array does not have one page
%                                 per node. Every one of those is an interval
%                                 of the arc that would silently go
%                                 unexamined.
%
%   ALGORITHM
%     1. Evaluate the event function at both bracketing nodes and keep the
%        components whose sign changed in the direction asked for. In the
%        SCAN form the left value is the one the previous node returned.
%     2. Refine each with Brent's method on sigma in [-1, 0], measured back
%        from the node that closes the step, on the interpolant of the window
%        that closed it.
%     3. Report the interpolated state at the located sigma.
%
%     DIRECTION IS READ IN INTEGRATION ORDER, AS ODE45 READS IT (decision
%     D-307). +1 keeps a component that rises from the node the arc left
%     to the node it reached, -1 one that falls. On a forward arc that is
%     rising and falling in time; on a BACKWARD arc it is the reverse: +1
%     fires where the value DECREASES as time increases. MATLAB's ode45
%     does the same on a decreasing tspan, though its documentation says
%     only "increasing". Measured with x(t) = R cos(n t) on a circular
%     orbit over [0 5820] s (x falls through zero at 1457.13 s and rises at
%     4371.39 s): forward, +1 gives 4371.39 and -1 gives 1457.13; backward
%     over [5820 0], +1 gives 1457.13 and -1 gives 4371.39, for ode45 and
%     for both engines here alike. Events are reported in integration
%     order too, so a backward arc lists them latest time first.
%
%     DIRECTION IS APPLIED BEFORE REFINEMENT, not after. Filtering
%     afterwards would spend eight interpolant evaluations locating a
%     crossing that was then discarded, which on a node-crossing detector
%     over a long arc is half the work.
%
%     THE WINDOW OF A STEPPED NODE IS REBUILT BY INDEXING ALONE. Both
%     stepping kernels report, for every step, the acceleration they
%     committed to the ring, so the window oldest-first is the older columns
%     of STATE's window followed by the newest pages of SPAN.A, and the
%     interpolant reads exactly the numbers it would have read had it been
%     called after that step.
%
%   EXAMPLE
%     C = gjToolbox.coeffTables(8);
%     grid = gjToolbox.Grid.fromSeconds(60, 200);
%     dyn = gjToolbox.Dynamics(gjToolbox.referenceTwoBody());
%     dyn = dyn.prepare(struct());
%     [s0, rep] = gjToolbox.internal.coreStartup(dyn, grid, ...
%         [6878e3; 0; 0], [0; 8000; 0], C, Mode = "onesided");
%     % An eccentric orbit from perigee; r . v falls through zero at
%     % apogee (direction -1):
%     apogee = @(t, r, v) deal(dot(r, v), 0, -1);
%
%     % Every step of a span, the sequence carried from call to call: the
%     % startup's own nodes first, then a stepped span.
%     [~, ~, ~, ~, ~, scan] = gjToolbox.internal.coreEvents(apogee, s0, ...
%         C, grid, Span = rep.Stencil);
%     [s1, out] = gjToolbox.internal.coreStep(dyn, grid, s0, C, ...
%         LastNode = 100);
%     [te, ye, ie, stop, ~, scan] = gjToolbox.internal.coreEvents(apogee, ...
%         s0, C, grid, Span = out, Scan = scan);
%     te                                  % apogee, 3348.6 s
%
%     % The STEP form, inside the newest step only:
%     [te1, ye1, ie1] = gjToolbox.internal.coreEvents(apogee, s1, C, grid);
%
%   LIMITATIONS
%     The STEP form interpolates its left bracket, so used after every step
%     it can see a crossing that lies within the interpolation error of a
%     node twice or not at all. Use the SCAN form over consecutive steps.
%
%     AN EVEN NUMBER OF CROSSINGS INSIDE ONE STEP IS NOT SEEN, AND NOTHING
%     SAYS SO (decision D-294). The detector compares signs at the two nodes
%     of a step; a component that crosses zero twice between them has the
%     same sign at both and is never refined. Measured with value =
%     (t - 5420)(t - 5440) on a 60 s grid: neither root is located in the
%     step (5400, 5460]; on a 10 s grid, one root per step, both are. Three
%     crossings in one step are reported as ONE (5410, 5430, 5450 gives
%     5430). Choose the step so that an event component changes sign at
%     most once per step, or split a short dip into its own component.
%
%   REFERENCES
%     Brent, R. P. (1973). Algorithms for Minimization without Derivatives,
%     chapter 4.
%     Shampine, L. F., Gladwell, I. and Thompson, S. (2003). Solving ODEs
%     with MATLAB, section 4.4, for the event convention.
%
%   See also GJTOOLBOX.INTERNAL.COREINTERPOLANT, GJTOOLBOX.INTERNAL.CORESTEP,
%   GJTOOLBOX.PROPAGATE.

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
    opt.Span = []
    opt.Scan = []
end

evals = 0;
te = zeros(1, 0);
ie = zeros(1, 0);
ye = struct('R', [], 'V', []);
stop = false;

if ~isempty(opt.Span)
    [te, ye, ie, stop, evals, scan] = iScan(eventFcn, state, C, grid, ...
        opt.Span, opt.Scan, opt.Tol, opt.MaxIter);
    return
end

node = state.Node;
[valueRight, isterminal, direction] = iCall(eventFcn, grid.offset(node), ...
    state.R, state.V);
evals = evals + 1;
scan = struct('Node', node, 'Time', grid.offset(node), 'Value', valueRight);

[Rleft, Vleft] = gjToolbox.internal.coreInterpolant(state, C, -1);
valueLeft = iCall(eventFcn, grid.offset(node - 1), Rleft(:, :, 1), ...
    Vleft(:, :, 1));
evals = evals + 1;

iSameCount(valueLeft, valueRight);

crossing = iSelect(valueLeft, valueRight, direction);
if ~any(crossing)
    return
end

[te, ye, ie, stop, used] = iRefine(eventFcn, state, C, grid, ...
    C.nodes(end), valueLeft, valueRight, crossing, isterminal, opt.Tol, ...
    opt.MaxIter);
evals = evals + used;
end

% =========================================================================
function [te, ye, ie, stop, evals, scan] = iScan(eventFcn, state, C, grid, ...
    span, scan, tol, maxIter)
%ISCAN Every step of SPAN, one event-function call per node (D-153).
iCheckSpan(state, span, scan);
evals = 0;
te = zeros(1, 0);
ie = zeros(1, 0);
ye = struct('R', zeros(state.n, state.m, 0), 'V', zeros(state.n, state.m, 0));
stop = false;

K = numel(span.Nodes);
if K == 0
    return
end
M = state.M;
nm = state.n * state.m;
% THE STATE'S WINDOW OLDEST FIRST, read once: column q holds the node
% state.Node - M + q, whatever rotation the ring happens to be in.
W0 = state.Aw(:, mod(state.Slot + (0:M - 1), M) + 1);

haveLeft = ~isempty(scan);
if haveLeft
    valueLeft = scan.Value;
end
for q = 1:K
    j = span.Nodes(q);
    t = grid.offset(j);
    [valueRight, isterminal, direction] = iCall(eventFcn, t, ...
        span.R(:, :, q), span.V(:, :, q));
    evals = evals + 1;
    if ~haveLeft
        haveLeft = true;
        valueLeft = valueRight;
        continue
    end
    iSameCount(valueLeft, valueRight);
    crossing = iSelect(valueLeft, valueRight, direction);
    if any(crossing)
        [view, base] = iView(state, W0, span, q, M, nm, C);
        [teStep, yeStep, ieStep, stop, used] = iRefine(eventFcn, view, C, ...
            grid, base, valueLeft, valueRight, crossing, isterminal, tol, ...
            maxIter);
        evals = evals + used;
        te = [te, teStep];                                        %#ok<AGROW>
        ie = [ie, ieStep];                                        %#ok<AGROW>
        ye.R = cat(3, ye.R, yeStep.R);
        ye.V = cat(3, ye.V, yeStep.V);
        if stop
            break
        end
    end
    valueLeft = valueRight;
end
% THE SEQUENCE ENDS WHERE THE SCAN STOPPED: at the last node of the span, or
% at the node that closes a terminal event's step, past which nothing was
% evaluated.
scan = struct('Node', j, 'Time', t, 'Value', valueRight);
end

% =========================================================================
function [view, base] = iView(state, W0, span, q, M, nm, C)
%IVIEW The state that closed node SPAN.Nodes(Q), and that node's stencil index.
%   A copy of STATE carrying that node's r and v and the window the
%   interpolant must read. Nothing here is arithmetic on the values: the
%   window is assembled from columns that already exist.
j = span.Nodes(q);
view = state;
view.Node = j;
view.R = span.R(:, :, q);
view.V = span.V(:, :, q);
if j <= state.Node
    % INSIDE THE STATE'S OWN WINDOW - a startup or restart stencil. The
    % window stays; the base moves to the node.
    base = C.nodes(end) - (state.Node - j);
    return
end
% STEPPED FROM THE STATE. Oldest first, the window of node j holds the nodes
% j-M+1 .. j: those up to state.Node from W0, the rest from SPAN.A.
first = span.Nodes(1);
W = zeros(nm, M);
for c = 1:M
    p = j - M + c;
    if p <= state.Node
        W(:, c) = W0(:, p - (state.Node - M));
    else
        W(:, c) = reshape(span.A(:, :, p - first + 1), nm, 1);
    end
end
view.Aw = W;
view.Slot = M;
base = C.nodes(end);
end

% =========================================================================
function [te, ye, ie, stop, evals] = iRefine(eventFcn, state, C, grid, ...
    base, valueLeft, valueRight, crossing, isterminal, tol, maxIter)
%IREFINE Brent on every crossing component of one step, earliest first.
%   STATE's Node, R and V are the node closing the step; BASE is that node's
%   index in the stencil the window is written on.
evals = 0;
te = zeros(1, 0);
ie = zeros(1, 0);
stop = false;
node = state.Node;

found = struct('sigma', {}, 'index', {});
for k = find(crossing(:).')
    [sigma, used] = iBrent(@(s) iScalarAt(eventFcn, state, C, grid, s, k, ...
        base), -1, 0, valueLeft(k), valueRight(k), tol, maxIter);
    evals = evals + used;
    found(end + 1) = struct('sigma', sigma, 'index', k);          %#ok<AGROW>
end

% Earliest first: a terminal event must truncate the others.
[~, orderIdx] = sort([found.sigma]);
found = found(orderIdx);

n = state.n;
m = state.m;
E = numel(found);
ye = struct('R', zeros(n, m, E), 'V', zeros(n, m, E));
for e = 1:E
    [Re, Ve] = gjToolbox.internal.coreInterpolant(state, C, found(e).sigma, ...
        Base = base);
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
function iCheckSpan(state, span, scan)
%ICHECKSPAN Refuse every shape of SPAN that would leave an interval unseen.
%   Three checks in order: the two structs' fields and types, the node
%   sequence against SCAN and the state's window, and the pages per node.
iCheckSpanFields(span, scan);
if numel(span.Nodes) == 0
    return
end
iCheckSpanSequence(state, span.Nodes, scan);
iCheckSpanPages(state, span);
end

% =========================================================================
function iCheckSpanFields(span, scan)
%ICHECKSPANFIELDS SPAN and SCAN are the structs the scan form reads.
if ~isstruct(span) || ~isscalar(span) || ...
        ~all(isfield(span, {'Nodes', 'R', 'V'}))
    iSpanError(['Span must be a scalar struct with fields Nodes, R and V ' ...
        '(and A for stepped nodes); got %s.'], gjToolbox.valueSummary(span));
end
nodes = span.Nodes;
if ~(isnumeric(nodes) && isreal(nodes) && all(nodes == fix(nodes)))
    iSpanError('Span.Nodes must be integer node indices; got %s.', ...
        gjToolbox.valueSummary(nodes));
end
if ~isempty(scan) && ~(isstruct(scan) && isscalar(scan) && ...
        all(isfield(scan, {'Node', 'Time', 'Value'})))
    iSpanError(['Scan must be [] or the scan output of a previous call, ' ...
        'with fields Node, Time and Value; got %s.'], ...
        gjToolbox.valueSummary(scan));
end
end

% =========================================================================
function iCheckSpanSequence(state, nodes, scan)
%ICHECKSPANSEQUENCE Consecutive nodes, continuing SCAN, inside the window.
if any(diff(nodes(:)) ~= 1)
    iSpanError(['Span.Nodes must be consecutive; they skip between %d and ' ...
        '%d, and every step in the gap would go unexamined.'], ...
        nodes(find(diff(nodes(:)) ~= 1, 1)), ...
        nodes(find(diff(nodes(:)) ~= 1, 1) + 1));
end
if ~isempty(scan) && nodes(1) ~= scan.Node + 1
    iSpanError(['Span starts at node %d and the sequence it continues ' ...
        'ended at node %d. The step closing on node %d must be the next ' ...
        'one examined, or an interval of the arc is never looked at.'], ...
        nodes(1), scan.Node, nodes(1));
end
if nodes(1) > state.Node + 1
    iSpanError(['Span starts at node %d, more than one step after the ' ...
        'state it is read against (node %d): the steps between were never ' ...
        'reported.'], nodes(1), state.Node);
end
oldest = state.Node - state.M + 1;
firstLeft = nodes(1) - ~isempty(scan);
if firstLeft < oldest
    iSpanError(['Node %d lies before the window of the state it is read ' ...
        'against, which holds nodes %d to %d.'], firstLeft, oldest, ...
        state.Node);
end
end

% =========================================================================
function iCheckSpanPages(state, span)
%ICHECKSPANPAGES One n-by-m page per node in R and V, and in A when stepped.
nodes = span.Nodes;
K = numel(nodes);
shape = [state.n, state.m, K];
iPages(span.R, shape, 'Span.R');
iPages(span.V, shape, 'Span.V');
if nodes(end) > state.Node
    if ~isfield(span, 'A')
        iSpanError(['Span reaches node %d, past the state''s node %d, and ' ...
            'has no field A: the window that closed a stepped node cannot ' ...
            'be rebuilt without the accelerations the step committed.'], ...
            nodes(end), state.Node);
    end
    iPages(span.A, shape, 'Span.A');
end
end

% =========================================================================
function iPages(value, shape, what)
%IPAGES One n-by-m page per node, or a refusal naming the shapes.
got = size(value, 1:3);
if ~(isnumeric(value) && isequal(got, shape))
    iSpanError('%s must be %d x %d x %d, one page per node; got %s.', ...
        what, shape(1), shape(2), shape(3), gjToolbox.valueSummary(value));
end
end

% =========================================================================
function iSpanError(fmt, varargin)
%ISPANERROR The one identifier every malformed span is refused with.
error('gjToolbox:events:span', fmt, varargin{:});
end

% =========================================================================
function iSameCount(valueLeft, valueRight)
%ISAMECOUNT The number of events may not depend on the state.
if numel(valueLeft) ~= numel(valueRight)
    error('gjToolbox:events:signature', ...
        ['The event function returned %d values at one node and %d at ' ...
         'the next. The number of events may not depend on the state.'], ...
        numel(valueLeft), numel(valueRight));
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
function v = iScalarAt(fcn, state, C, grid, sigma, k, base)
%ISCALARAT Component K of the event function at fractional step SIGMA.
[R, V] = gjToolbox.internal.coreInterpolant(state, C, sigma, Base = base);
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
for iter = 1:maxIter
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
