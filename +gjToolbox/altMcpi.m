function [sol, dense] = altMcpi(dyn, tspan, r0, v0, varargin)
%ALTMCPI Modified Chebyshev-Picard iteration. THE PARALLELISABLE ONE.
%   IT COSTS SEVERAL TIMES WHAT GAUSS-JACKSON COSTS, IN SERIAL, AND THAT IS
%   SAID FIRST. Use gjToolbox.propagate unless you have many workers and an
%   expensive force model - that is the only situation in which this method
%   wins, and it wins on WALL CLOCK, never on evaluations.
%
%   TWO RATIOS ARE MEASURED AND THEY ANSWER DIFFERENT QUESTIONS, so both are
%   given rather than whichever is more convenient (decision D-208).
%     AT EQUAL ACCURACY, which is the work-precision question and the one a
%     caller choosing an integrator is asking: 2.7x. Over one circular LEO
%     day, the force evaluations to reach 1e-5 m are 8795 here against
%     gjToolbox.propagate's 3230, from gjToolbox.workPrecision driving both
%     through one budget.
%     AT FIXED SETTINGS, which is what a caller who has already chosen the
%     settings will see: 8.6x over that same day at N = 32 and 1350 s
%     segments against GJ-8 at h = 60 s - 25409 evaluations against 2958 -
%     but at 2.6x the accuracy, 7.2e-06 m against 1.9e-05 m. A single pair
%     of configurations is not a work-precision comparison, and quoting one
%     as though it were overstates this method's cost by about three.
%     The component text's "5-15x MORE force evaluations" is a claim of the
%     second kind.
%
%   WHY IT EXISTS ANYWAY. It is the ONLY formulation in this toolbox whose
%   force evaluations inside a single arc are independent of each other. A
%   multistep kernel cannot parallelise its steps - step n+1 reads the sums
%   step n wrote - and a Runge-Kutta stage reads the stage before it. Picard
%   iteration reads only the PREVIOUS iterate, so the N+1 evaluations of one
%   iteration can run at once, and opts.Parallel = "nodes" runs them that
%   way. With a force model costing milliseconds and workers to spare,
%   several times the evaluations (the two ratios above) spread over N+1
%   workers is a trade worth having.
%
%   AND ITS DENSE OUTPUT IS THE BEST HERE, at no extra cost. The iteration
%   converges to a Chebyshev expansion of the whole segment, so the
%   trajectory between nodes is not interpolated after the fact - it is what
%   was solved for. That is the second return value, and it is as accurate
%   between the nodes as at them: one period at N = 96, 2.0e-08 m at the
%   worst of fourteen times between nodes against 2.1e-08 m at the end node
%   (decision D-300).
%
%   SYNTAX
%     sol = gjToolbox.altMcpi(dyn, tspan, r0, v0)
%     sol = gjToolbox.altMcpi(dyn, tspan, r0, v0, opts)
%     sol = gjToolbox.altMcpi(..., Degree = N)
%     [sol, dense] = gjToolbox.altMcpi(...)
%
%   INPUTS
%     dyn    gjToolbox.Dynamics | gjToolbox.DynamicsSource | function_handle
%            The model. Unlike gjToolbox.altRkn1210 this one reads v
%            happily: Picard iterates position and velocity together.
%     tspan  double [1 x 2]  Offsets in seconds from opts.Epoch.
%     r0     double [n x 1]  Initial position, m.
%     v0     double [n x 1]  Initial velocity, m/s.
%     opts   gjToolbox.Options [1 x 1]  The full option set. A number is
%            refused here rather than read as a step size (decision D-252).
%            Of the four alternatives, altRkn1210 and altStormerCowell take
%            a bare step h in this position; altIrkGauss and altMcpi refuse
%            one (decision D-322).
%
%   NAME-VALUE ARGUMENTS
%     Degree  double [1 x 1]  Chebyshev degree N per segment, 8 to 128.
%             Default 32. An argument of its own and not an option, like
%             gjToolbox.altIrkGauss's Stages and for the same reason
%             (decision D-98 item 1): opts.Order indexes a stencil of
%             integer nodes and cannot also index a Chebyshev degree.
%
%   OUTPUTS
%     sol    gjToolbox.Solution [1 x 1]  The same type gjToolbox.propagate
%            returns, one row per grid node. sol.Sums.Formulation is
%            "picard", which stops gjToolbox.Solution.restart from resuming
%            it with the summed kernel and names the method in sol.report.
%            sol.eval REFUSES it (decision D-303): the rows are segment
%            boundaries, and a stencil through them was 1.5e+05 m off on a
%            day at 1350 s segments where the expansion is 2e-06 m. Between
%            the nodes, ask through OutputTimes or the second output.
%     dense  function_handle  [r, v, a] = dense(tq): THE CHEBYSHEV EXPANSION
%            of the segment containing each tq, in K-by-n rows like
%            gjToolbox.Solution.eval. Asking for it makes the run store the
%            expansion of every segment.
%
%   OPTIONS
%     READ      Step - as the SEGMENT length, see ALGORITHM - Epoch,
%               CorrectorTol (the Picard tolerance), Parallel = "nodes",
%               OutputSelection, OutputTimes, OutputFcn, MaxForceEvals,
%               and Order, which only labels sol.Coefficients and has
%               nothing to do with the Chebyshev degree N (decisions D-207,
%               D-303: sol.eval refuses a Picard run).
%     REFUSED   Events, every Variational mode, Startup = "seeded", an Encke
%               reference, a dynamics bound natively. Each errors.
%     NOT READ  CorrectorIters, MaxCorrectorIters, EstimateError,
%               SmoothnessMonitor, RelTol, AbsTol. A Picard iteration has
%               no predictor, no corrector count and no embedded estimate.
%
%   ERRORS
%     gjToolbox:altMcpi:state        r0 and v0 disagree in size.
%     gjToolbox:altMcpi:arguments    The fifth argument is a number. The
%                                    options come fifth; the degree is the
%                                    name-value argument Degree.
%     gjToolbox:altMcpi:options      The fifth argument is not a
%                                    gjToolbox.Options.
%     gjToolbox:altMcpi:correctorTol opts.CorrectorTol is not a real
%                                    number in (0, 1). Inf or 1 would accept
%                                    the first iterate; 0, a negative number
%                                    or NaN could never be met (decision
%                                    D-277).
%     gjToolbox:altMcpi:unsupported  An option or a model asked for a
%                                    feature this method does not implement:
%                                    events, variational columns, an Encke
%                                    reference, a seeded startup, or a
%                                    dynamics bound natively.
%     gjToolbox:altMcpi:picard       The iteration neither reached
%                                    opts.CorrectorTol nor stagnated at the
%                                    rounding of its own update (decision
%                                    D-274) in its cap of 200. The
%                                    message names the segment and the last
%                                    correction; the cure is a shorter
%                                    segment or a higher degree, never a
%                                    larger cap.
%     gjToolbox:altMcpi:noPool       opts.Parallel is "nodes" and no
%                                    parallel pool is available. REFUSED
%                                    rather than run serially, because a run
%                                    that silently ignores the only option
%                                    this method exists for would report a
%                                    wall clock that means nothing.
%     gjToolbox:altMcpi:noDense      The dense output was asked for a time
%                                    but the run stored no segment
%                                    expansions. A guard: the second output
%                                    and opts.OutputTimes both make the run
%                                    keep them.
%     gjToolbox:altMcpi:outsideArc   The dense output (the second return
%                                    value) or opts.OutputTimes was asked
%                                    for a time outside the arc that was
%                                    integrated. The message
%                                    names the time and the arc, because an
%                                    off-by-one in a caller's grid is the
%                                    usual cause and the two numbers say so.
%                                    The ends admit the rounding of a time,
%                                    4*eps*max(|t|, h) as in
%                                    gjToolbox.Solution.eval, at any offset;
%                                    NaN is outside (decision D-306).
%     Every identifier gjToolbox.internal.corePlan and gjToolbox.mcpiTables document
%     is reachable through this function and is not restated here.
%
%   ACCURACY
%     SET BY THE DEGREE AND THE SEGMENT, not by a step size. The expansion is
%     exact for polynomial motion of degree N, so accuracy improves with N
%     until the iteration meets roundoff. Measured on a circular LEO orbit,
%     one segment, against the exact solution from the exact double
%     initial state (Kepler's equation in 60-digit arithmetic), with the
%     stopping test of decision D-274 (decision D-275, re-measured under
%     decision D-300, which moved the nodes by rounding):
%       1/8 period, N = 24    9 iterations   227 evaluations   6.0e-10 m
%       1/4 period, N = 32   12 iterations   398 evaluations   2.1e-09 m
%       1/2 period, N = 64   17 iterations  1107 evaluations   9.5e-09 m
%       one period, N = 96   24 iterations  2330 evaluations   2.1e-08 m
%     THE LAST ROW IS THE ROUNDING FLOOR, not truncation, and its
%     ITERATION COUNT IS MACHINE-DEPENDENT: the stagnation stop of D-274
%     fires where the rounding of the passes lets it, which differs between
%     CPUs - 24 iterations on one machine, 30 (about 2910 evaluations) on
%     another, the error inside the same band. Over one period
%     the error is 1.1e-08 to 7.3e-08 m at each of N = 24, 32, 48, 64, 80,
%     96 and 128, with no order in N, against a rounding scale
%     eps*(|R| + w|V| + w^2|A|) of 2.1e-08 m. The longer the segment, the
%     higher that floor, which is the accuracy argument for shorter
%     segments at a lower degree.
%
%     THE DENSE OUTPUT IS AS ACCURATE AS THE NODES (decision D-300).
%     Worst error between nodes against the error at the nodes, over 96
%     angle-midpoints of the node intervals, for the four rows above:
%     4.4e-09 against 2.0e-09 m, 3.8e-09 against 3.1e-09, 1.2e-08 against
%     1.2e-08, 2.4e-08 against 2.5e-08 - ratios 2.2, 1.2, 1.0 and 0.9.
%
%     THE TRUNCATION IS REPORTED, in metres (decision D-276).
%     Diagnostics.LteMax is the largest, over segments and position
%     components, of |c_(N-1)| + |c_N|: the last two Chebyshev
%     coefficients of the CONVERGED position expansion, which is what the
%     degree failed to resolve. Diagnostics.LteMean is the mean over
%     segments of the same per-segment number. It is an estimate of the
%     expansion's own error over its segment, not a bound on the arc's
%     accumulated error, and it reads two ways. Where truncation dominates
%     it is the larger, measured 14 to 840 times the error at the segment
%     end: one period at N = 12, 16 and 20 reports 40, 7.9e-03 and 5.3e-07
%     m for true errors of 1.67, 1.7e-04 and 3.4e-08 m, where before
%     nothing was reported and N = 12 converged silently to 1.67 m. Where
%     the degree is ample it falls to the coefficients' rounding, 7e-11 to
%     1.8e-09 m, and the error is the rounding floor above instead - one
%     period at N = 96 reports 8.0e-10 m for a 2.1e-08 m error. So a
%     LteMax well above the floor says "raise N or shorten the segment",
%     and one at the floor says the degree is not what limits the answer.
%
%   ALGORITHM
%     ONE SEGMENT PER GRID STEP, so opts.Step IS the segment length and the
%     solution is reported at grid nodes like every other integrator's -
%     which is what keeps it substitutable for reading. A caller who wants
%     long Picard segments asks for a coarse Step. A declared breakpoint is
%     a grid node and therefore a segment boundary, so it is honoured and
%     costs nothing; there is no difference table to reseed.
%
%     On a segment mapped to tau in [-1, 1] with w = h/2,
%       V(k+1) = v0 + w P a(t(tau), R(k), V(k))
%       R(k+1) = r0 + w P V(k+1)
%     with P from gjToolbox.mcpiTables. THE VELOCITY IS UPDATED FIRST and
%     the position integrates the NEW velocity, which is what makes the pair
%     converge at the rate of one Picard iteration rather than two.
%
%     THE FIRST ITERATE IS FIRST-ORDER, not constant: R = r0 + w(tau+1) v0
%     and V = v0 + w(tau+1) a0, from the acceleration at the segment start
%     which the previous segment already evaluated.
%
%     AND IT BUYS LESS THAN IT LOOKS LIKE IT SHOULD, which is measured here
%     rather than assumed. Against a CONSTANT first iterate, at N = 32, it
%     saves NOTHING on a circular arc - 12 iterations and 1589 evaluations
%     either way over 5400 s at 1350 s segments - and on an e = 0.7 orbit
%     between 2 and 9 per cent, MORE FOR SHORTER SEGMENTS but not
%     monotonically (decision D-309). Over one period, segments of P/2,
%     P/4, P/8, P/16, P/24 and P/32 save 2.3, 2.0, 2.6, 6.4, 3.6 and 8.9
%     per cent (2484 evaluations against 2550 at P/8); over a day, segments
%     of 600 to 1800 s save 4.5 to 7.6 per cent. The worst iteration count
%     moves by one at most. It is kept because the acceleration is already
%     in hand and the saving is real, not because it is important, and NO
%     TEST GUARDS IT: a saving of a few per cent that wanders with the
%     segment length is below any band worth asserting, so removing these
%     two lines would pass the whole suite (decisions D-205, D-309).
%
%     THE ITERATION STOPS ON EITHER OF TWO TESTS (decision D-274). The
%     correction max|R(k+1) - R(k)|, |V(k+1) - V(k)| is below
%     opts.CorrectorTol * max|R|; or it has made no new minimum for two
%     passes and that minimum is within 16 times the rounding scale of one
%     update, eps*(max|R| + w*max|V| + w^2*max|A|). The second is what ends
%     a segment of a period or more, where that scale exceeds
%     CorrectorTol * max|R|: measured by replaying the iteration (decision
%     D-300's tables), the first test alone took 68 iterations over a
%     period at N = 32 and 90 over 1.1 periods at N = 64, where the two
%     tests together stop at 26 each, and over 1.1 periods at N = 96 it
%     never fired in 200 and would have REFUSED the segment as divergent.
%     A segment whose correction stalls above the floor is still refused.
%     Why the scale has no sqrt(N) in it: the stall level measured FALLS
%     with N, 6.3e-08 m at N = 12 to 1.3e-08 m at N = 128 over one period,
%     because it is set by how fast the iteration contracts rather than by
%     the length of the sums in P.
%
%   LIMITATIONS
%     No events, no variational columns, no Encke, no restart, no native
%     engine. Each is refused rather than ignored. Not competitive in serial
%     at any degree, which is the first paragraph rather than a footnote.
%
%   EXAMPLE
%     mu = 3.986004418e14;
%     r0 = [6878e3; 0; 0];
%     v0 = [0; sqrt(mu / 6878e3); 0];
%     opts = gjToolbox.Options(Step = 1350);        % a coarse SEGMENT
%     sol = gjToolbox.altMcpi(gjToolbox.referenceTwoBody(mu), ...
%         [0 5400], r0, v0, opts, Degree = 32);
%     sol.Diagnostics.ForceEvals.total
%
%   REFERENCES
%     Bai, X. and Junkins, J. L. (2011). Modified Chebyshev-Picard iteration
%     methods for orbit propagation. J. Astronaut. Sci. 58(4), 583-613.
%
%   See also GJTOOLBOX.MCPITABLES, GJTOOLBOX.PROPAGATE,
%   GJTOOLBOX.ALTIRKGAUSS, GJTOOLBOX.ALTRKN1210, GJTOOLBOX.PROPAGATEBATCH.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-16 05:40 UTC by Claude (Anthropic).

arguments
    dyn
    tspan (1, 2) double {mustBeFinite}
    r0 double
    v0 double
end
arguments (Repeating)
    varargin
end
[nv, ~, leading] = gjToolbox.internal.optionsEntry("altMcpi", ...
    string.empty, varargin, 1);
opt = leadingArguments(leading{:});
wall = tic;
N = nv.Degree;
opts = iOptions(opt);
[r0, v0, n] = iState(r0, v0);
T = gjToolbox.mcpiTables(N);
dyn = iDynamicsFrom(dyn);
iRefuseOptions(opts);

[plan, dyn] = gjToolbox.internal.corePlan(dyn, tspan, opts);
closer = onCleanup(@() dyn.release());                            %#ok<NASGU>
iRefusePlan(plan, dyn);

wantDense = nargout >= 2 || ~isempty(plan.OutputPolicy.InterpolationTimes);
[history, diagnostics] = iRun(dyn, plan, r0, v0, T, opts, wantDense);
diagnostics.WallTime = toc(wall);
sol = iAssemble(plan, history, diagnostics, T, opts, dyn, n);
if nargout >= 2
    dense = @(tq) iDense(T, history, tq);
end
end

% =========================================================================
function opts = iOptions(opt)
%IOPTIONS The one accepted fifth argument, and a sentence for a number.
%   A NUMBER IS NOT READ AS A STEP SIZE. It reads as a degree written in
%   the fifth position, and taking it as a step would run a default-degree
%   arc on a step nobody chose, silently (rule R4, decision D-252).
if isa(opt, 'gjToolbox.Options')
    opts = opt;
    return
end
if isnumeric(opt) && isscalar(opt)
    error('gjToolbox:altMcpi:arguments', ...
        ['The fifth argument is the option set, and got the number %s. ' ...
         'The Chebyshev degree is the name-value argument Degree: ' ...
         'altMcpi(dyn, tspan, r0, v0, opts, Degree = N); a step size is ' ...
         'gjToolbox.Options(Step = h).'], gjToolbox.valueSummary(opt));
end
error('gjToolbox:altMcpi:options', ...
    'The fifth argument must be a gjToolbox.Options; got %s.', ...
    gjToolbox.valueSummary(opt));
end

% =========================================================================
function [r0, v0, n] = iState(r0, v0)
%ISTATE Coerce to columns, and refuse a mismatch.
r0 = r0(:);
v0 = v0(:);
if numel(r0) ~= numel(v0)
    error('gjToolbox:altMcpi:state', ...
        'r0 has %d elements and v0 has %d; they must match.', ...
        numel(r0), numel(v0));
end
n = numel(r0);
end

% =========================================================================
function dyn = iDynamicsFrom(dyn)
%IDYNAMICSFROM Wrap a handle or a source with no ceremony.
if isa(dyn, 'gjToolbox.Dynamics')
    return
end
dyn = gjToolbox.Dynamics(dyn);
end

% =========================================================================
function iRefuseOptions(opts)
%IREFUSEOPTIONS Every feature this method does not implement, by name.
% THE PICARD TOLERANCE IS CHECKED HERE, where it is read (decision D-277).
% Inf or anything at or above 1 accepts the first iterate or two - 3.3e7 m
% off over one period at N = 96, silently; zero, a negative number or NaN
% can never be met by the tolerance test and would leave the run to the
% stagnation test.
tol = opts.CorrectorTol;
if ~(isnumeric(tol) && isscalar(tol) && isreal(tol) && isfinite(tol) && ...
        tol > 0 && tol < 1)
    error('gjToolbox:altMcpi:correctorTol', ...
        ['opts.CorrectorTol is the relative tolerance the Picard ' ...
         'iteration stops at and must be a real number in (0, 1); got ' ...
         '%s. At or above 1 the first iterate is accepted as converged, ' ...
         'and zero, a negative number or NaN can never be met. The ' ...
         'default is 8*eps.'], gjToolbox.valueSummary(tol));
end
if ~isempty(opts.Events)
    iUnsupported("Events", "locating an event needs the refinement " + ...
        "machinery the summed kernel's interpolant carries");
end
if opts.Variational ~= "none"
    iUnsupported("Variational = """ + opts.Variational + """", ...
        "the variational columns would be a second iteration beside " + ...
        "this one, and this round carries the Picard machine alone");
end
if opts.Startup == "seeded"
    iUnsupported("Startup = ""seeded""", ...
        "there is nothing to seed: each segment starts from the state " + ...
        "the previous one ended at");
end
if opts.Parallel == "nodes" && ~iHavePool()
    error('gjToolbox:altMcpi:noPool', ...
        ['opts.Parallel is "nodes" but no parallel pool is available - ' ...
         'the Parallel Computing Toolbox is absent, or no pool could be ' ...
         'started. This is refused rather than run serially: this method ' ...
         'costs 2.7 times what gjToolbox.propagate costs in evaluations ' ...
         'at equal accuracy (decision D-208), so a serial run of it ' ...
         'reports a wall clock that means nothing. Use "off" and ' ...
         'gjToolbox.propagate, or start a pool.']);
end
end

% =========================================================================
function tf = iHavePool()
%IHAVEPOOL Whether a pool exists, WITHOUT starting one as a side effect.
tf = false;
if isempty(ver('parallel'))
    return
end
pool = gcp('nocreate');
tf = ~isempty(pool);
end

% =========================================================================
function iRefusePlan(plan, dyn)
%IREFUSEPLAN The refusals only the PREPARED model and the plan can see.
%   BREAKPOINTS ARE NOT AMONG THEM. They are grid nodes and therefore
%   segment boundaries, and there is no difference table to reseed, so
%   honouring one costs nothing (decision D-204).
if ~isempty(gjToolbox.EnckeSource.locate(dyn))
    iUnsupported("an Encke reference", ...
        "rectification is defined against the summed tables");
end
if plan.Engine == "native"
    iUnsupported("the native stepping engine", ...
        "mex/gj_arc.c steps the summed form and this is Picard iteration");
end
end

% =========================================================================
function iUnsupported(what, why)
%IUNSUPPORTED One identifier, one message shape, one recommendation.
error('gjToolbox:altMcpi:unsupported', ...
    ['gjToolbox.altMcpi does not implement %s, because %s. Use ' ...
     'gjToolbox.propagate, which implements all of it.'], what, why);
end

% =========================================================================
function [history, diagnostics] = iRun(dyn, plan, r0, v0, T, opts, wantDense)
%IRUN The segment loop. One Picard solve per grid step.
grid = plan.Grid;
startEvals = dyn.Budget.total;
n = numel(r0);
N = T.N;
nodes = T.nodes;
P = T.P;
Ca = T.Ca;
tol = opts.CorrectorTol;
cap = iPicardCap();
parallelNodes = opts.Parallel == "nodes";

% THE PHASE MAPPING IS STATED: Picard has no predictor and no corrector, so
% the node evaluations of the iteration are the implicit part and count as
% "corrector", and the one evaluation that closes each segment counts as
% "predictor", exactly as gjToolbox.altIrkGauss maps its own.
nodeDyn = dyn.withPhase(gjToolbox.Phase.Predictor);
iterDyn = dyn.withPhase(gjToolbox.Phase.Corrector);

steps = grid.N;
Rh = zeros(n, steps + 1);
Vh = zeros(n, steps + 1);
Ah = zeros(n, steps + 1);
tOut = zeros(1, steps + 1);
if wantDense
    Rc = zeros(n, N + 1, steps);
    Vc = zeros(n, N + 1, steps);
else
    Rc = zeros(n, N + 1, 0);
    Vc = zeros(n, N + 1, 0);
end

r = r0;
v = v0;
t0 = grid.offset(0);
a = nodeDyn.accel(t0, r, v);
tOut(1) = t0;
Rh(:, 1) = r;
Vh(:, 1) = v;
Ah(:, 1) = a;
worstIters = 0;
totalIters = 0;
taken = 0;
lteAll = zeros(1, steps);
outputFcn = opts.OutputFcn;
hasOutput = ~isempty(outputFcn);

for k = 1:steps
    tStart = grid.offset(k - 1);
    tEnd = grid.offset(k);
    h = tEnd - tStart;
    w = h / 2;
    tNodes = tStart + w * (nodes.' + 1);

    % THE WARM START IS FIRST-ORDER AND FREE: the acceleration at the
    % segment start is already in hand from the node that closed the
    % previous segment.
    span = w * (nodes.' + 1);
    R = r + v * span;
    V = v + a * span;

    converged = false;
    best = Inf;
    stalled = 0;
    for it = 1:cap
        A = iNodeAccel(iterDyn, tNodes, R, V, parallelNodes, dyn);
        Vnew = v + w * (A * P.');
        Rnew = r + w * (Vnew * P.');
        delta = max([abs(Rnew - R), abs(Vnew - V)], [], 'all');
        scale = max(max(abs(Rnew), [], 'all'), 1);
        R = Rnew;
        V = Vnew;
        if delta <= tol * scale
            converged = true;
            break
        end
        % STAGNATION AT THE UPDATE'S OWN ROUNDING IS CONVERGENCE (decision
        % D-274). On a segment of a period or more the correction stops
        % falling at a few times eps*(|R| + w|V| + w^2|A|) - the rounding
        % of the two integrations and of the force, which for a long segment
        % exceeds tol*max|R| - and a test against tol*max|R| alone then
        % either spends dozens of iterations on noise or refuses a converged
        % segment. So the iteration also stops once the correction has made
        % no new minimum for iStallCount() iterations AND that minimum lies
        % within iStallFactor() of the rounding scale; a segment that stops
        % contracting anywhere above that is still refused below.
        if delta < best
            best = delta;
            stalled = 0;
        else
            stalled = stalled + 1;
        end
        floorScale = eps * (max(abs(R), [], 'all') + ...
            abs(w) * max(abs(V), [], 'all') + w ^ 2 * max(abs(A), [], 'all'));
        if stalled >= iStallCount() && best <= iStallFactor() * floorScale
            converged = true;
            break
        end
    end
    if ~converged
        error('gjToolbox:altMcpi:picard', ...
            ['The Picard iteration did not reach %.3e in %d iterations ' ...
             'on the segment starting at t = %.17g s: last correction ' ...
             '%.3e. The segment of %.17g s is too long for degree %d on ' ...
             'this model - shorten opts.Step or raise Degree. A larger cap ' ...
             'only spends evaluations on an iteration that is not ' ...
             'contracting.'], tol * scale, cap, tStart, delta, h, N);
    end
    worstIters = max(worstIters, it);
    totalIters = totalIters + it;
    % THE TRUNCATION ESTIMATE IS THE TAIL OF THE CONVERGED EXPANSION
    % (decision D-276): the last two Chebyshev coefficients of the position,
    % largest component, in metres. A low degree otherwise converged
    % silently to a poor answer.
    cR = Ca * R.';
    lteAll(k) = max(abs(cR(end, :)) + abs(cR(end - 1, :)));

    if wantDense
        Rc(:, :, k) = R;
        Vc(:, :, k) = V;
    end
    r = R(:, end);
    v = V(:, end);
    a = nodeDyn.accel(tEnd, r, v);

    taken = k;
    tOut(k + 1) = tEnd;
    Rh(:, k + 1) = r;
    Vh(:, k + 1) = v;
    Ah(:, k + 1) = a;
    if hasOutput && outputFcn(tEnd, r, v, a)
        break
    end
end

keep = 1:taken + 1;
history = struct('T', tOut(keep).', 'R', Rh(:, keep), 'V', Vh(:, keep), ...
    'A', Ah(:, keep), 'Rc', Rc(:, :, 1:min(taken, size(Rc, 3))), ...
    'Vc', Vc(:, :, 1:min(taken, size(Vc, 3))), 'Ca', Ca, ...
    'HasDense', wantDense, 'Steps', taken);

diagnostics = struct( ...
    'ForceEvals', struct('total', dyn.Budget.total - startEvals, ...
        'byPhase', dyn.Budget.byPhase), ...
    'LteMax', max([lteAll(1:taken), NaN]), ...
    'LteMean', mean([lteAll(1:taken), NaN], 'omitnan'), ...
    'Contraction', NaN, ...
    'StartupIterations', 0, ...
    'StartupNodes', 1, ...
    'Rectifications', 0, ...
    'WallTime', 0, ...
    'DiscontinuitiesFlagged', NaN, ...
    'DiscontinuityTimes', zeros(1, 0), ...
    'CondPhi', struct('Final', NaN, 'Closed', zeros(1, 0), 'Max', NaN), ...
    'Picard', struct('WorstIterations', worstIters, ...
        'TotalIterations', totalIters, 'Degree', N, ...
        'Parallel', parallelNodes), ...
    'Warnings', strings(0, 1));
end

% =========================================================================
function A = iNodeAccel(iterDyn, tNodes, R, V, parallelNodes, dyn)
%INODEACCEL The N+1 evaluations of one iteration.
%   ONE CALL PER NODE, NOT ONE CALL FOR ALL OF THEM, and the reason is the
%   model interface rather than a missed optimisation: gjToolbox.Dynamics
%   takes ONE time with an n-by-m state, and these nodes are at different
%   times. A time-independent model could be batched; the interface cannot
%   know that, and guessing would be wrong for every model that reads t.
m = size(R, 2);
A = zeros(size(R));
if ~parallelNodes
    for j = 1:m
        A(:, j) = iterDyn.accel(tNodes(j), R(:, j), V(:, j));
    end
    return
end

% THE PARALLEL PATH MEASURES WHAT REACHED THE BUDGET RATHER THAN ASSUMING
% IT. A PROCESS pool gives every worker its own copy of the adapter, so the
% counts made inside are discarded with the copy and have to be charged
% afterwards; a THREAD pool shares it, and charging afterwards would count
% every evaluation twice. Which pool is running is not this function's
% business to predict, so it reads the budget and charges the shortfall -
% rule R3, and gjToolbox.Dynamics.charge is what D-136 provided for exactly
% this (the native kernel has the same problem).
before = dyn.Budget.total;
parfor j = 1:m
    A(:, j) = iterDyn.accel(tNodes(j), R(:, j), V(:, j));
end
missing = m - (dyn.Budget.total - before);
if missing > 0
    dyn.charge(gjToolbox.Phase.Corrector, missing, 1);
end
end

% =========================================================================
function cap = iPicardCap()
%IPICARDCAP The iteration cap, in one place.
%   MEASURED: 9 iterations over an eighth of a period and 24 over a whole
%   one at N = 96, from the first-order warm start and with the stagnation
%   test of decision D-274 ending it at the rounding floor. 200 is far
%   above anything a
%   converging segment needs, which is the point - the cap is there to end
%   a NON-converging one, not to bound a slow one.
cap = 200;
end

% =========================================================================
function k = iStallCount()
%ISTALLCOUNT Iterations without a new minimum that mean "stagnated" (D-274).
%   TWO, measured: a contracting iteration makes a new minimum every pass -
%   its correction shrinks by a factor of about three per pass on a period-
%   long segment - so two passes in a row without one happen only once the
%   correction is rounding noise.
k = 2;
end

% =========================================================================
function c = iStallFactor()
%ISTALLFACTOR How far above the rounding scale a stalled minimum may sit.
%   The rounding scale is eps*(max|R| + w*max|V| + w^2*max|A|), the size of
%   the rounding the two integrations and the force put into one update.
%   MEASURED on a circular LEO orbit, 200 iterations per segment from 1/8 to
%   1.1 periods and N = 12 to 128: the median of the last hundred
%   corrections lies at or below 2.9 times that scale and the largest at 8.6
%   (N = 12, one period, where the contraction is slowest), re-measured on
%   decision D-300's tables. Sixteen is the worst median times five and a
%   half; a segment that is NOT converging stalls orders of magnitude
%   higher and is still refused (decision D-274).
c = 16;
end

% =========================================================================
function [r, v, a] = iDense(T, history, tq)
%IDENSE The Chebyshev expansion of the segment containing each time.
tq = tq(:).';
K = numel(tq);
n = size(history.R, 1);
r = zeros(K, n);
v = zeros(K, n);
a = zeros(K, n);
if ~history.HasDense
    error('gjToolbox:altMcpi:noDense', ...
        ['This run stored no segment expansions. Ask for the second ' ...
         'output, or set opts.OutputTimes, either of which makes the ' ...
         'run keep them.']);
end
first = history.T(1);
last = history.T(end);
segMax = max(abs(diff(history.T)));
k = (0:T.N);
for q = 1:K
    % THE SLACK IS THE ROUNDING OF THE TIMES INVOLVED, gjToolbox.Solution.eval's
    % 4*eps*max(|t|, |h|), not a fixed 1e-9 s (decision D-306). A caller's
    % query differs from a node by the few roundings that produced it, each
    % up to eps*|t|/2. At an offset of 1e8 s the spacing of doubles is
    % 1.5e-8 s, so 1e-9 s admitted nothing and t_end + 1 ulp was refused,
    % while at offset 0 it admitted 2e6 ulps. NOT FINITE IS OUTSIDE: NaN
    % passed both comparisons.
    slack = 4 * eps * max(abs(tq(q)), segMax);
    if ~isfinite(tq(q)) || tq(q) < min(first, last) - slack || ...
            tq(q) > max(first, last) + slack
        error('gjToolbox:altMcpi:outsideArc', ...
            'Time %.17g s is outside the arc [%.17g, %.17g] s.', ...
            tq(q), first, last);
    end
    seg = iSegmentOf(history.T, tq(q));
    tStart = history.T(seg);
    tEnd = history.T(seg + 1);
    tau = 2 * (tq(q) - tStart) / (tEnd - tStart) - 1;
    tau = min(max(tau, -1), 1);
    basis = cos(acos(tau) * k);
    cR = history.Ca * history.Rc(:, :, seg).';
    cV = history.Ca * history.Vc(:, :, seg).';
    r(q, :) = basis * cR;
    v(q, :) = basis * cV;
    % THE ACCELERATION IS THE EXPANSION'S SECOND DERIVATIVE, which is the
    % derivative of the velocity expansion, formed by differentiating the
    % velocity series rather than by calling the model: the model was not
    % evaluated at this time and pretending otherwise would charge a
    % budget entry that never happened.
    a(q, :) = iDerivative(cV, tau, T.N) * 2 / (tEnd - tStart);
end
end

% =========================================================================
function d = iDerivative(coeffs, tau, N)
%IDERIVATIVE d/dtau of a Chebyshev series, evaluated at one point.
%   U_(i-1) is the derivative basis: dT_i/dtau = i U_(i-1), and U is
%   evaluated by its own recurrence rather than through sin(acos(tau)),
%   which loses everything at the ends.
u = zeros(1, N + 1);
u(1) = 0;
if N >= 1
    u(2) = 1;
end
for i = 3:N + 1
    u(i) = 2 * tau * u(i - 1) - u(i - 2);
end
d = ((0:N) .* u) * coeffs;
end

% =========================================================================
function seg = iSegmentOf(T, t)
%ISEGMENTOF The index of the segment containing t, forward or backward.
if T(end) >= T(1)
    seg = find(T <= t, 1, 'last');
else
    seg = find(T >= t, 1, 'last');
end
% A TIME INSIDE THE SLACK BEFORE THE FIRST NODE FINDS NO NODE AT OR BEFORE
% IT, and max([], 1) is empty, not 1: such a query failed inside MATLAB's
% matrix product instead of answering with the first segment (decision
% D-306).
if isempty(seg)
    seg = 1;
end
seg = min(max(seg, 1), numel(T) - 1);
end

% =========================================================================
function stencil = iStencil(opts)
%ISTENCIL What gjToolbox.Solution.eval WILL INTERPOLATE WITH, not what this
%   method integrated with (decision D-207).
%   THE CHEBYSHEV DEGREE DOES NOT BELONG HERE and putting it here was a
%   defect: eval builds the Gauss-Jackson node interpolant from this struct
%   and refuses above order 14, so a default degree of 32 made eval fail on
%   an ordinary run. A degree and a stencil order are not the same quantity
%   in any units. The degree travels in Sums.Degree and
%   Diagnostics.Picard.Degree, where it is read as what it is.
C = gjToolbox.coeffTables(opts.Order);
stencil = struct('Order', C.order, 'M', C.M, 'Nodes', C.nodes, ...
    'Source', "gjToolbox.coeffData");
end

% =========================================================================
function sol = iAssemble(plan, history, diagnostics, T, opts, dyn, n)
%IASSEMBLE The same Solution gjToolbox.propagate builds, MARKED.
map = plan.ColumnMap;
output = gjToolbox.Solution.noOutput(n);
asked = plan.OutputPolicy.InterpolationTimes(:);
if ~isempty(asked)
    [r, v, a] = iDense(T, history, asked.');
    output = struct('T', asked, 'R', r, 'V', v, 'A', a);
end

nodes = 0:history.Steps;
[rows, columns] = plan.stored(nodes);
Rtraj = history.R(:, rows).';
Vtraj = history.V(:, rows).';
Atraj = history.A(:, rows).';
tOut = history.T(rows);
if columns
    Y = reshape(history.R(:, rows), n, 1, []);
    Yv = reshape(history.V(:, rows), n, 1, []);
else
    Y = [];
    Yv = [];
end

% "picard" IS A FORMULATION OF ITS OWN. It stores no sums and no window: what a
% continuation needs is the final state and the degree, which is a fresh
% call. gjToolbox.Solution.restart refuses it for that reason.
sums = struct('Formulation', "picard", 'Node', history.Steps, ...
    'Degree', T.N, 'Source', "gjToolbox.mcpiTables", ...
    'R', history.R(:, end), 'V', history.V(:, end));

sol = gjToolbox.Solution(struct( ...
    'Grid', plan.Grid, ...
    'T', tOut, ...
    'Nodes', nodes(rows), ...
    'R', Rtraj, ...
    'V', Vtraj, ...
    'A', Atraj, ...
    'RColumns', Y, ...
    'VColumns', Yv, ...
    'ColumnMap', map, ...
    'Sums', sums, ...
    'Coefficients', iStencil(opts), ...
    'Options', opts, ...
    'Plan', plan, ...
    'Dynamics', dyn.snapshot(), ...
    'Diagnostics', diagnostics, ...
    'Output', output, ...
    'Events', struct('T', zeros(1, 0), 'R', [], 'V', [], ...
        'Index', zeros(1, 0))));
end

function opt = leadingArguments(opt)
% The optional positional arguments, as the arguments block declared them.
arguments
    opt = gjToolbox.Options()
end
end
