function [sol, dense] = altIrkGauss(dyn, tspan, r0, v0, varargin)
%ALTIRKGAUSS s-stage Gauss-Legendre collocation. THE SYMPLECTIC CROSS-CHECK.
%   The implicit Runge-Kutta collocation method on the s Gauss-Legendre
%   nodes, order 2s, s = 2 to 8. It is here because it is SYMPLECTIC and
%   gjToolbox.propagate is not: the long-arc claims the toolbox makes about
%   bounded energy error need a witness whose boundedness is a theorem
%   rather than a measurement, and this is that witness. It is NOT the
%   cheaper propagator - with k Newton iterations it costs 1 + (k+1)*s
%   force evaluations per step against the summed kernel's two, 31 against
%   2 at s = 6 - and it is not a drop-in replacement for
%   gjToolbox.propagate.
%
%   WHAT SYMPLECTICITY DOES AND DOES NOT BUY. Over one day of a circular
%   low-Earth orbit at h = 60 s the relative energy error of this method at
%   s = 3 has a fitted secular slope of 4.4e-20 per second against the
%   order-8 summed kernel's 4.4e-19, and an excursion of 4.4e-15 against
%   2.2e-14: ten times the slope and five times the amplitude, in the
%   summed kernel's favour to lose. IN POSITION THE SAME RUN IS WORSE -
%   5.6e-02 m against 4.7e-04 m over five days. Symplecticity bounds the
%   INVARIANT, not the phase error, and a method chosen for the first
%   should not be advertised for the second. Decision D-97.
%
%   WHY THE STAGE COUNT IS ITS OWN ARGUMENT AND opts.Order IS NOT READ. This
%   method is keyed by STAGES and the Gauss-Jackson kernel by ORDER, and
%   the two keys index different families: coeffTables(8) is a stencil of
%   nine equally spaced integer nodes, irkTables(4) a tableau of four
%   irrational ones. Decision D-92 kept the tables apart for that reason
%   and this keeps the interface honest about it. opts.Order and the other
%   options OPTIONS lists as NOT READ are ignored, deliberately, so that
%   one gjToolbox.Options can be handed to both integrators in a
%   comparison; tests/tIrkGauss.m proves the runs are bitwise identical
%   when only those fields change. What the solution reports as its order
%   is 2*stages, measured from the tableau that ran.
%
%   SYNTAX
%     sol = gjToolbox.altIrkGauss(dyn, tspan, r0, v0)
%     sol = gjToolbox.altIrkGauss(dyn, tspan, r0, v0, opts)
%     sol = gjToolbox.altIrkGauss(..., Stages = s)
%     [sol, dense] = gjToolbox.altIrkGauss(...)
%
%   INPUTS
%     dyn     gjToolbox.Dynamics | gjToolbox.DynamicsSource | function_handle
%             The model. A bare @(t, r, v) is wrapped with no ceremony. An
%             ANALYTIC gradient is used where the source has one; a
%             finite-differenced gradient is accepted too, because the
%             Jacobian enters only the iteration matrix and so sets how
%             fast Newton converges, never what it converges to.
%     tspan   double [1 x 2]  Offsets in seconds from opts.Epoch.
%     r0      double [n x 1]  Initial position, m.
%     v0      double [n x 1]  Initial velocity, m/s.
%     opts    gjToolbox.Options [1 x 1]  The full option set. Trailing
%             option name-value pairs are NOT accepted: like
%             gjToolbox.altStormerCowell this is a comparison harness, and
%             a harness builds ONE option set for both integrators. A
%             number is refused here rather than read as a step size
%             (decision D-252). Of the four alternatives, altRkn1210 and
%             altStormerCowell take a bare step h in this position;
%             altIrkGauss and altMcpi refuse one (decision D-322).
%
%   NAME-VALUE ARGUMENTS
%     Stages  double [1 x 1]  Stage count s, 2 to 8; the order is 2*s.
%             Default 6, which is order 12: at s = 4 the method costs 21
%             evaluations per step for the order the summed kernel reaches
%             with 2, so the default sits where the extra cost buys the
%             accuracy that justifies it: 6.1e-07 m over a LEO day at
%             h = 60 s, which is the arithmetic floor (see ACCURACY).
%
%   OUTPUTS
%     sol    gjToolbox.Solution [1 x 1]  The same type gjToolbox.propagate
%            returns, so gjToolbox.compare reads it directly.
%            sol.Sums.Formulation is "collocation", which is what stops
%            gjToolbox.Solution.restart from resuming it with the summed
%            kernel and what makes sol.report name the right method.
%            sol.A carries the TRUE acceleration at every node, evaluated
%            there - not the collocation polynomial extrapolated to the
%            node, which the Gauss nodes being strictly interior would
%            otherwise force.
%     dense  function_handle  [r, v, a] = dense(tq): the COLLOCATION
%            POLYNOMIAL of the step containing each tq, in K-by-n rows like
%            gjToolbox.Solution.eval. Asking for it makes the run store the
%            s stage accelerations of every step, n*s doubles per step; a
%            call with one output stores none of it unless it asks for
%            OutputTimes, which read the same polynomial (decision D-190).
%
%   OPTIONS
%     READ      Step - the integration step, as in gjToolbox.propagate -
%               Epoch, CorrectorTol (the simplified-Newton tolerance),
%               OutputSelection, OutputTimes, OutputFcn, MaxForceEvals,
%               Variational = "stm". Each OutputTimes entry is answered
%               from the collocation polynomial of its step and kept in
%               sol.Output, whatever OutputSelection keeps (decision
%               D-190); the whole dense output is the second return value.
%     REFUSED   Events, Variational = "params" or "stm+params",
%               Startup = "seeded", an Encke reference, breakpoints, a
%               dynamics bound natively. Each errors; none is ignored.
%     NOT READ  Order, CorrectorIters, MaxCorrectorIters,
%               SmoothnessMonitor, EstimateError, Parallel, RelTol, AbsTol.
%               They have no counterpart here and the reasons are in
%               ACCURACY and in the paragraph above: the step is fixed and
%               there is no embedded estimate, the Newton cap is fixed at
%               twelve, and refusing them would stop one option set from
%               serving both integrators. Parallel belongs to
%               gjToolbox.propagateBatch, which parallelises over ARCS and
%               works on this integrator unchanged.
%
%   ERRORS
%     gjToolbox:altIrkGauss:state       r0 and v0 disagree in size.
%     gjToolbox:altIrkGauss:arguments   The fifth argument is a number.
%                                       The options come fifth; the stage
%                                       count is the name-value argument
%                                       Stages.
%     gjToolbox:altIrkGauss:options     The fifth argument is not a
%                                       gjToolbox.Options.
%     gjToolbox:altIrkGauss:correctorTol
%                                       opts.CorrectorTol is not a real
%                                       number in (0, 1). Inf or 1 would
%                                       accept one Newton pass as
%                                       converged; 0, a negative number or
%                                       NaN could never be met (decision
%                                       D-277).
%     gjToolbox:altIrkGauss:unsupported An option or a model asked for a
%                                       feature this method does not
%                                       implement: events, the PARAMETER
%                                       sensitivity columns, an Encke
%                                       reference, a breakpoint, a seeded
%                                       startup, or a dynamics bound
%                                       natively. Variational = "stm" is
%                                       supported (decision D-202).
%     gjToolbox:altIrkGauss:variational The variational stage system did
%                                       not converge. The system is LINEAR,
%                                       so this is the iteration matrix
%                                       being a poor preconditioner - the
%                                       same too-large step that makes the
%                                       trajectory's Newton fail.
%     gjToolbox:altIrkGauss:iterationMatrix
%                                       I - h (A kron J) is not finite, so
%                                       the model's gradient is not either;
%                                       or it is singular to working
%                                       precision, which is this stage
%                                       count's stability boundary on this
%                                       model. The message says which.
%                                       Refused rather than solved, because
%                                       either solve returns non-finite
%                                       stages that look like a trajectory.
%     gjToolbox:altIrkGauss:newton      Simplified Newton did not reach
%                                       opts.CorrectorTol in twelve
%                                       iterations. The message names the
%                                       node, the last correction and the
%                                       step; the cure is a smaller step,
%                                       not a larger cap.
%     gjToolbox:altIrkGauss:noDense     The dense output was asked for but
%                                       the run kept no stage
%                                       accelerations. A guard: the second
%                                       output and OutputTimes both make the
%                                       run keep them (decision D-317).
%     gjToolbox:altIrkGauss:outsideArc  A dense-output query lies outside
%                                       the arc. The collocation polynomial
%                                       of a step says nothing beyond it
%                                       and will not pretend to.
%     gjToolbox:irk:stages              STAGES is not an integer in [2, 8];
%                                       raised by gjToolbox.irkTables,
%                                       which owns that bound.
%     Every identifier gjToolbox.internal.corePlan and gjToolbox.Dynamics document
%     is reachable through this function and is not restated here.
%
%   ACCURACY
%     AT THE NODES the method is order 2s, measured: fitted rates 3.98,
%     4.00, 4.00 at s = 2 and 5.99, 6.00, 6.00 at s = 3 on the exactly
%     solvable oscillator. BETWEEN THE NODES the dense output is two orders
%     short - a is O(h^s), v is O(h^(s+1)), r is O(h^(s+2)) - because the
%     acceleration polynomial interpolates s stage values and
%     superconvergence is a property of the Gauss NODES, not of the
%     polynomial through them. Asking dense() for a node returns the node's
%     own state to roundoff, so the two never disagree where both apply.
%
%     SYMPLECTICITY is at roundoff and not merely small: with Phi assembled
%     exactly - the one-step map of a Runge-Kutta method on a LINEAR
%     problem is its own Jacobian, so 2n unit initial conditions give Phi
%     with no differencing - max|Phi'*J*Phi - J| lies between 0 and
%     2.2e-16, one ulp of J's unit entries, over s = 2 to 8, h = 0.1 and
%     0.5 and two linear problems, with |det(Phi) - 1| at most 2.2e-16
%     (decision D-277).
%
%     NO LOCAL ERROR ESTIMATE EXISTS HERE, and the diagnostics say so with
%     NaN rather than a plausible number. Gauss-Legendre collocation is not
%     an embedded pair: no lower-order formula shares its stages, which is
%     exactly why RADAU5 is built on Radau IIA instead. Step doubling and
%     an s-versus-(s-1) comparison both work and neither is free, so
%     Diagnostics.LteMax and .LteMean are NaN whatever opts.EstimateError
%     says, and the step is fixed. Decision D-96.
%
%     Diagnostics.DiscontinuitiesFlagged is NaN for the same kind of
%     reason: gjToolbox.internal.coreSmoothness reads a multistep acceleration
%     WINDOW and there is no window here. NaN means not measured; zero
%     would be a claim.
%
%     THE CONVERGENCE TEST IS ABSOLUTE IN THE LARGER COMPONENT. Newton
%     stops when the correction falls below opts.CorrectorTol times the
%     largest entry of the stage vector, which for an orbital state is the
%     position: 8*eps*7e6 is about 2e-08 m, and the velocity is then
%     converged to that in m/s - 3e-12 relative, not 8*eps. It is what the
%     mirror measured the quoted accuracies with and it is stated rather
%     than left to be discovered.
%
%   THE STATE TRANSITION MATRIX, when Variational = "stm" (decision D-202).
%     THE FACTORISATION IS REUSED AND THE JACOBIAN IS NOT. The columns obey
%     the EXACT linearisation of the converged stage equations,
%       W_i = Phi_n + h sum_l a_il J(t + c_l h, Z_l) W_l,
%     with the Jacobian of each STAGE. That system is linear and is solved
%     to opts.CorrectorTol by an iteration PRECONDITIONED by the same
%     M = I - h (A kron J_node) already factorised for the trajectory - so
%     one lu per step still serves everything and no second factorisation
%     is formed.
%
%     SOLVING IT ONCE AGAINST M ALONE WOULD NOT DO, and the number is why:
%     measured on two-body at h = 60 s, the stage Jacobians differ from the
%     node's by up to 9.2 per cent, so a Phi from one solve is accurate to
%     about a part in ten. The symplecticity these columns exist to show
%     would be gone.
%
%     IT COSTS NO EXTRA FORCE EVALUATIONS UNDER AN ANALYTIC GRADIENT. The
%     stage Jacobians are taken in the closing sweep, which was already
%     visiting every stage, and gjToolbox.Dynamics charges accelAndGradient
%     exactly what it charges accel. Measured: identical totals with and
%     without the columns at every stage count. UNDER THE FINITE-DIFFERENCE
%     FALLBACK IT COSTS 4n PER STAGE PER STEP, which is the opposite of the
%     trajectory's case, where the fallback's 1e-8 never reaches the
%     converged answer: here the Jacobian IS the answer.
%
%     "params" and "stm+params" stay refused, because the time-windowed
%     scheme needs the window switching in gjToolbox.propagate's segment
%     walk.
%
%   ALGORITHM
%     With y = [r; v] and F(t, y) = [v; a(t, r, v)], the s-stage
%     collocation method solves
%
%       Z_i = y_n + h sum_j A(i,j) F(t_n + c_j h, Z_j),   i = 1..s
%       y_(n+1) = y_n + h sum_i b_i F(t_n + c_i h, Z_i)
%
%     by SIMPLIFIED NEWTON. The Jacobian is formed ONCE per step at
%     (t_n, y_n),
%
%       J = [0 I; Gr Gv]        M = I_(2ns) - h (A kron J)
%
%     and M is factorised once and reused for every iteration of that step.
%     Fixed-point iteration would instead need h*sqrt(rho(Gr)) small and
%     many more force evaluations; with gradients available there is no
%     reason to accept that.
%
%     THE COST IS 1 + (k+1)*s PER STEP with k Newton iterations - measured
%     11, 16 and 31 at s = 2, 3 and 6 with k = 4, against the summed
%     kernel's 2. One evaluation at the node, k*s inside Newton, and a
%     final sweep over the CONVERGED stages. THE NODE EVALUATION SERVES
%     THREE PURPOSES AND IS CHARGED ONCE: it is the acceleration sol.A
%     reports at that node, the base of the next step's initial guess, and
%     the point the next step's analytic Jacobian is taken at - one
%     gjToolbox.Dynamics.accelAndGradient call, one entry on the budget.
%     The whole arc is therefore 1 + N*(1 + (k+1)*s), and k is recoverable
%     from the run rather than reported separately: with N steps,
%     Diagnostics.ForceEvals.byPhase.corrector is exactly N*(k+1)*s.
%
%     WITH A FINITE-DIFFERENCED GRADIENT ADD 4n PER STEP, because
%     gjToolbox.Dynamics bills the fallback's central differences to the
%     same budget - 12 more per step for a three-vector, which nearly
%     doubles the s = 2 cost. The converged answer is unaffected: the
%     Jacobian enters only the iteration matrix.
%
%     THE STATE IS CARRIED AS hi + lo (decision D-273). The update
%     y_(n+1) = y_n + h sum_i b_i F_i is an error-free two-sum, and the
%     low part of the velocity enters the position increment, because a
%     velocity rounded once per step turns into along-track position for
%     the rest of the arc. Measured over one circular LEO day against the
%     exact solution (Kepler's equation in 60-digit arithmetic, from the
%     exact double initial state): 6.14e-07 m at s = 6, h = 60, against
%     2.03e-06 m with the update rounded once.
%
%     WHAT IS LEFT IS THE ARITHMETIC FLOOR, NOT TRUNCATION, and it is not
%     monotone in h. Same day, same truth: s = 6 reads 1.32e-07, 6.14e-07
%     and 8.50e-08 m at h = 30, 60 and 120 s; s = 4, 5, 7 and 8 at h = 60
%     read 2.05e-07, 4.06e-07, 3.75e-07 and 1.04e-07 m. The order-12
%     truncation at h = 60 is 2^12 below the 8.5e-08 m of h = 120, so all
%     of these are the rounding of the force evaluations and of the stage
%     solve, a random walk whose realisation changes with the step; the
%     Python mirror, which rounds differently, reads 5.0e-08 m at s = 6,
%     h = 60. Tightening opts.CorrectorTol to 1e-16 changes nothing
%     (6.9e-07 m). Quote the band, 1e-07 to 7e-07 m per day, not a digit.
%
%     THE FINAL SWEEP WAS MEASURED, NOT ASSUMED. Over one day at h = 60 it
%     changes nothing at s = 3 (1.101e-02 m either way) and nothing
%     measurable at s = 6 (6.14e-07 m with it, 5.24e-07 m without, both
%     at the floor). It is kept because the stage accelerations the
%     dense output and the state transition matrix read must be those of
%     the CONVERGED stages, and uniformly, because a branch on s would make
%     the answer depend on the stage count in a way no caller could
%     predict.
%
%     THE DENSE OUTPUT IS THE COLLOCATION POLYNOMIAL ITSELF, from the
%     interpB and interpA rows gjToolbox.irkData already ships:
%
%       a(sigma) = sum_k L_k(sigma) a_k
%       v(sigma) = v_n + h     sum_k interpB_k(sigma) a_k
%       r(sigma) = r_n + sigma h v_n + h^2 sum_k interpA_k(sigma) a_k
%
%     with L_k recovered by differentiating interpB rather than from a
%     second table, so there is one authority for these coefficients and
%     one rounding. r is the exact antiderivative of v by construction.
%
%   LIMITATIONS
%     Fixed step. No events, no parameter sensitivities, no Encke, no
%     restart, no local error estimate, no smoothness monitor. Each is
%     refused or reported as unmeasured, never quietly skipped.
%     Variational = "stm" IS supported (decision D-202, THE STATE
%     TRANSITION MATRIX above). It is excluded from the substitutability
%     contract test for the same reasons gjToolbox.altStormerCowell is.
%
%     gjToolbox.Solution.eval works on the result for stages up to 7 and
%     interpolates with the GAUSS-JACKSON stencil on the node history - a
%     different and perfectly valid interpolant of the same arc, of order
%     2s+1 in the nodes rather than s+2 in sigma. At stages = 8 it refuses,
%     because order 16 is outside gjToolbox.orderRange. Use the dense
%     output for the method's own polynomial.
%
%   EXAMPLE
%     mu = 3.986004418e14;
%     r0 = [6878e3; 0; 0];
%     v0 = [0; sqrt(mu / 6878e3); 0];
%     opts = gjToolbox.Options(Step = 60);
%     [sol, dense] = gjToolbox.altIrkGauss( ...
%         gjToolbox.referenceTwoBody(mu), [0 86400], r0, v0, opts, ...
%         Stages = 6);
%     sol.Coefficients.Order                  % 12, from the tableau
%     [r, v, a] = dense(1234.5);              % mid-step, all three
%     sol.Diagnostics.ForceEvals.total        % 31 per step, plus one
%
%   REFERENCES
%     Hairer, E., Norsett, S. P. and Wanner, G. (1993). Solving Ordinary
%     Differential Equations I, sections II.7 and IV.8, for the tableau,
%     the order 2s and the collocation dense output.
%     Hairer, E., Lubich, C. and Wanner, G. (2006). Geometric Numerical
%     Integration, 2nd ed., Theorem VI.4.2, for the symplecticity of the
%     Gauss methods.
%     Hairer, E. and Wanner, G. (1996). Solving Ordinary Differential
%     Equations II, section IV.8, for simplified Newton on the stage
%     system and why an embedded estimate needs Radau IIA.
%
%   See also GJTOOLBOX.PROPAGATE, GJTOOLBOX.IRKTABLES,
%   GJTOOLBOX.ALTSTORMERCOWELL, GJTOOLBOX.COMPARE.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-13 12:10 UTC by Claude (Anthropic).

arguments
    dyn
    tspan (1, 2) double {mustBeFinite}
    r0 double
    v0 double
end
arguments (Repeating)
    varargin
end
[nv, ~, leading] = gjToolbox.internal.optionsEntry("altIrkGauss", ...
    string.empty, varargin, 1);
opt = leadingArguments(leading{:});
wall = tic;
stages = nv.Stages;
opts = iOptions(opt);
[r0, v0, n] = iState(r0, v0);
T = gjToolbox.irkTables(stages);
dyn = iDynamicsFrom(dyn);
iRefuseOptions(opts);

[plan, dyn] = gjToolbox.internal.corePlan(dyn, tspan, opts);
closer = onCleanup(@() dyn.release());                            %#ok<NASGU>
iRefusePlan(plan, dyn);

% THE STAGE ACCELERATIONS ARE KEPT when anything will read the collocation
% polynomial: the dense output, or the output times (decision D-190).
[history, diagnostics] = iRun(dyn, plan, r0, v0, T, opts, ...
    nargout >= 2 || ~isempty(plan.OutputPolicy.InterpolationTimes));
diagnostics.WallTime = toc(wall);
sol = iAssemble(plan, history, diagnostics, T, opts, dyn, n);
if nargout >= 2
    dense = @(tq) iDense(plan.Grid, T, history, tq);
end
end

% =========================================================================
function opts = iOptions(opt)
%IOPTIONS The one accepted fifth argument, and a sentence for a number.
%   A NUMBER IS NOT READ AS A STEP SIZE. It reads as a stage count written
%   in the fifth position, and taking it as a step would run six stages on
%   a step nobody chose, silently (rule R4, decision D-252).
if isa(opt, 'gjToolbox.Options')
    opts = opt;
    return
end
if isnumeric(opt) && isscalar(opt)
    error('gjToolbox:altIrkGauss:arguments', ...
        ['The fifth argument is the option set, and got the number %s. ' ...
         'The stage count is the name-value argument Stages: ' ...
         'altIrkGauss(dyn, tspan, r0, v0, opts, Stages = s); a step size ' ...
         'is gjToolbox.Options(Step = h). The stage count keys a ' ...
         'collocation tableau and has no gjToolbox.Options field, because ' ...
         'opts.Order keys the Gauss-Jackson stencil (decision D-92).'], ...
        gjToolbox.valueSummary(opt));
end
error('gjToolbox:altIrkGauss:options', ...
    ['The fifth argument must be a gjToolbox.Options; got %s. Trailing ' ...
     'option name-value pairs are gjToolbox.propagate''s interface, not ' ...
     'this one: a comparison builds one option set and hands the same ' ...
     'object to both integrators.'], gjToolbox.valueSummary(opt));
end

% =========================================================================
function [r0, v0, n] = iState(r0, v0)
%ISTATE Coerce to columns, and refuse a mismatch.
r0 = r0(:);
v0 = v0(:);
if numel(r0) ~= numel(v0)
    error('gjToolbox:altIrkGauss:state', ...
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
%   Design rule R4: refuse or report, never degrade. Each of these is
%   accepted by gjToolbox.Options and honoured by gjToolbox.propagate, so
%   silence here would mean integrating something other than what was
%   asked for. The options that merely have NO COUNTERPART - the NOT READ
%   list in the help's OPTIONS - are not refused, because refusing them
%   would stop one option set from serving both integrators;
%   tests/tIrkGauss.m proves they change nothing.
% THE NEWTON TOLERANCE IS CHECKED HERE, where it is read (decision D-277).
% Inf or anything at or above 1 accepts the first correction and returns
% one Newton pass as converged, silently - 57.5 m off after one hour at
% s = 6, h = 60; zero, a negative number or NaN can never be met and ended
% in a message telling the caller to halve a step that was not the problem.
tol = opts.CorrectorTol;
if ~(isnumeric(tol) && isscalar(tol) && isreal(tol) && isfinite(tol) && ...
        tol > 0 && tol < 1)
    error('gjToolbox:altIrkGauss:correctorTol', ...
        ['opts.CorrectorTol is the relative tolerance simplified Newton ' ...
         'stops at and must be a real number in (0, 1); got %s. At or ' ...
         'above 1 the first pass is accepted as converged, and zero, a ' ...
         'negative number or NaN can never be met. The default is 8*eps.'], ...
        gjToolbox.valueSummary(tol));
end
if ~isempty(opts.Events)
    iUnsupported("Events", ...
        "locating an event needs the refinement machinery the summed " + ...
        "kernel's interpolant carries");
end
if ismember(opts.Variational, ["params", "stm+params"])
    iUnsupported("Variational = """ + opts.Variational + """", ...
        "the time-windowed scheme needs the window switching that lives " + ...
        "in gjToolbox.propagate's segment walk (decision D-187), which " + ...
        "this integrator does not have");
end
if opts.Startup == "seeded"
    iUnsupported("Startup = ""seeded""", ...
        "there is nothing to seed: collocation is self-starting and the " + ...
        "first step is the same step as every other");
end
end

% =========================================================================
function iRefusePlan(plan, dyn)
%IREFUSEPLAN The three refusals only the PREPARED model and the plan can see.
if ~isempty(gjToolbox.EnckeSource.locate(dyn))
    iUnsupported("an Encke reference", ...
        "rectification is defined against the summed tables");
end
if height(plan.Breakpoints) > 0
    iUnsupported(sprintf("%d breakpoint(s)", height(plan.Breakpoints)), ...
        "crossing one needs gjToolbox.internal.coreReseed, which rebuilds sums");
end
% THE PLAN SAYS WHAT STEPS THE ARC, and this file steps it in MATLAB
% whatever the plan says. A stored Solution whose plan read "native" over a
% collocation loop would be a record of something that did not run
% (decision D-137).
if plan.Engine == "native"
    iUnsupported("the native stepping engine", ...
        "mex/gj_arc.c steps the summed multistep form, not collocation");
end
end

% =========================================================================
function iUnsupported(what, why)
%IUNSUPPORTED One identifier, one message shape, one recommendation.
error('gjToolbox:altIrkGauss:unsupported', ...
    ['gjToolbox.altIrkGauss does not implement %s, because %s. It is a ' ...
     'symplectic cross-check and not a propagator; use ' ...
     'gjToolbox.propagate, which implements all of it.'], what, why);
end

% =========================================================================
function [history, diagnostics] = iRun(dyn, plan, r0, v0, T, opts, ...
        wantDense)
%IRUN The collocation loop. Collocation is SELF-STARTING, so unlike
%   gjToolbox.propagate and gjToolbox.altStormerCowell there is no startup
%   phase at all: the first step uses the same tableau as the last, and no
%   force evaluation is spent on a stencil that is then thrown away.
grid = plan.Grid;
startEvals = dyn.Budget.total;
n = numel(r0);
N = grid.N;
s = T.stages;
h = grid.Step;

A = T.A;
bT = T.bT;
c = T.c;
tol = opts.CorrectorTol;
maxIter = iNewtonCap();

% THE PHASE MAPPING IS STATED, because gjToolbox.Phase is the multistep
% kernel's vocabulary and this method has no predictor and no corrector.
% The node evaluation is the explicit part and counts as "predictor"; every
% stage evaluation, inside Newton and in the closing sweep alike, is the
% implicit part and counts as "corrector".
nodeDyn = dyn.withPhase(gjToolbox.Phase.Predictor);
stageDyn = dyn.withPhase(gjToolbox.Phase.Corrector);
zeroBlock = zeros(n);
identity = eye(n);

% THE STATE TRANSITION MATRIX, CARRIED BESIDE THE TRAJECTORY AND NOT INSIDE
% IT (decision D-202). The variational system is linear and, given the
% converged stages, decoupled from the trajectory - so it is solved after
% them rather than by widening the stage system to n-by-m, which would have
% made the Newton solve 2n*m wide for a system that needs no Newton at all.
wantStm = opts.Variational == "stm";
twoN = 2 * n;
Phi = eye(twoN);
Ph = zeros(twoN, twoN, N + 1);
if wantStm
    Ph(:, :, 1) = Phi;
else
    Ph = zeros(twoN, twoN, 0);
end
outputFcn = opts.OutputFcn;
hasOutput = ~isempty(outputFcn);

Rh = zeros(n, N + 1);
Vh = zeros(n, N + 1);
Ah = zeros(n, N + 1);
tOut = zeros(1, N + 1);
if wantDense
    Sa = zeros(n, s, N);
else
    Sa = zeros(n, s, 0);
end

r = r0;
v = v0;
% ONE COUNTED EVALUATION PER NODE, SERVING THREE PURPOSES: the acceleration
% this node reports, the base of the next step's initial guess, and the
% point its Jacobian is taken at. Charging the Jacobian separately would
% put two entries on the budget for one visit to the model and make the
% measured cost 2 + (k+1)*s rather than the 1 + (k+1)*s the method has.
[a, Gr, Gv] = nodeDyn.accelAndGradient(grid.offset(0), r, v);
tOut(1) = grid.offset(0);
Rh(:, 1) = r;
Vh(:, 1) = v;
Ah(:, 1) = a;
% NaN for "not measured", as gjToolbox.internal.coreStep and every other
% integrator here report it (decision D-233). max omits NaN, so the
% conditional sample below still accumulates correctly.
worstTheta = NaN;
taken = 0;
% The low part of the state [r; v], kept by the two-sum below (D-273).
yLo = zeros(2 * n, 1);

E = ones(1, s);
for k = 1:N
    t = grid.offset(k - 1);
    y0 = [r; v];

    % THE JACOBIAN IS THE ONE TAKEN AT THIS NODE, formed and factorised
    % ONCE for the whole step: that is what makes this SIMPLIFIED Newton
    % rather than Newton.
    J = [zeroBlock, identity; Gr, Gv];
    M = eye(2 * n * s) - h * kron(A, J);

    [L, U, p] = iFactorise(M, k, t, h, s);

    [Z, F, worstTheta] = iNewton(stageDyn, y0, v, a, E, A, c, t, h, n, s, ...
        L, U, p, tol, maxIter, worstTheta, k);

    [F, Jst] = iClosingSweep(stageDyn, F, Z, c, t, h, n, s, wantStm, ...
        zeroBlock, identity);
    if wantStm
        Phi = iAdvancePhi(Phi, Jst, A, T.bT, h, L, U, p, tol, maxIter, ...
            k, t);
    end
    if wantDense
        Sa(:, :, k) = F(n + 1:end, :);
    end
    % THE STATE IS CARRIED AS hi + lo AND ADVANCED BY AN ERROR-FREE SUM
    % (decision D-273). y0 + h*(F*bT) rounded once per step lost half an ulp
    % of the velocity at every node, and a velocity error made at node k
    % grows into along-track position through the rest of the arc: 2.03e-06
    % m over one LEO day at s = 6, h = 60, a roundoff floor that a larger
    % step LOWERED. Knuth's two-sum keeps the rounding error of the addition
    % exactly, and the low part of the velocity enters the position
    % increment as h*vLo because the weights sum to one - the stages
    % themselves are formed from the high part, where the low part's effect
    % on the force is below roundoff of the acceleration.
    dy = h * (F * bT);
    dy(1:n) = dy(1:n) + h * yLo(n + 1:end);
    dy = dy + yLo;
    y1 = y0 + dy;
    back = y1 - y0;
    yLo = (y0 - (y1 - back)) + (dy - back);
    r = y1(1:n);
    v = y1(n + 1:end);

    % THE NODE ACCELERATION IS NOT ONE OF THE STAGES: the Gauss nodes are
    % strictly interior, 0 < c_i < 1, so a(t + h) is evaluated rather than
    % extrapolated from the collocation polynomial. The Jacobian that comes
    % back with it is the NEXT step's; on the last node it is computed and
    % unused, which costs one wasted matrix under an analytic gradient and
    % 4n evaluations once per arc under the fallback.
    tNext = grid.offset(k);
    [a, Gr, Gv] = nodeDyn.accelAndGradient(tNext, r, v);

    taken = k;
    tOut(k + 1) = tNext;
    Rh(:, k + 1) = r;
    Vh(:, k + 1) = v;
    Ah(:, k + 1) = a;
    if wantStm
        Ph(:, :, k + 1) = Phi;
    end
    if hasOutput && outputFcn(tNext, r, v, a)
        break
    end
end

keep = 1:taken + 1;
history = struct('T', tOut(keep).', 'R', Rh(:, keep), 'V', Vh(:, keep), ...
    'A', Ah(:, keep), 'StageA', Sa(:, :, 1:min(taken, size(Sa, 3))), ...
    'HasDense', wantDense, 'Steps', taken, ...
    'Phi', Ph(:, :, 1:min(taken + 1, size(Ph, 3))), 'HasStm', wantStm);

diagnostics = struct( ...
    'ForceEvals', struct('total', dyn.Budget.total - startEvals, ...
        'byPhase', dyn.Budget.byPhase), ...
    'LteMax', NaN, ...
    'LteMean', NaN, ...
    'Contraction', worstTheta, ...
    'StartupIterations', 0, ...
    'StartupNodes', 1, ...
    'Rectifications', 0, ...
    'WallTime', 0, ...
    'DiscontinuitiesFlagged', NaN, ...
    'DiscontinuityTimes', zeros(1, 0), ...
    'CondPhi', iCondPhi(wantStm, Phi), ...
    'Warnings', strings(0, 1));
end

% =========================================================================
function [L, U, p] = iFactorise(M, k, t, h, s)
%IFACTORISE The step's iteration matrix, factorised once, or a refusal.
% AN UNUSABLE ITERATION MATRIX IS A REFUSAL, NOT A WARNING, in both of
% the two ways it can be unusable. MATLAB's answer to either is a
% warning out of the solve followed by Inf or NaN in every stage -
% which is to say a plausible-looking trajectory solving nothing
% (rule R4). The FINITENESS test comes first and before the
% factorisation, because gjToolbox.Dynamics validates a gradient's
% VALUES against central differences and not its finiteness, and a
% caller with an expensive model turns even that off. The RANK test
% is the more interesting one: M loses rank when h*(A kron J) has an
% eigenvalue at 1, which is this method's stability boundary on this
% model and the most informative thing the run can say.
if ~all(isfinite(M), 'all')
    error('gjToolbox:altIrkGauss:iterationMatrix', ...
        ['The iteration matrix I - h (A kron J) is not finite at ' ...
         'node %d (t = %.17g s), so the model''s gradient is not ' ...
         'either: the acceleration was accepted and the partials ' ...
         'were not checked. Give the source a finite gradient, or ' ...
         'leave ValidateGradient on so that the check fires at ' ...
         'prepare time instead of here.'], k, t);
end
[L, U, p] = lu(M, 'vector');
dU = abs(diag(U));
if min(dU) <= eps * max(dU)
    error('gjToolbox:altIrkGauss:iterationMatrix', ...
        ['The iteration matrix I - h (A kron J) is singular to ' ...
         'working precision at node %d (t = %.17g s): the step ' ...
         '%.17g s has reached the stability boundary of %d stages ' ...
         'on this model. Halve the step. Solving it anyway would ' ...
         'return an unconverged stage as a trajectory.'], k, t, h, s);
end
end

% =========================================================================
function [Z, F, worstTheta] = iNewton(stageDyn, y0, v, a, E, A, c, t, h, ...
        n, s, L, U, p, tol, maxIter, worstTheta, k)
%INEWTON Simplified Newton on the stage system of one step, or a refusal.
% A CHEAP FIRST GUESS BUYS AN ITERATION. The node acceleration is
% already in hand, so extrapolating along F(y_n) costs nothing and
% starts Newton inside the contraction region for any step a real run
% would use.
Z = y0 * E + h * ([v; a] * c);
prev = Inf;
converged = false;
F = zeros(2 * n, s);
% THE STAGE TIMES ARE t + c_i h AND NOT GRID OFFSETS, because the
% Gauss nodes are not grid nodes: gjToolbox.Grid's compensated
% product has nothing to compute here. For an epoch offset of 1e8 s
% and h = 60 that leaves about 1e-8 s of resolution in the stage
% time, which is exact for a time-independent force model and a
% nanosecond-scale timing error for one that is not.
for it = 1:maxIter
    for i = 1:s
        F(1:n, i) = Z(n + 1:end, i);
        F(n + 1:end, i) = stageDyn.accel(t + c(i) * h, ...
            Z(1:n, i), Z(n + 1:end, i));
    end
    G = Z - y0 * E - h * (F * A.');
    g = -G(:);
    dZ = U \ (L \ g(p));
    Z = Z + reshape(dZ, 2 * n, s);
    delta = max(abs(dZ));
    scale = max(max(abs(Z), [], 'all'), realmin);
    % THETA ONLY WHILE THE ITERATION IS STILL ABOVE ROUNDOFF, for the
    % reason gjToolbox.internal.coreStep records in decision D-58: once
    % converged, successive deltas are differences of numbers agreeing
    % to the last bit and their ratio measures rounding, not
    % contraction.
    if it > 1 && prev > tol * scale
        worstTheta = max(worstTheta, delta / prev);
    end
    prev = delta;
    if delta <= tol * max(scale, 1)
        converged = true;
        break
    end
end
if ~converged
    error('gjToolbox:altIrkGauss:newton', ...
        ['Simplified Newton did not converge at node %d (t = %.17g ' ...
         's) in %d iterations: last correction %.3e against a ' ...
         'tolerance of %.3e. The step %.17g s is too large for %d ' ...
         'stages on this model; halve it rather than raising the ' ...
         'cap, which only spends evaluations on an iteration that ' ...
         'is not contracting.'], k, t, maxIter, delta, ...
        tol * max(scale, 1), h, s);
end
end

% =========================================================================
function [F, Jst] = iClosingSweep(stageDyn, F, Z, c, t, h, n, s, wantStm, ...
        zeroBlock, identity)
%ICLOSINGSWEEP The stage accelerations, and Jacobians, of the converged step.
% ONE MORE SWEEP, over the CONVERGED stages, so that the dense output
% and the variational columns read the accelerations of the stages the
% step actually used. Measured over one day at h = 60: nothing at s = 3
% and nothing above the roundoff floor at s = 6 once the update is
% compensated (decision D-273; ALGORITHM in the help).
%
% AND IT IS WHERE THE STAGE JACOBIANS COME FROM, at no extra force
% evaluation: gjToolbox.Dynamics charges accelAndGradient exactly what
% it charges accel, so a fused analytic gradient returns both from the
% visit this sweep was making anyway. Under the finite-difference
% fallback it costs 4n per stage, which the help states (decision
% D-202).
Jst = cell(1, s * double(wantStm));
for i = 1:s
    F(1:n, i) = Z(n + 1:end, i);
    if wantStm
        [ai, Gri, Gvi] = stageDyn.accelAndGradient(t + c(i) * h, ...
            Z(1:n, i), Z(n + 1:end, i));
        F(n + 1:end, i) = ai;
        Jst{i} = [zeroBlock, identity; Gri, Gvi];
    else
        F(n + 1:end, i) = stageDyn.accel(t + c(i) * h, ...
            Z(1:n, i), Z(n + 1:end, i));
    end
end
end

% =========================================================================
function Phi = iAdvancePhi(Phi, Jst, A, bT, h, L, U, p, tol, maxIter, k, t)
%IADVANCEPHI One step of the EXACT discrete variational system.
%   THE FACTORISATION IS REUSED AND THE JACOBIAN IS NOT, and that is the
%   whole of decision D-202. The stage system linearised about the converged
%   stages is
%     W_i = Phi_n + h sum_l a_il J_l W_l,
%   with the Jacobian of each STAGE. M = I - h (A kron J_node), already
%   factorised for the trajectory, is used as the PRECONDITIONER of that
%   solve, never as the system itself: measured on two-body at h = 60 s the
%   stage Jacobians differ from the node's by up to 9.2 per cent, so one
%   solve against M alone would return a Phi accurate to about a part in ten
%   and the symplecticity these columns exist to demonstrate would be lost.
%
%   The iteration converges like the trajectory's Newton, on a system that
%   is LINEAR, so it costs solves against a factorisation already in hand
%   and no further force evaluations at all.
s = numel(Jst);
twoN = size(Phi, 1);
W = repmat(Phi, 1, 1, s);
JW = zeros(twoN, twoN, s);
for it = 1:maxIter
    for l = 1:s
        JW(:, :, l) = Jst{l} * W(:, :, l);
    end
    delta = 0;
    G = zeros(twoN * s, twoN);
    for i = 1:s
        acc = zeros(twoN, twoN);
        for l = 1:s
            acc = acc + A(i, l) * JW(:, :, l);
        end
        rows = (i - 1) * twoN + 1:i * twoN;
        G(rows, :) = Phi + h * acc - W(:, :, i);
    end
    dW = U \ (L \ G(p, :));
    for i = 1:s
        rows = (i - 1) * twoN + 1:i * twoN;
        W(:, :, i) = W(:, :, i) + dW(rows, :);
        delta = max(delta, max(abs(dW(rows, :)), [], 'all'));
    end
    if delta <= tol * max(max(abs(W), [], 'all'), 1)
        break
    end
    if it == maxIter
        error('gjToolbox:altIrkGauss:variational', ...
            ['The variational stage system did not converge at node %d ' ...
             '(t = %.17g s) in %d iterations: last correction %.3e. The ' ...
             'system is LINEAR, so this is the iteration matrix being a ' ...
             'poor preconditioner rather than the problem being hard - ' ...
             'the step is too large for this many stages on this model, ' ...
             'exactly as it is when the trajectory fails to converge.'], ...
            k, t, maxIter, delta);
    end
end
for l = 1:s
    JW(:, :, l) = Jst{l} * W(:, :, l);
end
acc = zeros(twoN, twoN);
for l = 1:s
    acc = acc + bT(l) * JW(:, :, l);
end
Phi = Phi + h * acc;
end

% =========================================================================
function c = iCondPhi(wantStm, Phi)
%ICONDPHI cond(Phi) at the arc's last node, NaN without the columns.
%   There are no closed windows here: this integrator refuses the parameter
%   columns, so the only Phi ever inverted is the final one.
c = struct('Final', NaN, 'Closed', zeros(1, 0), 'Max', NaN);
if wantStm
    c.Final = cond(Phi);
    c.Max = c.Final;
end
end

% =========================================================================
function cap = iNewtonCap()
%INEWTONCAP Twelve, and NOT opts.MaxCorrectorIters.
%   The two iterations are different objects: MaxCorrectorIters caps a
%   Picard corrector on a multistep formula, this caps simplified Newton on
%   a stage system, and their counts are not comparable. A caller who set
%   MaxCorrectorIters = 1 to make gjToolbox.propagate run PECE would
%   otherwise get a Newton refusal that has nothing to do with what they
%   asked for. Twelve is generous for the same reason
%   gjToolbox.internal.coreStartup's cap is: simplified Newton on a well-resolved
%   step reaches roundoff in three or four passes, and a case needing
%   twenty is a case whose step is wrong.
cap = 12;
end

% =========================================================================
function [r, v, a] = iDense(grid, T, history, tq)
%IDENSE The collocation polynomial of the step containing each query.
if ~history.HasDense
    error('gjToolbox:altIrkGauss:noDense', ...
        ['This solution was computed without the dense output. Call ' ...
         'gjToolbox.altIrkGauss with two outputs to keep the stage ' ...
         'accelerations the polynomial is built from.']);
end
tq = tq(:).';
K = numel(tq);
n = size(history.R, 1);
h = grid.Step;
steps = history.Steps;
ends = sort([history.T(1), history.T(end)]);
tol = 4 * eps * max(max(abs(tq), abs(h)), 1);
if any(tq < ends(1) - tol | tq > ends(2) + tol)
    bad = tq(find(tq < ends(1) - tol | tq > ends(2) + tol, 1));
    error('gjToolbox:altIrkGauss:outsideArc', ...
        ['Dense-output time %.17g s lies outside the integrated arc ' ...
         '[%.17g %.17g]. The collocation polynomial of a step says ' ...
         'nothing beyond it and will not pretend to.'], bad, ends(1), ...
        ends(2));
end

% ONE INDEX FROM THE GRID'S OWN EXACT ARITHMETIC, not from a division: the
% fractional part IS sigma, and gjToolbox.Grid.indexOf forms it with a
% compensated product so a query at a node lands exactly on the integer.
kf = grid.indexOf(tq);
base = min(max(floor(kf), 0), max(steps - 1, 0));
sigma = kf - base;

L = T.interpB(:, 2:end) .* (1:size(T.interpB, 2) - 1);
r = zeros(K, n);
v = zeros(K, n);
a = zeros(K, n);
for q = 1:K
    k = base(q) + 1;
    sg = sigma(q);
    sa = history.StageA(:, :, k);
    rn = history.R(:, k);
    vn = history.V(:, k);
    a(q, :) = (sa * (sg .^ (0:T.stages - 1) * L.').').';
    v(q, :) = (vn + h * (sa * (sg .^ (0:size(T.interpB, 2) - 1) * ...
        T.interpB.').')).';
    r(q, :) = (rn + sg * h * vn + h * h * (sa * ...
        (sg .^ (0:size(T.interpA, 2) - 1) * T.interpA.').')).';
end
end

% =========================================================================
function sol = iAssemble(plan, history, diagnostics, T, opts, dyn, n)
%IASSEMBLE The same Solution gjToolbox.propagate builds, MARKED.
map = plan.ColumnMap;
% THE OUTPUT TIMES, FROM THE COLLOCATION POLYNOMIAL of each one's step, before
% the output selection keeps anything (decision D-190).
output = gjToolbox.Solution.noOutput(n);
asked = plan.OutputPolicy.InterpolationTimes(:);
if ~isempty(asked)
    [r, v, a] = iDense(plan.Grid, T, history, asked.');
    output = struct('T', asked, 'R', r, 'V', v, 'A', a);
end

% THE PLAN'S RULE, NOT A COPY OF IT (decision D-178). Row k is node k - 1,
% whichever way the arc runs. The history itself stays whole, because the
% dense output this function can return reads every step of it.
nodes = 0:history.Steps;
[rows, columns] = plan.stored(nodes);
Rtraj = history.R(:, rows).';
Vtraj = history.V(:, rows).';
Atraj = history.A(:, rows).';
tOut = history.T(rows);
if columns
    Y = reshape(history.R(:, rows), n, 1, []);
    Yv = reshape(history.V(:, rows), n, 1, []);
    if history.HasStm
        % THE COLUMNS GO WHERE gjToolbox.Solution.stm READS THEM, and the
        % layout is gjToolbox.VariationalSource.initialState's rather than a
        % second copy of it: Phi's rows split into position and velocity,
        % its columns are [PhiR, PhiV] (decision D-202).
        phiCols = [map.PhiR, map.PhiV];
        kept = history.Phi(:, :, rows);
        Y = cat(2, Y, zeros(n, numel(phiCols), size(kept, 3)));
        Yv = cat(2, Yv, zeros(n, numel(phiCols), size(kept, 3)));
        Y(:, phiCols, :) = kept(1:n, :, :);
        Yv(:, phiCols, :) = kept(n + 1:end, :, :);
    end
else
    Y = [];
    Yv = [];
end

% "collocation" IS A FORMULATION OF ITS OWN, not a variant of another. It stores
% no running sums and no acceleration window: what a continuation of this
% arc needs is the final state and the stage count, which is to say a fresh
% call. gjToolbox.Solution.restart refuses it for that reason, and
% sol.report names the method from this field rather than from a class name.
sums = struct('Formulation', "collocation", 'Node', history.Steps, ...
    'Stages', T.stages, 'R', history.R(:, end), 'V', history.V(:, end));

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
    'Coefficients', struct('Order', T.order, 'M', T.stages, ...
        'Nodes', T.c, 'Source', "gjToolbox.irkData"), ...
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
