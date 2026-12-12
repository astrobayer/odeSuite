function study = workPrecision(opt)
%WORKPRECISION Accuracy against cost, for this integrator and its competitors.
%   THE QUESTION A WORK-PRECISION STUDY ANSWERS is not "how accurate is the
%   method" and not "how fast is it". Either one alone can be bought from the
%   other, so either one alone is unfalsifiable. The question is HOW MANY
%   FORCE EVALUATIONS BUY A STATED ACCURACY, and it is the only comparison
%   between two integrators that survives a change of machine, of MATLAB
%   release, or of force model.
%
%   FORCE EVALUATIONS, NOT SECONDS, ARE THE WORK. For a GRACE-class arc the
%   force model is a spherical-harmonic field of degree and order a few
%   hundred, and it costs three to five orders of magnitude more than the
%   integrator's own arithmetic - so the evaluation count IS the run time, to
%   within a constant nobody has to measure. It is also deterministic: the
%   same study on two machines returns the same counts, which is what lets
%   this be asserted in a test rather than watched. Wall clock is recorded
%   beside it, and is never compared against anything: see ACCURACY.
%
%   ONE COUNTER FOR BOTH SIDES. Gauss-Jackson reports its own evaluations
%   through gjToolbox.Solution.Diagnostics.ForceEvals, and the MATLAB ODE
%   solvers are driven through a gjToolbox.Dynamics carrying a
%   gjToolbox.Budget - so both numbers come from the same instrument counting
%   the same event, one call to the acceleration model for one state. A
%   comparison whose two halves are counted by different code is a comparison
%   of the counters.
%
%   NOTHING IS EXTRAPOLATED. The work needed for a target accuracy is read by
%   interpolating between the two measured settings that straddle it, in
%   log-log. A target the sweep never straddles has NO number here, and the
%   two ways of not straddling it - the coarsest setting already beat it, the
%   finest never reached it - are reported as different statuses, because
%   they call for opposite responses from whoever reads the table. Every
%   work-precision curve bends where roundoff takes over from truncation, and
%   an extrapolation across that bend is confidently wrong.
%
%   SYNTAX
%     study = gjToolbox.workPrecision()
%     study = gjToolbox.workPrecision(Orders = [8 12], Steps = [60 30])
%     study = gjToolbox.workPrecision(Methods = ["gauss-jackson" "ode113"])
%     study = gjToolbox.workPrecision(Problem = p)
%     study = gjToolbox.workPrecision(OutputFile = "docs/benchmarks.md")
%
%   INPUTS
%     Problem     struct  [1 x 1]  The test problem, or empty for the
%                                  built-in one. Fields, all required:
%                                    .Name    string [1x1]  for the report
%                                    .Source  gjToolbox.DynamicsSource
%                                    .R0      double [n x 1]  m
%                                    .V0      double [n x 1]  m/s
%                                    .Span    double [1 x 2]  offsets, s
%                                    .Truth   function_handle  tq [1 x K] ->
%                                             [2n x K], the exact [r; v]:
%                                             COLUMNS ARE TIMES, r and v
%                                             stacked in one output, unlike
%                                             gjToolbox.compare's two
%                                             [3 x K] outputs.
%                                             TQ IS ON THE SAME CLOCK AS
%                                             SPAN, not elapsed time from
%                                             R0: this function calls it
%                                             once, at Span(2). For a span
%                                             that does not start at zero
%                                             the two differ, and the
%                                             difference is a whole orbit
%                                             of error that looks exactly
%                                             like an integration failure.
%                                  Default: a circular 6878 km two-body LEO
%                                  arc over one day, whose truth is
%                                  gjToolbox.referenceKepler.
%     Methods     string  [1 x q]  Which built-in methods to sweep. Any of
%                                  "gauss-jackson", "ode113", "ode45",
%                                  "ode78", "ode89". Default
%                                  ["gauss-jackson" "ode113"].
%     Orders      double  [1 x p]  Gauss-Jackson orders, one curve each.
%                                  Default [8 10 12].
%     Steps       double  [1 x s]  Step sizes for every Gauss-Jackson curve,
%                                  s. Each must divide the span exactly.
%                                  Default [240 120 60 30], and the COARSE
%                                  end is the part that was chosen rather
%                                  than inherited: on the built-in problem
%                                  order 12 at h = 120 s already reaches
%                                  7e-6 m, so a sweep starting there would
%                                  report "met-at-coarsest" for the 1e-3
%                                  target and measure nothing about it.
%     Tolerances  double  [1 x r]  RelTol values for every ODE-solver curve.
%                                  AbsTol is RelTol*1e-3 m, so the two bound
%                                  the same relative quantity on a 1e7 m
%                                  orbit. Default [1e-6 1e-9 1e-12].
%     Targets     double  [1 x g]  Final position errors to report the cost
%                                  of, m. Default [1e-3 1e-6 1e-9], and the
%                                  last of those is DELIBERATELY BELOW WHAT
%                                  THE SWEEP CAN DO: on the built-in
%                                  one-day arc the best Gauss-Jackson
%                                  point is 3.2e-8 m (order 10, h = 60 s),
%                                  and halving the step to 30 s RAISES
%                                  every order to 1.5e-7 to 2.5e-7 m as
%                                  the integrator's own roundoff grows
%                                  with the step count - so 1e-9 m is
%                                  reported "not-reached" by every
%                                  method, and a study that quietly
%                                  dropped the target would hide where
%                                  each curve turns. (Measured against
%                                  35-digit truth, decision D-270.)
%     Custom      struct  [1 x c]  Methods this function does not know about,
%                                  supplied by the caller. Fields, all
%                                  required:
%                                    .Name        string [1x1]
%                                    .ControlName string [1x1]  what the
%                                                 sweep varies, with units
%                                    .Controls    double [1 x k]
%                                    .Run         function_handle  control ->
%                                                 struct with fields .R
%                                                 [n x 1], .V [n x 1] at the
%                                                 end of the span and
%                                                 .ForceEvals [1x1]
%                                  This is how the alternative integrators
%                                  (gjToolbox.alt*) join the study: by being
%                                  HANDED IN, never by having their names
%                                  guessed from a string. Default empty.
%                                  .Run MAY TAKE A SECOND ARGUMENT, and
%                                  should: a runner declared as
%                                  @(control, problem) is given the problem,
%                                  so that it integrates problem.Span rather
%                                  than a span it hard-codes. THE TRAP THIS
%                                  CLOSES IS SILENT. A runner over the wrong
%                                  span returns a perfectly well-shaped state
%                                  at the wrong time, the study reports it
%                                  against the truth at the right one, and
%                                  the result is a plausible error in metres
%                                  that means nothing - which is exactly what
%                                  happened on the first use of Custom
%                                  (decision D-207).
%     OutputFile  string  [1 x 1]  Write a Markdown report here as well as
%                                  returning the study. Default "", which
%                                  writes nothing. The folder must exist.
%
%   OUTPUTS
%     study  struct  [1 x 1]  Fields:
%       .Problem     struct  [1 x 1]  .Name, .Span, .StateSize, .R0Norm
%       .Curve       table   [C x 10] one row per measured configuration:
%                            Series, Method, Control, ControlName,
%                            ForceEvals, PositionError, VelocityError,
%                            Seconds, Ok, Message. A row whose Ok is false
%                            carries NaN in every measured column and the
%                            reason in Message - it is a REPORT of a
%                            configuration that could not run, not a hole.
%       .Targets     table   [T x 4]  Series, Target, ForceEvals, Status.
%                            Status is "bracketed", "met-at-coarsest",
%                            "not-reached" or "insufficient"; ForceEvals is
%                            NaN for every status but the first, and that
%                            pairing is the whole answer rather than a
%                            missing value. See ALGORITHM.
%       .Slope       table   [S x 3]  Series, Slope, Points. Slope is
%                            d log10(error) / d log10(evaluations), so it is
%                            negative, and a value near zero means the curve
%                            has reached its roundoff floor within the sweep.
%       .Environment struct  [1 x 1]  .MATLAB, .Computer, .When. It exists
%                            for the Seconds column, which means nothing
%                            without it.
%       .Version     string  [1 x 1]  from gjToolbox.versionInfo.
%
%   ERRORS
%     gjToolbox:workPrecision:problemFields  Problem is missing a field, or
%                                  one has the wrong type or shape. The
%                                  message names the field.
%     gjToolbox:workPrecision:customFields   Custom is missing a field, one
%                                  has the wrong type, or a Custom runner
%                                  returned something other than the
%                                  documented struct of columns. The first
%                                  is raised before anything runs; the last
%                                  is raised MID-SWEEP and stops it, because
%                                  a runner that does not meet its contract
%                                  is a caller bug rather than a
%                                  configuration that failed, and filing it
%                                  as the latter would leave the study
%                                  reporting a matrix norm as a position
%                                  error. The message names the field.
%     gjToolbox:workPrecision:unknownMethod  A name in Methods is not a
%                                  built-in. The message lists the built-ins
%                                  and points at Custom, which is how a
%                                  method this function has never heard of
%                                  joins the study.
%     gjToolbox:workPrecision:incommensurate A step size does not divide the
%                                  span a whole number of times. Refused
%                                  before any integration rather than after
%                                  half the sweep, because it is a
%                                  specification error and not an outcome.
%     gjToolbox:workPrecision:sweep          Targets, Steps, Tolerances or
%                                  Orders is empty, or holds a value that is
%                                  not finite and positive; a Custom entry's
%                                  Controls is empty or not finite; or
%                                  Methods and Custom are both empty, so
%                                  there is no configuration to measure.
%     gjToolbox:workPrecision:truth          The truth function did not
%                                  return a [2n x K] array of finite reals.
%     gjToolbox:workPrecision:report         The report file could not be
%                                  opened for writing. The message names the
%                                  path and the reason.
%
%   ACCURACY
%     The evaluation counts are EXACT: they are counters, not measurements,
%     and two runs of the same study on any machine return the same integers.
%     The errors are exact to the accuracy of the truth function - for the
%     built-in problem that is gjToolbox.referenceKepler, which since
%     decision D-308 returns the 45-digit closed-form state rounded to
%     double (two independent formulations agree), 4e-10 m at the end of
%     the one-day arc; a 35-digit integration used before as the truth is
%     itself 3.4e-9 m from that state there. So an error reported below
%     about 1e-8 m says more about the truth than about the integrator.
%     Every Gauss-Jackson point of the default study sits above that, the
%     best at 3.2e-8 m (3.3e-8 m against the oracle before D-308). Before
%     decision D-270 the oracle itself was 2.6e-7 m off there, from the
%     double rounding of 1/a, and it, not the integrator, set the floor:
%     order 12 at h = 60 s read 3.3e-7 m against an error of 6.6e-8 m.
%
%     THE Seconds COLUMN IS NOT A MEASUREMENT ANYONE MAY COMPARE. It is one
%     TIC/TOC of one run on whatever machine happened to run it, with no
%     repeats and no baseline, and VALIDATION_GUIDE Part 4 withdrew exactly
%     that instrument. It is here because a reader wants to know whether a
%     study took two seconds or two hours, and for nothing else. Every
%     comparison in this function is made on ForceEvals.
%
%   ALGORITHM
%     For each series - one Gauss-Jackson order, or one ODE solver, or one
%     Custom entry - the sweep produces a list of (force evaluations, final
%     position error) pairs. Pairs that are not finite and positive in both
%     coordinates are dropped: a failed configuration has no place on a
%     log-log curve, and an error of exactly zero has no logarithm.
%
%     The cost of a target accuracy is then found by walking the surviving
%     pairs in order of increasing work and taking the FIRST consecutive
%     pair that straddles the target - error above it, then error at or
%     below it - and interpolating linearly in log(work) against log(error).
%     Taking the first rather than the last matters on a curve that has
%     flattened and risen again at its roundoff floor: the last crossing
%     there is noise, the first is the method.
%
%     The slope is an ordinary least-squares fit of log10(error) on
%     log10(work) over the same surviving pairs, which is the efficiency
%     exponent quoted in the literature. It is reported with the number of
%     points behind it, because a two-point "fit" is a line through two
%     points and reads identically otherwise.
%
%   LIMITATIONS
%     The built-in problem is two-body, because it is the only one with an
%     exact truth. A work-precision curve measured on two-body motion
%     understates the advantage of a high order on a real perturbed arc,
%     where the acceleration is less smooth; it is the right problem for
%     comparing integrators and the wrong one for predicting a mission.
%
%     Only the FINAL state is compared. A method can reach the end of an arc
%     accurately while wandering in between, and this study would not see it
%     - gjToolbox.compare is the instrument for that question.
%
%   EXAMPLE
%     % The default study, and the number this function exists to produce.
%     study = gjToolbox.workPrecision();
%     disp(study.Targets)
%
%     % A narrow, fast study: one order, three steps, no ODE solver.
%     s = gjToolbox.workPrecision(Methods = "gauss-jackson", ...
%         Orders = 8, Steps = [120 60 30], Targets = 1e-3);
%     fprintf('%d evaluations for 1 mm\n', round(s.Targets.ForceEvals(1)));
%
%   REFERENCES
%     Hairer, E., Norsett, S. P. and Wanner, G. (1993). Solving Ordinary
%     Differential Equations I, 2nd ed., Springer, section II.10, for the
%     work-precision diagram and the efficiency exponent.
%     Berry, M. M. and Healy, L. M. (2004). Implementation of Gauss-Jackson
%     Integration for Orbit Propagation. Journal of the Astronautical
%     Sciences 52(3), 331-357, for the method being measured.
%
%   See also GJTOOLBOX.PROPAGATE, GJTOOLBOX.COMPARE, GJTOOLBOX.REFERENCEKEPLER,
%   GJTOOLBOX.INVARIANTS, ODE113.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-11 20:05 UTC by Claude (Anthropic).

arguments
    opt.Problem struct = struct([])
    opt.Methods (1, :) string = ["gauss-jackson", "ode113"]
    opt.Orders (1, :) double = [8 10 12]
    opt.Steps (1, :) double = [240 120 60 30]
    opt.Tolerances (1, :) double = [1e-6 1e-9 1e-12]
    opt.Targets (1, :) double = [1e-3 1e-6 1e-9]
    opt.Custom struct = struct([])
    opt.OutputFile (1, 1) string = ""
end

problem = iProblem(opt.Problem);
iSweepValues("Targets", opt.Targets);
iSweepValues("Steps", opt.Steps);
iSweepValues("Tolerances", opt.Tolerances);
iSweepValues("Orders", opt.Orders);
for k = opt.Orders
    % NOT ARRAYFUN: a validator returns nothing, and ARRAYFUN asks for one
    % output whatever UniformOutput says.
    gjToolbox.mustBeOrder(k);
end
custom = iCustom(opt.Custom);
plan = iPlan(opt.Methods, opt.Orders, opt.Steps, opt.Tolerances, custom);

if isempty(plan)
    error('gjToolbox:workPrecision:sweep', ...
        ['The options select no configuration at all, so there is nothing ' ...
         'to measure. Methods is empty and Custom is empty; an empty ' ...
         'study returns an empty curve, which reads downstream exactly ' ...
         'like a method that failed everywhere.']);
end

% THE SPAN CHECK COMES BEFORE THE FIRST EVALUATION. gjToolbox.propagate
% refuses an incommensurate span itself, at planning time - but it would do
% so in the middle of a sweep, after everything cheaper had already been
% paid for, and the caller would read a half-built study.
%
% AND IT READS THE PLAN, NOT THE OPTION. Steps has a default, so checking
% the option itself would refuse a study of handed-in methods alone over a
% sweep it was never going to run - a check firing on a value nobody used.
span = problem.Span(2) - problem.Span(1);
for h = unique([plan([plan.Kind] == "gj").Control])
    n = span / h;
    if abs(n - round(n)) > 1e-9 * max(1, abs(n))
        error('gjToolbox:workPrecision:incommensurate', ...
            ['Step %g s does not divide the span %g s a whole number of ' ...
             'times (%.6f steps). Every step in a work-precision sweep ' ...
             'must end on the same node, or the curves are measured at ' ...
             'different final times.'], h, span, n);
    end
end

truth = iTruth(problem, problem.Span(2));

rows = cell(1, numel(plan));
for k = 1:numel(plan)
    rows{k} = iRun(plan(k), problem, truth);
end
curve = vertcat(rows{:});

study = struct();
study.Problem = struct('Name', problem.Name, 'Span', problem.Span, ...
    'StateSize', numel(problem.R0), 'R0Norm', norm(problem.R0));
study.Curve = curve;
[study.Targets, study.Slope] = iAnalyse(curve, opt.Targets);
study.Environment = struct('MATLAB', string(version()), ...
    'Computer', string(computer()), 'When', datetime('now'));
study.Version = gjToolbox.versionInfo("string");

if strlength(opt.OutputFile) > 0
    iWriteReport(study, opt.OutputFile);
end
end

% =========================================================================
function p = iProblem(given)
%IPROBLEM The built-in problem, or a caller's, validated.
%   THE BUILT-IN ONE IS TWO-BODY BECAUSE IT IS THE ONLY ONE WITH A TRUTH.
%   Any perturbed model would need a reference trajectory from somewhere,
%   and a work-precision curve measured against another integrator's output
%   measures the pair of them.
if ~isempty(given)
    p = iCheckProblem(given);
    return
end
mu = gjToolbox.internal.earthConstants().Mu;
a = 6.878e6;
r0 = [a; 0; 0];
v0 = [0; sqrt(mu / a); 0];
p = struct( ...
    'Name', "LEO two-body, a = 6878 km circular, one day", ...
    'Source', gjToolbox.referenceTwoBody(mu), ...
    'R0', r0, 'V0', v0, 'Span', [0 86400], ...
    'Truth', @(tq) iKeplerTruth(r0, v0, tq, mu));
end

% =========================================================================
function y = iKeplerTruth(r0, v0, tq, mu)
%IKEPLERTRUTH The oracle, in the [r; v] shape a Truth handle must return.
[r, v] = gjToolbox.referenceKepler(r0, v0, tq, mu);
y = [r; v];
end

% =========================================================================
function p = iCheckProblem(p)
%ICHECKPROBLEM Every field, by name, before anything is integrated.
need = ["Name", "Source", "R0", "V0", "Span", "Truth"];
if ~isscalar(p)
    error('gjToolbox:workPrecision:problemFields', ...
        'Problem must be a 1-by-1 struct; got %s.', ...
        gjToolbox.valueSummary(p));
end
missing = setdiff(need, string(fieldnames(p)).');
if ~isempty(missing)
    error('gjToolbox:workPrecision:problemFields', ...
        ['Problem must carry every field; missing %s. A study is only as ' ...
         'trustworthy as the problem it was run on, so the problem is ' ...
         'stated in full rather than defaulted field by field.'], ...
        strjoin(missing, ", "));
end
if ~isa(p.Source, 'gjToolbox.DynamicsSource')
    error('gjToolbox:workPrecision:problemFields', ...
        ['Problem.Source must be a gjToolbox.DynamicsSource; got %s. A ' ...
         'bare handle is not enough here: both halves of the study bind ' ...
         'the same source, one through gjToolbox.propagate and one ' ...
         'through gjToolbox.Dynamics.'], class(p.Source));
end
if ~(isnumeric(p.R0) && iscolumn(p.R0) && isequal(size(p.R0), size(p.V0)) ...
        && ~isempty(p.R0) && all(isfinite(p.R0)) && all(isfinite(p.V0)))
    error('gjToolbox:workPrecision:problemFields', ...
        ['Problem.R0 and Problem.V0 must be finite numeric columns of the ' ...
         'same size; got %s and %s.'], ...
        gjToolbox.valueSummary(p.R0), gjToolbox.valueSummary(p.V0));
end
if ~(isnumeric(p.Span) && isequal(size(p.Span), [1 2]) && all(isfinite(p.Span)) ...
        && p.Span(2) ~= p.Span(1))
    error('gjToolbox:workPrecision:problemFields', ...
        'Problem.Span must be a finite 1-by-2 with distinct ends; got %s.', ...
        gjToolbox.valueSummary(p.Span));
end
if ~isa(p.Truth, 'function_handle')
    error('gjToolbox:workPrecision:problemFields', ...
        'Problem.Truth must be a function handle; got %s.', class(p.Truth));
end
p.Name = string(p.Name);
end

% =========================================================================
function iSweepValues(name, v, positive)
%ISWEEPVALUES A sweep must be non-empty and finite, and usually positive.
%   AN EMPTY SWEEP IS THE FAILURE MODE WORTH NAMING. It produces an empty
%   curve, which downstream reads exactly like a method that failed every
%   configuration - a green study over nothing at all.
arguments
    name (1, 1) string
    v
    positive (1, 1) logical = true
end
bad = isempty(v) || ~isnumeric(v) || ~isreal(v) || any(~isfinite(v)) ...
    || (positive && any(v <= 0));
if bad
    error('gjToolbox:workPrecision:sweep', ...
        '%s must be a non-empty row of finite%s values; got %s.', ...
        name, gjToolbox.internal.ternary(positive, " positive", ""), ...
        gjToolbox.valueSummary(v));
end
end

% =========================================================================
function c = iCustom(c)
%ICUSTOM The caller-supplied methods, validated against a stated contract.
if isempty(c)
    return
end
need = ["Name", "ControlName", "Controls", "Run"];
missing = setdiff(need, string(fieldnames(c)).');
if ~isempty(missing)
    error('gjToolbox:workPrecision:customFields', ...
        ['Custom needs every field; missing %s. A method this function ' ...
         'has never heard of joins the study by being handed in, so the ' ...
         'contract it must meet is stated here rather than discovered at ' ...
         'the first call.'], strjoin(missing, ", "));
end
for k = 1:numel(c)
    if ~isa(c(k).Run, 'function_handle')
        error('gjToolbox:workPrecision:customFields', ...
            'Custom(%d).Run must be a function handle; got %s.', ...
            k, class(c(k).Run));
    end
    iSweepValues(sprintf('Custom(%d).Controls', k), c(k).Controls, false);
end
end

% =========================================================================
function jobs = iPlan(methods, orders, steps, tols, custom)
%IPLAN One entry per configuration to measure, in the order it will run.
known = ["gauss-jackson", "ode113", "ode45", "ode78", "ode89"];
for m = methods
    if ~any(m == known)
        error('gjToolbox:workPrecision:unknownMethod', ...
            ['"%s" is not a built-in method. The built-ins are %s. An ' ...
             'integrator this function has never heard of - the ' ...
             'gjToolbox.alt* ones among them - joins the study through ' ...
             'Custom, which hands in its ' ...
             'own runner rather than having its name guessed from a ' ...
             'string.'], m, strjoin(known, ", "));
    end
end
nGj = sum(methods == "gauss-jackson") * numel(orders) * numel(steps);
nOde = sum(methods ~= "gauss-jackson") * numel(tols);
nCustom = 0;
for k = 1:numel(custom)
    nCustom = nCustom + numel(custom(k).Controls);
end
blank = struct('Series', "", 'Method', "", 'ControlName', "", ...
    'Control', 0, 'Kind', "", 'Order', 0, 'Run', []);
jobs = repmat(blank, 1, nGj + nOde + nCustom);
at = 0;
for m = methods
    if m == "gauss-jackson"
        for k = orders
            for h = steps
                at = at + 1;
                jobs(at).Series = "GJ-" + string(k);
                jobs(at).Method = m;
                jobs(at).ControlName = "Step, s";
                jobs(at).Control = h;
                jobs(at).Kind = "gj";
                jobs(at).Order = k;
            end
        end
    else
        for tol = tols
            at = at + 1;
            jobs(at).Series = m;
            jobs(at).Method = m;
            jobs(at).ControlName = "RelTol";
            jobs(at).Control = tol;
            jobs(at).Kind = "ode";
        end
    end
end
for k = 1:numel(custom)
    for control = reshape(custom(k).Controls, 1, [])
        at = at + 1;
        jobs(at).Series = string(custom(k).Name);
        jobs(at).Method = string(custom(k).Name);
        jobs(at).ControlName = string(custom(k).ControlName);
        jobs(at).Control = control;
        jobs(at).Kind = "custom";
        jobs(at).Run = custom(k).Run;
    end
end
end

% =========================================================================
function y = iTruth(problem, tEnd)
%ITRUTH The exact state at the end of the span, shape-checked once.
y = problem.Truth(tEnd);
n = numel(problem.R0);
ok = isnumeric(y) && isreal(y) && isequal(size(y), [2 * n, 1]) && all(isfinite(y));
if ~ok
    error('gjToolbox:workPrecision:truth', ...
        ['Problem.Truth must return a finite real [%d x 1] column for a ' ...
         'scalar time; got %s. Every error in this study is measured ' ...
         'against it, so a truth of the wrong shape would be a silent ' ...
         'ceiling on every number below.'], 2 * n, gjToolbox.valueSummary(y));
end
end

% =========================================================================
function row = iRun(job, problem, truth)
%IRUN One configuration, measured, as one row of the curve.
%   A CONFIGURATION IS ALLOWED TO FAIL, and the row says so rather than the
%   sweep stopping: a step too coarse for an order is a legitimate point on
%   a work-precision study and the reader wants to see where it lies. The
%   identifier is kept in the message so a failure that is really a defect
%   in this file is distinguishable from one that is the point.
%
%   ONE EXCEPTION, and it is the difference between a report and a refusal:
%   a Custom runner that breaks its documented contract is a caller bug, not
%   an outcome, and is rethrown.
n = numel(problem.R0);
evals = NaN;
posErr = NaN;
velErr = NaN;
ok = true;
message = "";
started = tic;
try
    switch job.Kind
        case "gj"
            out = iRunGj(job, problem);
        case "ode"
            out = iRunOde(job, problem);
        otherwise
            out = iRunCustom(job, problem);
    end
    evals = out.ForceEvals;
    posErr = norm(out.R - truth(1:n));
    velErr = norm(out.V - truth(n + 1:2 * n));
catch ME
    if strcmp(ME.identifier, 'gjToolbox:workPrecision:customFields')
        % A BROKEN CONTRACT IS NOT A FAILED CONFIGURATION, and filing it as
        % one is how the guard above defeats itself: the row would say
        % "could not run" while the sweep carried on, and the caller would
        % read a study in which a matrix norm had been reported as a
        % position error everywhere the runner was asked again. A step too
        % coarse for an order belongs in the table; a runner that does not
        % meet its stated contract is a caller bug and stops the study.
        % This also keeps the documented identifier REACHABLE - swallowed
        % here, it could never fire for any input (VALIDATION_GUIDE: a test
        % that cannot fail informatively is not evidence).
        rethrow(ME);
    end
    ok = false;
    id = string(ME.identifier);
    if strlength(id) == 0
        id = "(no identifier)";
    end
    message = id + ": " + string(ME.message);
end
secs = toc(started);
row = table(job.Series, job.Method, job.Control, job.ControlName, ...
    evals, posErr, velErr, secs, ok, message, ...
    'VariableNames', {'Series', 'Method', 'Control', 'ControlName', ...
    'ForceEvals', 'PositionError', 'VelocityError', 'Seconds', 'Ok', ...
    'Message'});
end

% =========================================================================
function out = iRunGj(job, problem)
%IRUNGJ One Gauss-Jackson arc. OutputSelection is "final" because a 5 s
%   30-day arc kept in full is 174 MB and none of it is read here.
o = gjToolbox.Options(Order = job.Order, Step = job.Control, ...
    OutputSelection = "final");
sol = gjToolbox.propagate(problem.Source, problem.Span, problem.R0, ...
    problem.V0, o);
out = struct('R', sol.R(end, :).', 'V', sol.V(end, :).', ...
    'ForceEvals', sol.Diagnostics.ForceEvals.total);
end

% =========================================================================
function out = iRunOde(job, problem)
%IRUNODE One MATLAB ODE-solver arc, counted on the SAME instrument.
%   The second-order problem is written as the first-order system the
%   solvers take, so one right-hand-side call is one acceleration
%   evaluation - the same event gjToolbox.Budget counts for the
%   Gauss-Jackson side. Without that, the two columns would be two
%   different quantities sharing a heading.
n = numel(problem.R0);
dyn = gjToolbox.Dynamics(problem.Source, Budget = gjToolbox.Budget());
dyn = dyn.prepare(struct('MaxColumns', 1));
f = @(t, y) [y(n + 1:2 * n); dyn.accel(t, y(1:n), y(n + 1:2 * n))];
% ABSTOL IS RELTOL SCALED BY A METRE-ish LENGTH, not left at its 1e-6
% default: on a 7e6 m orbit the default absolute tolerance is looser than
% every relative tolerance in the sweep, so it, and not RelTol, would be
% the control being varied.
o = odeset('RelTol', job.Control, 'AbsTol', job.Control * 1e-3);
solver = str2func(char(job.Method));
[~, Y] = solver(f, problem.Span, [problem.R0; problem.V0], o);
yEnd = Y(end, :).';
out = struct('R', yEnd(1:n), 'V', yEnd(n + 1:2 * n), ...
    'ForceEvals', dyn.Budget.total);
end

% =========================================================================
function out = iRunCustom(job, problem)
%IRUNCUSTOM A caller's method, held to the contract Custom documents.
%   THE SHAPE CHECK IS NOT CEREMONY. If R came back as a ROW, subtracting
%   the truth column would broadcast into an n-by-n matrix by implicit
%   expansion and NORM would report that matrix's 2-norm - a number of
%   roughly the right magnitude, in metres, that is not the error. Nothing
%   downstream could tell. This is the one place a handed-in method crosses
%   into the study, so it is the one place to insist.
% THE PROBLEM IS OFFERED TO ANY RUNNER THAT DECLARES IT, so a runner need
% not hard-code the span it is being judged against. nargin is -1 for a
% varargin runner, which is why the test is not "== 2".
if nargin(job.Run) >= 2 || nargin(job.Run) < 0
    out = job.Run(job.Control, problem);
else
    out = job.Run(job.Control);
end
need = ["R", "V", "ForceEvals"];
if ~isstruct(out) || ~isscalar(out)
    error('gjToolbox:workPrecision:customFields', ...
        'A Custom Run must return a 1-by-1 struct; got %s.', ...
        gjToolbox.valueSummary(out));
end
missing = setdiff(need, string(fieldnames(out)).');
if ~isempty(missing)
    error('gjToolbox:workPrecision:customFields', ...
        ['A Custom Run must return a struct with every field; missing ' ...
         '%s.'], strjoin(missing, ", "));
end
n = numel(problem.R0);
shapeOk = isnumeric(out.R) && isnumeric(out.V) ...
    && isequal(size(out.R), [n 1]) && isequal(size(out.V), [n 1]);
if ~shapeOk
    error('gjToolbox:workPrecision:customFields', ...
        ['A Custom Run must return R and V as numeric [%d x 1] columns; ' ...
         'got %s and %s. A row would be subtracted from the truth by ' ...
         'implicit expansion, and the reported error would be a matrix ' ...
         'norm that looks entirely plausible.'], n, ...
        gjToolbox.valueSummary(out.R), gjToolbox.valueSummary(out.V));
end
if ~(isnumeric(out.ForceEvals) && isscalar(out.ForceEvals) ...
        && isfinite(out.ForceEvals) && out.ForceEvals >= 0)
    error('gjToolbox:workPrecision:customFields', ...
        ['A Custom Run must return ForceEvals as a finite non-negative ' ...
         'scalar; got %s.'], gjToolbox.valueSummary(out.ForceEvals));
end
end

% =========================================================================
function [work, err] = iUsable(work, err)
%IUSABLE The pairs a log-log analysis can use, sorted by increasing work.
%   A FAILED CONFIGURATION CARRIES NaN and an exact hit carries zero error;
%   neither has a logarithm, and neither may be quietly turned into one.
keep = isfinite(work) & isfinite(err) & work > 0 & err > 0;
work = work(keep);
err = err(keep);
[work, idx] = sort(work);
err = err(idx);
end

% =========================================================================
function [evals, status] = iBracket(work, err, target)
%IBRACKET The work at which the curve first reaches TARGET. See ALGORITHM.
[work, err] = iUsable(work, err);
evals = NaN;
if numel(work) < 2
    status = "insufficient";
    return
end
if err(1) <= target
    status = "met-at-coarsest";
    return
end
for k = 2:numel(work)
    if err(k) <= target && target < err(k - 1)
        if work(k) == work(k - 1)
            % Two settings that cost the same and disagree on accuracy.
            % There is nothing to interpolate ALONG.
            evals = work(k);
        else
            f = (log(target) - log(err(k - 1))) ...
                / (log(err(k)) - log(err(k - 1)));
            evals = exp(log(work(k - 1)) ...
                + f * (log(work(k)) - log(work(k - 1))));
        end
        status = "bracketed";
        return
    end
end
status = "not-reached";
end

% =========================================================================
function [slope, n] = iSlope(work, err)
%ISLOPE d log10(error) / d log10(evaluations), by least squares.
[work, err] = iUsable(work, err);
n = numel(work);
slope = NaN;
if n < 2
    return
end
x = log10(work);
y = log10(err);
dx = x - mean(x);
sxx = sum(dx .^ 2);
if sxx == 0
    return
end
slope = sum(dx .* (y - mean(y))) / sxx;
end

% =========================================================================
function [targets, slopes] = iAnalyse(curve, targetList)
%IANALYSE The two derived tables, one row per series and target.
series = unique(curve.Series, 'stable');
nS = numel(series);
nT = numel(targetList);
tSeries = strings(nS * nT, 1);
tTarget = zeros(nS * nT, 1);
tEvals = nan(nS * nT, 1);
tStatus = strings(nS * nT, 1);
sSlope = nan(nS, 1);
sPoints = zeros(nS, 1);
at = 0;
for k = 1:nS
    pick = curve.Series == series(k);
    work = curve.ForceEvals(pick);
    err = curve.PositionError(pick);
    [sSlope(k), sPoints(k)] = iSlope(work, err);
    for j = 1:nT
        at = at + 1;
        tSeries(at) = series(k);
        tTarget(at) = targetList(j);
        [tEvals(at), tStatus(at)] = iBracket(work, err, targetList(j));
    end
end
targets = table(tSeries, tTarget, tEvals, tStatus, 'VariableNames', ...
    {'Series', 'Target', 'ForceEvals', 'Status'});
slopes = table(series(:), sSlope, sPoints, 'VariableNames', ...
    {'Series', 'Slope', 'Points'});
end

% =========================================================================
function iWriteReport(study, file)
%IWRITEREPORT The study as Markdown. THE FILE IS A VIEW, NOT THE RESULT.
%   Everything here is read off the returned struct, so the report cannot
%   say something the caller's own copy does not.
[fid, msg] = fopen(file, 'w');
if fid < 0
    error('gjToolbox:workPrecision:report', ...
        ['Cannot open "%s" for writing: %s. The folder must exist; this ' ...
         'function does not create one.'], file, msg);
end
closer = onCleanup(@() fclose(fid));                              %#ok<NASGU>
fprintf(fid, '# Work-precision study\n\n');
fprintf(fid, '%s  \n', study.Problem.Name);
fprintf(fid, 'Span %g to %g s, state size %d, initial radius %.6g m.\n\n', ...
    study.Problem.Span(1), study.Problem.Span(2), ...
    study.Problem.StateSize, study.Problem.R0Norm);
fprintf(fid, ['Work is FORCE EVALUATIONS, which are counted rather than ' ...
    'timed and are therefore\nidentical on every machine. The seconds ' ...
    'column is one run on one machine with no\nrepeats and no baseline: ' ...
    'read it for the order of magnitude and compare nothing\nagainst ' ...
    'it.\n\n']);

fprintf(fid, '## Cost of a target accuracy\n\n');
fprintf(fid, ['A target the sweep never straddles has no number. ' ...
    '"met-at-coarsest" means even the\ncheapest setting beat it, so the ' ...
    'sweep should be widened downward; "not-reached"\nmeans the finest ' ...
    'setting did not, so it should be widened upward, or the target\nis ' ...
    'below the problem roundoff floor. Nothing is extrapolated.\n\n']);
fprintf(fid, '| series | target, m | force evaluations | status |\n');
fprintf(fid, '|---|---:|---:|---|\n');
for k = 1:height(study.Targets)
    fprintf(fid, '| %s | %g | %s | %s |\n', study.Targets.Series(k), ...
        study.Targets.Target(k), iNum(study.Targets.ForceEvals(k), '%.0f'), ...
        study.Targets.Status(k));
end

fprintf(fid, '\n## Efficiency slope\n\n');
fprintf(fid, ['d log10(error) / d log10(evaluations), over the points ' ...
    'behind it. A slope near zero\nmeans the curve reached its roundoff ' ...
    'floor inside the sweep.\n\n']);
fprintf(fid, '| series | slope | points |\n|---|---:|---:|\n');
for k = 1:height(study.Slope)
    fprintf(fid, '| %s | %s | %d |\n', study.Slope.Series(k), ...
        iNum(study.Slope.Slope(k), '%.2f'), study.Slope.Points(k));
end

fprintf(fid, '\n## The measured curve\n\n');
fprintf(fid, ['| series | control | value | force evaluations | ' ...
    'position error, m | velocity error, m/s | s |\n']);
fprintf(fid, '|---|---|---:|---:|---:|---:|---:|\n');
for k = 1:height(study.Curve)
    if study.Curve.Ok(k)
        note = "";
    else
        note = " (" + study.Curve.Message(k) + ")";
    end
    fprintf(fid, '| %s%s | %s | %g | %s | %s | %s | %.2f |\n', ...
        study.Curve.Series(k), note, study.Curve.ControlName(k), ...
        study.Curve.Control(k), iNum(study.Curve.ForceEvals(k), '%.0f'), ...
        iNum(study.Curve.PositionError(k), '%.3e'), ...
        iNum(study.Curve.VelocityError(k), '%.3e'), study.Curve.Seconds(k));
end

fprintf(fid, '\n---\n\n');
fprintf(fid, '%s | %s | %s | %s\n', study.Version, ...
    string(study.Environment.MATLAB), string(study.Environment.Computer), ...
    string(study.Environment.When, 'dd-MMM-yyyy HH:mm'));
end

% =========================================================================
function s = iNum(x, fmt)
%INUM A number, or the word that says there is not one.
%   A BLANK CELL IN A MARKDOWN TABLE IS INDISTINGUISHABLE FROM A ZERO once
%   it has been rendered, and NaN here always means something specific that
%   the status column next to it names.
if isnan(x)
    s = "n/a";
else
    s = string(sprintf(fmt, x));
end
end
