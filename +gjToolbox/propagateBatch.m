function [sols, summary] = propagateBatch(dyn, tspan, R0, V0, varargin)
%PROPAGATEBATCH K independent arcs from one model, in parallel where a pool exists.
%   THE ONE PLACE IN THIS TOOLBOX WHERE PARALLELISM PAYS. A Gauss-Jackson
%   arc is sequential by construction - every step needs the sums the
%   previous step closed - so there is nothing inside one arc to divide.
%   Between arcs there is everything: an ensemble, a Monte-Carlo cloud, a
%   constellation, the members of a batch least-squares iteration. Each is
%   independent, each is minutes long, and the only shared object is the
%   force model, which is exactly the thing worth constructing once.
%
%   CONSTRUCT ONCE, PREPARE PER MEMBER. Building a spherical-harmonic model
%   parses a coefficient file; preparing it against a span does not. This
%   function takes ONE constructed gjToolbox.Dynamics and lets
%   gjToolbox.propagate prepare it per member, which is the split
%   gjToolbox.DynamicsSource was designed around.
%
%   ANTI-PATTERNS, NAMED SO THEY ARE NOT TRIED. None of these is a missing
%   feature; each is a measurement that has already been made.
%     parfor over STEPS. Impossible, not slow: step n+1 reads the sums step
%       n closed. Any "parallel multistep integrator" is either a different
%       method or a wrong one.
%     parfor over the three SPATIAL COMPONENTS. The work per component is a
%       dot product of order+1 terms - tens of nanoseconds - against a
%       parfor iteration overhead of microseconds. Three orders of
%       magnitude the wrong way.
%     gpuArray for n = 6. Kernel launch latency is tens of microseconds and
%       the whole step is tens of microseconds. A GPU pays when the FORCE
%       MODEL is a large field evaluated at many points, which is a
%       property of the model and not of the integrator.
%     STARTING A POOL inside this function. The caller owns the pool: its
%       size, its profile, its lifetime, and the fact that starting one
%       costs seconds. This function detects a pool and never creates one.
%
%   WHEN THE BATCH IS SLOWER THAN SERIAL. A parfor iteration costs on the
%   order of a millisecond in dispatch and result transfer. An arc of N
%   steps at a force-model cost of c seconds per evaluation costs about
%   2*N*c, so the batch pays when 2*N*c exceeds a millisecond - at N = 1440
%   (one day at h = 60 s) that is c > 350 ns, which every real force model
%   exceeds by two orders of magnitude. It is the TOY models, and only
%   those, that run faster serially.
%
%   SYNTAX
%     sols = gjToolbox.propagateBatch(dyn, tspan, R0, V0)
%     sols = gjToolbox.propagateBatch(dyn, tspan, R0, V0, h)
%     sols = gjToolbox.propagateBatch(dyn, tspan, R0, V0, opts)
%     sols = gjToolbox.propagateBatch(..., Verbose = true)
%     [sols, summary] = gjToolbox.propagateBatch(...)
%
%   INPUTS
%     dyn    gjToolbox.Dynamics | gjToolbox.DynamicsSource | function_handle
%            The model, CONSTRUCTED ONCE and shared by every member.
%     tspan  double [1 x 2]  Offsets in seconds from opts.Epoch.
%     R0     double [n x K]  Initial positions, m. One COLUMN per member;
%                            n is the model's StateSize. A 1-by-n ROW,
%                            n > 1, is one member, read as
%                            gjToolbox.propagate reads a row (decision
%                            D-289).
%     V0     double [n x K]  Initial velocities, m/s. Same size as R0.
%     h      double [1 x 1]  Step size, s, shared by every member.
%     opts   gjToolbox.Options [1 x 1] or [1 x K]  One option set shared by
%            every member, or one per member. A per-member array is what
%            makes a constellation of different step sizes one call.
%
%   OPTIONS
%     Verbose  logical [1 x 1]  Print one line per member as it finishes.
%              Default false. A batch option, not a gjToolbox.Options
%              property: it says how the BATCH reports, and a single arc
%              prints nothing (decision D-251).
%     FileID   double [1 x 1]   File identifier from fopen the member lines
%              also go to; -1 (default) none. Under parfor a member runs on
%              a worker, where the client's file is not open: its line goes
%              to the screen only (ci-admin R8, logbook).
%     ShowOnScreen  logical [1 x 1]  Print the member lines on screen.
%              Default true.
%
%   OUTPUTS
%     sols     cell [1 x K]  Member k holds a gjToolbox.Solution, or the
%              MException that member threw. A CELL AND NOT AN OBJECT
%              ARRAY, because a failed member has no Solution to put in the
%              slot and a NaN-filled one would be the exact silent
%              degradation this toolbox refuses (rule R4).
%     summary  struct [1 x 1]  The aggregate, measured from the members
%              rather than predicted. Fields:
%                .Members      double  K.
%                .Succeeded    double  how many returned a Solution.
%                .Failed       double [1 x F]  indices that threw.
%                .ForceEvals   double  total over the members that ran.
%                .WorstLte     double  largest .LteMax over those members.
%                .Warnings     string [W x 1]  every member warning, with
%                              its member index.
%                .Parallel     logical  whether parfor was actually used.
%                .Workers      double   pool size, 0 when serial.
%                .WallTime     double   seconds for the whole batch.
%
%   ERRORS
%     gjToolbox:propagateBatch:members  R0 and V0 disagree in size; R0
%                                       has neither StateSize rows nor is
%                                       one 1-by-StateSize row; or there
%                                       are no members.
%     gjToolbox:propagateBatch:options  The fifth argument is neither a step
%                                       size nor a gjToolbox.Options; an
%                                       options array is neither scalar nor
%                                       1-by-K; or the members disagree
%                                       about Parallel, which is
%                                       batch-level and has no per-member
%                                       meaning.
%     A member's own error is NOT raised: it is caught and returned in that
%     member's slot, because one bad initial state must not cost the other
%     K-1 arcs. Every identifier gjToolbox.propagate documents can therefore
%     appear inside sols{k} rather than being thrown.
%
%   WARNINGS
%     gjToolbox:propagateBatch:noPool      opts.Parallel is "batch" and
%                                          there is no pool to use - either
%                                          the Parallel Computing Toolbox is
%                                          absent or no pool is open. The
%                                          batch runs SERIALLY and says so
%                                          once, because silently running
%                                          serially is how a run that was
%                                          budgeted for four workers takes
%                                          four times as long with nothing
%                                          to point at.
%     gjToolbox:propagateBatch:memberFailed  At least one member threw. The
%                                          message names how many and the
%                                          first identifier; the details are
%                                          in sols and in summary.Failed.
%
%   ACCURACY
%     NONE OF ITS OWN. Every member is one gjToolbox.propagate call on its
%     own grid with its own budget, so a batch result is bit-for-bit what
%     the same member computes alone - which is a test in tBatch, not a
%     claim here.
%
%   ALGORITHM
%     1 Resolve the options to a 1-by-K array, one per member.
%     2 Decide ONCE whether a pool exists: opts.Parallel must be "batch",
%       the Parallel Computing Toolbox must be installed and licensed, and
%       gcp("nocreate") must return a pool. Any of the three missing means
%       serial, with the warning above.
%     3 Run the members, each with its OWN gjToolbox.Budget carrying the
%       MaxEvals of DYN's budget - one arc, held to the ceiling one arc of
%       that dynamics is held to - catching a member's error, an exceeded
%       ceiling included, into its slot (decision D-169). MaxEvals holds
%       the evaluations a member SPENDS; each member's
%       opts.MaxForceEvals still caps its PREDICTED count at planning.
%     4 Aggregate. Every number in the summary is read from what came back.
%
%   LIMITATIONS
%     The progress report under Verbose is one line per member, written
%     where the member ran. Under parfor that is a worker, and MATLAB
%     relays worker output to the client as it arrives - so the lines come
%     in COMPLETION order and not in member order. A DataQueue would order
%     them and would also make this function name a Parallel Computing
%     Toolbox class in its own source, which the rule that this toolbox
%     runs without that toolbox forbids.
%
%     opts.Parallel is BATCH-LEVEL. With a per-member options array it must
%     agree across the members, because it has no per-member meaning;
%     disagreement is refused rather than resolved.
%
%   EXAMPLE
%     mu = 3.986004418e14;
%     r = [6878e3; 0; 0];
%     v = [0; sqrt(mu / 6878e3); 0];
%     R0 = r + [0 100 200; 0 0 0; 0 0 0];      % three members
%     V0 = repmat(v, 1, 3);
%     [sols, s] = gjToolbox.propagateBatch(gjToolbox.referenceTwoBody(mu), ...
%         [0 3600], R0, V0, gjToolbox.Options(Order = 8, Step = 60));
%     s.ForceEvals
%     sols{1}.report();
%
%   See also GJTOOLBOX.PROPAGATE, GJTOOLBOX.DYNAMICS, GJTOOLBOX.OPTIONS,
%   GJTOOLBOX.COMPARE.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-12 09:40 UTC by Claude (Anthropic).

arguments
    dyn
    tspan (1, 2) double {mustBeFinite}
    R0 double
    V0 double
end
arguments (Repeating)
    varargin
end
[nv, ~, leading] = gjToolbox.internal.optionsEntry("propagateBatch", ...
    string.empty, varargin, 1);
opts = leadingArguments(leading{:});
wall = tic;
if isa(dyn, 'gjToolbox.Dynamics')
    model = dyn;
else
    model = gjToolbox.Dynamics(dyn);
end
[R0, V0, K] = iCheckMembers(R0, V0, model.StateSize);
each = iOptionsFor(opts, K);

parallel = iBatchLevel(each);
verbose = nv.Verbose;
[useParallel, workers] = iPool(parallel);

% THE TWO LOOPS DIFFER IN ONE KEYWORD AND IN NOTHING ELSE. The body is a
% single call so that the serial path and the parallel path cannot drift:
% every claim tBatch makes about a member is a claim about iMember, whichever
% loop reached it.
sols = cell(1, K);
if useParallel
    parfor k = 1:K
        sols{k} = iMember(model, tspan, R0(:, k), V0(:, k), each(k), ...
            k, verbose, -1, nv.ShowOnScreen);       % no client file on a worker
    end
else
    for k = 1:K
        sols{k} = iMember(model, tspan, R0(:, k), V0(:, k), each(k), ...
            k, verbose, nv.FileID, nv.ShowOnScreen);
    end
end

summary = iSummarise(sols, useParallel, workers, toc(wall));
end

% =========================================================================
function [R0, V0, K] = iCheckMembers(R0, V0, n)
%ICHECKMEMBERS One column per member, and the two matrices must agree.
%   THE ROWS ARE THE STATE (decision D-289). A 1-by-3 R0 for a 3-D model was
%   read as THREE one-dimensional members: the first came back a radial
%   fall, the others failed with a warning. gjToolbox.propagate reads a row
%   as one state, so a 1-by-n row with n = StateSize > 1 is one member here
%   too; any other row count is refused.
if ~isequal(size(R0), size(V0))
    error('gjToolbox:propagateBatch:members', ...
        ['R0 is %s and V0 is %s; they must match, one COLUMN per ' ...
         'member.'], mat2str(size(R0)), mat2str(size(V0)));
end
if n > 1 && isequal(size(R0), [1 n])
    R0 = R0.';
    V0 = V0.';
end
if ~isempty(R0) && size(R0, 1) ~= n
    error('gjToolbox:propagateBatch:members', ...
        ['R0 is %s, and the model is %d-dimensional: R0 must have %d ' ...
         'rows, one COLUMN per member, or be one 1-by-%d row.'], ...
        mat2str(size(R0)), n, n, n);
end
K = size(R0, 2);
if K == 0 || isempty(R0)
    error('gjToolbox:propagateBatch:members', ...
        ['A batch needs at least one member; R0 is %s. An empty batch ' ...
         'is almost always a filter that matched nothing, which is worth ' ...
         'hearing about rather than returning an empty cell for.'], ...
        mat2str(size(R0)));
end
end

% =========================================================================
function each = iOptionsFor(opts, K)
%IOPTIONSFOR One option set per member, whatever the caller supplied.
if isnumeric(opts) && isscalar(opts)
    opts = gjToolbox.Options(Step = opts);
end
if ~isa(opts, 'gjToolbox.Options')
    error('gjToolbox:propagateBatch:options', ...
        ['The fifth argument must be a step size or a gjToolbox.Options; ' ...
         'got %s.'], gjToolbox.valueSummary(opts));
end
if isscalar(opts)
    each = repmat(opts, 1, K);
    return
end
if numel(opts) ~= K
    error('gjToolbox:propagateBatch:options', ...
        ['A per-member options array must have one element per member: ' ...
         '%d supplied for %d member(s). One shared gjToolbox.Options is ' ...
         'the other accepted form.'], numel(opts), K);
end
each = reshape(opts, 1, K);
end

% =========================================================================
function parallel = iBatchLevel(each)
%IBATCHLEVEL The option setting that belongs to the BATCH, not to a member.
%   Parallel describes how the K arcs are dispatched; a member cannot have
%   its own answer. With a per-member options array a caller CAN set it
%   differently, and there is no reading of that under which every member
%   gets what it asked for - so it is refused rather than resolved by taking
%   the first member's and ignoring the rest (rule R4).
parallel = each(1).Parallel;
for k = 2:numel(each)
    if each(k).Parallel ~= parallel
        error('gjToolbox:propagateBatch:options', ...
            ['Member %d asks for Parallel = "%s" and member 1 asks for ' ...
             '"%s". Parallel describes how the BATCH is dispatched, not ' ...
             'how one arc integrates, so there is no reading under which ' ...
             'both are honoured. Set it the same on every member.'], k, ...
            each(k).Parallel, parallel);
    end
end
end

% =========================================================================
function [useParallel, workers] = iPool(parallel)
%IPOOL Three conditions, checked in the order that cannot throw.
%   THE TOOLBOX MUST RUN WITHOUT THE PARALLEL COMPUTING TOOLBOX, so gcp is
%   never called until versionInfo says it exists - calling it first is an
%   error and not a false, and an error here would take down a serial batch
%   that never wanted a pool.
useParallel = false;
workers = 0;
if parallel ~= "batch"
    return
end
v = gjToolbox.versionInfo();
pool = [];
if v.Dependencies.ParallelToolbox
    pool = gcp('nocreate');
end
if isempty(pool)
    warning('gjToolbox:propagateBatch:noPool', ...
        ['Parallel = "batch" was asked for and there is no pool to use ' ...
         '(%s). The batch runs SERIALLY. This function never starts a ' ...
         'pool: the caller owns its size, its profile and the seconds it ' ...
         'costs to start. Open one with parpool before calling, or set ' ...
         'Parallel = "off" to say serial was intended.'], ...
        gjToolbox.internal.ternary(v.Dependencies.ParallelToolbox, ...
            "no pool is open", "the Parallel Computing Toolbox is absent"));
    return
end
useParallel = true;
workers = pool.NumWorkers;
end

% =========================================================================
function out = iMember(model, tspan, r0, v0, opts, k, verbose, fileID, showOnScreen)
%IMEMBER One arc, with its own counter, and its error kept in its own slot.
%   A MEMBER'S OWN COUNTER IS NOT AN OPTIMISATION. gjToolbox.Budget is a
%   handle, so without this every member of a SERIAL batch would report the
%   running total of the members before it - and a parallel batch would
%   report correctly, which is worse: the defect would only appear where it
%   could not be debugged.
%
%   AND IT CARRIES THE CALLER'S CEILING. A member is one arc, and one arc
%   of that dynamics is held to its ceiling: a fresh, unlimited budget per
%   member would let a batch spend past a limit that refuses the same arc
%   run alone (decision D-169).
%
%   A MEMBER RUNS WITH Parallel = "off". It is one arc, and the arc is
%   sequential; leaving "batch" set would make gjToolbox.propagate warn,
%   correctly, that an option it cannot honour was passed to it.
memberModel = model.withBudget(gjToolbox.Budget(model.Budget.MaxEvals));
if opts.Parallel ~= "off"
    opts = gjToolbox.Options(opts, Parallel = "off");
end
try
    out = gjToolbox.propagate(memberModel, tspan, r0, v0, opts);
    if verbose
        gjToolbox.internal.logbook(sprintf( ...
            '  member %d: %d force evaluation(s)\n', k, ...
            out.Diagnostics.ForceEvals.total), fileID, showOnScreen);
    end
catch ME
    out = ME;
    if verbose
        gjToolbox.internal.logbook(sprintf('  member %d: FAILED, %s\n', k, ...
            ME.identifier), fileID, showOnScreen);
    end
end
end

% =========================================================================
function summary = iSummarise(sols, useParallel, workers, wallTime)
%ISUMMARISE Read the aggregate from what came back. R3: never declared.
K = numel(sols);
failed = zeros(1, 0);
evals = 0;
worstLte = 0;
warnings = strings(0, 1);
firstId = "";
for k = 1:K
    if isa(sols{k}, 'MException')
        failed(end + 1) = k;                                   %#ok<AGROW>
        if firstId == ""
            firstId = string(sols{k}.identifier);
        end
        continue
    end
    d = sols{k}.Diagnostics;
    evals = evals + d.ForceEvals.total;
    if ~isnan(d.LteMax)
        worstLte = max(worstLte, d.LteMax);
    end
    for w = d.Warnings(:).'
        warnings(end + 1) = sprintf("member %d: %s", k, w);     %#ok<AGROW>
    end
end

if ~isempty(failed)
    warning('gjToolbox:propagateBatch:memberFailed', ...
        ['%d of %d member(s) threw and were isolated; the first was %s. ' ...
         'Their slots in the returned cell hold the MException rather ' ...
         'than a Solution, and summary.Failed lists them. One bad ' ...
         'initial state does not cost the other arcs.'], ...
        numel(failed), K, firstId);
end

summary = struct( ...
    'Members', K, ...
    'Succeeded', K - numel(failed), ...
    'Failed', failed, ...
    'ForceEvals', evals, ...
    'WorstLte', worstLte, ...
    'Warnings', warnings, ...
    'Parallel', useParallel, ...
    'Workers', workers, ...
    'WallTime', wallTime);
end

function opts = leadingArguments(opts)
% The optional positional arguments, as the arguments block declared them.
arguments
    opts = gjToolbox.Options()
end
end
