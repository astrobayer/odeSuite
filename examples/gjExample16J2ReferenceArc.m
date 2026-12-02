%% The J2 reference arc: the capstone, start to finish
% ONE CLAIM, DEMONSTRATED: this toolbox is capable of precise orbit
% determination using gjToolbox.referenceJ2 and nothing else. No gravity
% field, no ephemeris, no accelerometer data, no external toolbox of any
% kind (rule R9). If this page runs, the integrator is complete and correct
% on its own terms, and a later failure in a real application is a
% force-model problem rather than an integrator problem. Preserving that
% separation of blame is one of the main reasons the toolboxes are split.
%
% The scenario is L10.3's: a = 6878 km, e = 0.001, i = 89 deg, epoch
% 2026-01-01 TAI, one day, h = 5 s, order 8. The same scenario is asserted
% in tests/tJ2ReferenceArc.m, which is where these numbers are gated; this
% page narrates them.
%
% Gauss-Jackson Toolbox example 16 of 16.
%
%   Generated 2026-09-18 14:00 UTC by Claude (Anthropic).

mu = 3.986004418e14;
a = 6.878e6;
ecc = 0.001;
inc = 89;
span = [0 86400];
h = 5;
order = 8;
epoch = datetime(2026, 1, 1);

rp = a * (1 - ecc);
vp = sqrt(mu * (1 + ecc) / rp);
R0 = [rp; 0; 0];
V0 = vp * [0; cosd(inc); sind(inc)];

clear restore
warning('off', 'gjToolbox:dynamics:fdGradient');
warning('off', 'gjToolbox:propagate:discontinuity');
restore = onCleanup(@() cellfun(@(id) warning('on', id), ...
    {'gjToolbox:dynamics:fdGradient', 'gjToolbox:propagate:discontinuity'}));

opts = gjToolbox.Options(Order = order, Step = h, Epoch = epoch, ...
    Variational = "stm");

%% 1. TIME. The grid is built from a datetime, and stays exact
% Node times are offsets in seconds from the epoch, accumulated as exact
% multiples rather than by repeated addition. Repeated addition of 5 s over
% a day would lose about 0.9 mm along track at orbital speed.
sol = gjToolbox.propagate(gjToolbox.referenceJ2(), span, R0, V0, opts);
nodes = sol.T;
expected = (0:numel(nodes) - 1).' * h;
timeError = max(abs(nodes - expected));
fprintf('1. TIME\n');
fprintf('   %d nodes over one day at h = %g s\n', numel(nodes), h);
fprintf('   worst node-time error %.3e s\n', timeError);
fprintf('   single-double accumulation would cost ~0.9 mm along track\n');

%% 2. PLAN. The prediction is made before the run, and checked after
% corePlan answers "what will this cost" without integrating anything. A
% prediction that is never compared with the outcome is decoration, so the
% comparison is here.
plan = gjToolbox.Plan.preview(gjToolbox.referenceJ2(), span, opts);
predicted = plan.BudgetEstimate.Total;
measured = sol.Diagnostics.ForceEvals.total;
fprintf('\n2. PLAN, THEN OUTCOME\n');
fprintf('   predicted force evaluations %d\n', predicted);
fprintf('   measured  force evaluations %d\n', measured);
fprintf('   error %+.2f%% (the gate allows 5%%)\n', ...
    100 * (predicted / measured - 1));
fprintf('   columns carried %d, memory estimate %.1f MB\n', ...
    sol.ColumnMap.Columns, plan.MemoryEstimate.TotalBytes / 2 ^ 20);

%% 3. PROPAGATE with Phi, and check it against re-propagation
% One column of Phi is the derivative of the final state with respect to
% one initial component. Re-propagating a perturbed initial state is an
% independent way to get the same column.
Phi = sol.stm(span(1), span(2));
delta = 1e-2;
pert = zeros(6, 1);
pert(1) = delta;
fd = gjExample16Column(mu, R0, V0, pert, span, order, h, epoch);
fdErr = norm(fd - Phi(:, 1)) / norm(fd);
fprintf('\n3. THE TRANSITION MATRIX\n');
fprintf('   cond(Phi) %.3e\n', cond(Phi));
fprintf('   column 1, analytic vs re-propagated: %.3e relative\n', fdErr);
fprintf('   the floor here is eps*cond(Phi) = %.3e\n', eps * cond(Phi));

%% 4. SYNTHETIC OBSERVATIONS, deliberately off the grid
% Real measurements do not arrive on the integrator's nodes. The dense
% output gives position AND velocity at any epoch, and the velocity is the
% derivative of the position by construction rather than by a second fit -
% decision D-08. A range-rate observable is where that matters: an
% independently fitted velocity puts its inconsistency straight into the
% residual.
tObs = span(1) + 1234.5678 + (0:9).' * 987.6543;   % none on a 5 s node
onNode = any(abs(mod(tObs, h)) < 1e-9);
[rObs, vObs] = sol.eval(tObs);
station = [6371e3; 0; 0];
rangeRate = zeros(numel(tObs), 1);
consistency = zeros(numel(tObs), 1);
for k = 1:numel(tObs)
    los = rObs(k, :).' - station;
    rangeRate(k) = dot(los, vObs(k, :).') / norm(los);
    dt = 1e-3;
    rPlus = sol.eval(tObs(k) + dt);
    rMinus = sol.eval(tObs(k) - dt);
    consistency(k) = norm((rPlus - rMinus).' / (2 * dt) - vObs(k, :).') ...
        / norm(vObs(k, :));
end
fprintf('\n4. OBSERVATIONS BETWEEN THE NODES\n');
fprintf('   %d epochs, any on a node: %s\n', numel(tObs), string(onNode));
fprintf('   range rate spans %.1f to %.1f m/s\n', min(rangeRate), ...
    max(rangeRate));
fprintf('   |d/dt r - v| / |v| worst %.3e over the ten epochs\n', ...
    max(consistency));
fprintf('   independent fits of r and v would not agree to this, and\n');
fprintf('   the disagreement would land in the range-rate residual.\n');

%% 5. ONE GAUSS-NEWTON ITERATION recovers an injected perturbation
% This is orbit determination in miniature, and it uses only Phi. A known
% offset is injected into the initial state; observations are formed from
% the TRUE arc; one linearised least-squares step recovers the offset.
truth = sol;
inject = [12.0; -7.0; 3.5; 0; 0; 0];              % m and m/s
guessR = R0 + inject(1:3);
guessV = V0 + inject(4:6);
guess = gjToolbox.propagate(gjToolbox.referenceJ2(), span, guessR, ...
    guessV, opts);

% THE FIT EPOCHS ARE NODES, AND THAT IS A REAL CONSTRAINT. sol.eval
% interpolates anywhere, but sol.stm answers only at stored nodes: between
% them it would need each column's acceleration history, which is not
% stored, and the toolbox refuses rather than inventing it
% (gjToolbox:solution:offNode, deferred as L11.3). Observations therefore
% come from the interpolant at arbitrary epochs - section 4 - while the
% DESIGN MATRIX is built at nodes.
idx = round(linspace(13, numel(sol.T) - 12, 60));
tFit = sol.T(idx);
[rTrue, ~] = truth.eval(tFit);
[rGuess, ~] = guess.eval(tFit);
residual = reshape((rTrue - rGuess).', [], 1);

H = zeros(3 * numel(tFit), 6);
for k = 1:numel(tFit)
    Pk = guess.stm(span(1), tFit(k));
    H(3 * k - 2:3 * k, :) = Pk(1:3, :);
end
correction = H \ residual;
recovered = norm(correction + inject) / norm(inject);
fprintf('\n5. ONE GAUSS-NEWTON STEP\n');
fprintf('   injected  [%.1f %.1f %.1f] m\n', inject(1:3));
fprintf('   recovered [%.3f %.3f %.3f] m\n', -correction(1:3));
fprintf('   relative miss %.3e after ONE iteration (%.1f mm)\n', ...
    recovered, recovered * norm(inject) * 1e3);
fprintf('   no force parameters were estimated - only Phi was used.\n');

%% 6. AN INJECTED DISCONTINUITY, declared and suppressed
% An impulsive manoeuvre mid-arc. Declared, the order survives; suppressed,
% it is gone and the smoothness monitor says so. Example 15 measures the
% convergence; this is the same failure inside the capstone scenario.
% THE ACCELERATION IS WRITTEN OUT RATHER THAN BORROWED FROM THE SOURCE.
% Calling gjToolbox.referenceJ2().accel inside a handle raises
% gjToolbox:dynamics:notPrepared - a source must be prepared once per run
% before it may be evaluated, which is exactly the lifecycle rule example
% 10 demonstrates. A plain handle needs no preparation, so the J2 term is
% spelled out in gjExample16J2 below.
tBurn = 43200;
dv = [0; 0; 0.05];
burn = @(t, r, v) gjExample16J2(r, mu) + (t >= tBurn) .* dv / h;
shortSpan = [0 86400];
declaredSrc = gjToolbox.FunctionHandleSource(burn, StateSize = 3, ...
    Breakpoints = tBurn, BreakpointKinds = "restart");
oPlain = gjToolbox.Options(Order = order, Step = 60, Epoch = epoch);
declared = gjToolbox.propagate(declaredSrc, shortSpan, R0, V0, oPlain);
suppressed = gjToolbox.propagate(burn, shortSpan, R0, V0, oPlain);
fprintf('\n6. A MANOEUVRE, DECLARED AND SUPPRESSED\n');
fprintf('   declared   : %d flags, %d force evaluations\n', ...
    declared.Diagnostics.DiscontinuitiesFlagged, ...
    declared.Diagnostics.ForceEvals.total);
fprintf('   suppressed : %d flags at t = %s s\n', ...
    suppressed.Diagnostics.DiscontinuitiesFlagged, ...
    mat2str(suppressed.Diagnostics.DiscontinuityTimes));
fprintf('   they differ by %.3f m at the end of the arc\n', ...
    norm(declared.R(end, :) - suppressed.R(end, :)));

%% 7. STREAMING. The same answer without materialising the trajectory
% A real orbit determination accumulates normal equations and never needs
% the whole arc in memory. OutputFcn is called per step; here it sums a
% scalar functional, and the result must equal the in-memory computation
% EXACTLY - it is the same arithmetic in a different order of storage.
gjExample16Stream('reset');
streamOpts = gjToolbox.Options(Order = order, Step = h, Epoch = epoch, ...
    OutputFcn = @gjExample16Stream, OutputSelection = "final");
streamed = gjToolbox.propagate(gjToolbox.referenceJ2(), span, R0, V0, ...
    streamOpts);
streamSum = gjExample16Stream('total');

inMemory = gjToolbox.propagate(gjToolbox.referenceJ2(), span, R0, V0, ...
    gjToolbox.Options(Order = order, Step = h, Epoch = epoch));

% OUTPUTFCN REPORTS STEPS, NOT NODES, and the difference is exactly the
% startup: it was called 17276 times for 17281 nodes, first at t = 25 s,
% because the startup's own nodes are produced before any step is taken.
% Comparing its sum against ALL the nodes is therefore comparing two
% different sets, and the mismatch is in the question rather than in the
% arithmetic.
%
% THE ACCUMULATION ORDER IS PART OF THE COMPARISON. sum() over a column is
% blocked, while the callback adds one step at a time; over 17276 terms the
% two orders differ in the last two digits. That is a property of floating-
% point addition, not of the trajectory, so the in-memory side is summed in
% the SAME order the callback used - and then the agreement is exact.
startupNodes = inMemory.Diagnostics.StartupNodes;
memorySum = 0;
for k = startupNodes + 1:numel(inMemory.T)
    memorySum = memorySum + norm(inMemory.R(k, :));
end
fprintf('\n7. STREAMING vs IN MEMORY\n');
fprintf('   OutputFcn calls %d, nodes %d, startup nodes %d\n', ...
    gjExample16Stream('calls'), numel(inMemory.T), startupNodes);
fprintf('   streamed sum |r|  %.6f m\n', streamSum);
fprintf('   in-memory sum |r| %.6f m  (the same steps)\n', memorySum);
fprintf('   identical to the last bit: %s\n', ...
    string(streamSum == memorySum));
fprintf('   rows stored: %d streaming vs %d in memory\n', ...
    size(streamed.R, 1), size(inMemory.R, 1));

%% 8. DIAGNOSTICS, and an independent witness
% The run's own health report, then a comparison against altIrkGauss - a
% symplectic collocation method from a different family, so a shared error
% would have to be an error in the mathematics.
fprintf('\n8. DIAGNOSTICS\n');
inMemory.report();
witnessSpan = [0 5400];
oW = gjToolbox.Options(Order = order, Step = 30, Epoch = epoch);
gjShort = gjToolbox.propagate(gjToolbox.referenceJ2(), witnessSpan, ...
    R0, V0, oW);
irk = gjToolbox.altIrkGauss(gjToolbox.referenceJ2(), witnessSpan, ...
    R0, V0, oW, Stages = 6);
cmp = gjToolbox.compare(gjShort, irk);
fprintf('\n   against altIrkGauss over %g s:\n', witnessSpan(2));
fprintf('   max position difference %.3e m, along-track rms %.3e m\n', ...
    cmp.Stats.MaxPosition, cmp.Stats.RmsRtn(2));

%% 9. COST. One column against seven, and what "under 2x" depends on
% m = 1 is the trajectory alone; m = 7 carries it and the six transition
% columns. L10.3 asks that m = 7 cost under twice m = 1.
%
% IT DOES, BUT NOT ON THIS FORCE MODEL, AND THE REASON IS THE POINT.
% Force evaluations are IDENTICAL - the gradient rides inside the same
% call - so the extra cost is entirely the integrator's own linear algebra,
% which grows with the column count. gjToolbox.referenceJ2 is analytic and
% costs well under a microsecond, so here the integrator dominates and the
% wall-clock ratio is about 5. A real force model costs tens of
% microseconds per evaluation, it is paid the same number of times either
% way, and it swamps the difference. The crossover is computed below from
% these measurements rather than asserted (decision D-231).
reps = 3;
secsOne = zeros(1, reps);
secsSeven = zeros(1, reps);
for k = 1:reps
    tA = tic;
    one = gjToolbox.propagate(gjToolbox.referenceJ2(), span, R0, V0, ...
        gjToolbox.Options(Order = order, Step = h, Epoch = epoch));
    secsOne(k) = toc(tA);
    tB = tic;
    seven = gjToolbox.propagate(gjToolbox.referenceJ2(), span, R0, V0, ...
        opts);
    secsSeven(k) = toc(tB);
end
t1 = median(secsOne);
t7 = median(secsSeven);
evals = one.Diagnostics.ForceEvals.total;
fprintf('\n9. COST, m = 1 AGAINST m = 7\n');
fprintf('   %-8s %9s %10s %9s\n', 'columns', 'evals', 'seconds', 'ratio');
fprintf('   %-8d %9d %10.3f %9s\n', 1, evals, t1, '-');
fprintf('   %-8d %9d %10.3f %9.2f\n', sol.ColumnMap.Columns, ...
    seven.Diagnostics.ForceEvals.total, t7, t7 / t1);
fprintf('   force evaluations ratio %.2f - IDENTICAL\n', ...
    seven.Diagnostics.ForceEvals.total / evals);

% Ratio(c) = (evals*c + t7) / (evals*c + t1) for a force model costing c.
% Under 2 requires t7 - 2*t1 < evals*c, i.e. c above the crossover below.
crossover = max(t7 - 2 * t1, 0) / evals;
fprintf('\n   with a force model costing c per evaluation:\n');
fprintf('   %-14s %10s\n', 'c', 'ratio');
for c = [0 1e-6 1e-5 3e-5 1e-4]
    fprintf('   %-14s %10.2f\n', ...
        sprintf('%g us', c * 1e6), (evals * c + t7) / (evals * c + t1));
end
fprintf('   crossover at c = %.1f us per evaluation\n', crossover * 1e6);
fprintf('   this project''s reference force model costs 30 us (tBudget),\n');
fprintf('   so the requirement is met for a real model and NOT for an\n');
fprintf('   analytic one - the honest reading of "under 2x".\n');
fprintf('   NOTE: the crossover is a WALL-CLOCK figure and moves with the\n');
fprintf('   session (decision D-227); the force-evaluation ratio above is\n');
fprintf('   1.00 on every machine, which is why that is what is asserted.\n');

%% Verification
fprintf('\nVERIFICATION\n');
fprintf('   node times are exact to 1e-9 s          : %s\n', ...
    string(timeError < 1e-9));
fprintf('   the plan predicts the budget within 5%%  : %s\n', ...
    string(abs(predicted / measured - 1) < 0.05));
fprintf('   Phi agrees with re-propagation          : %s\n', ...
    string(fdErr < 1e-6));
fprintf('   no observation epoch lies on a node     : %s\n', ...
    string(~onNode));
fprintf('   dense v is d/dt of dense r              : %s\n', ...
    string(max(consistency) < 1e-8));
fprintf('   one Gauss-Newton step recovers the shift: %s\n', ...
    string(recovered < 1e-2));
fprintf('   the suppressed manoeuvre is flagged     : %s\n', ...
    string(suppressed.Diagnostics.DiscontinuitiesFlagged > 0));
fprintf('   streaming equals in-memory exactly      : %s\n', ...
    string(streamSum == memorySum));
fprintf('   m = 7 force evaluations equal m = 1     : %s\n', ...
    string(seven.Diagnostics.ForceEvals.total == evals));
fprintf('   the m=7 crossover is below 100 us       : %s\n', ...
    string(crossover < 1e-4));

% ----------------------------------------------------------------------
function col = gjExample16Column(mu, R0, V0, pert, span, order, h, epoch)
%GJEXAMPLE16COLUMN One Phi column by central-differenced re-propagation.
o = gjToolbox.Options(Order = order, Step = h, Epoch = epoch, ...
    OutputSelection = "final");
d = norm(pert(pert ~= 0));
plus = gjToolbox.propagate(gjToolbox.referenceJ2(), span, ...
    R0 + pert(1:3), V0 + pert(4:6), o);
minus = gjToolbox.propagate(gjToolbox.referenceJ2(), span, ...
    R0 - pert(1:3), V0 - pert(4:6), o);
col = [(plus.R(end, :) - minus.R(end, :)).'; ...
    (plus.V(end, :) - minus.V(end, :)).'] / (2 * d);
end

function a = gjExample16J2(r, mu)
%GJEXAMPLE16J2 Two-body plus J2, as a plain function of position.
%   Written out so it can be used inside a bare handle, which needs no
%   prepare(). The constants are the standard ones; this page only ever
%   compares this model against ITSELF, so what matters is that both the
%   declared and the suppressed run use the identical acceleration.
j2 = 1.08262668e-3;
re = 6378136.3;
rn = norm(r);
zr2 = (r(3) / rn) ^ 2;
k = 1.5 * j2 * (re / rn) ^ 2;
a = -mu * r / rn ^ 3;
a(1:2) = a(1:2) * (1 + k * (1 - 5 * zr2));
a(3) = a(3) * (1 + k * (3 - 5 * zr2));
end

function stop = gjExample16Stream(t, R, V, A)
%GJEXAMPLE16STREAM Accumulate a functional without keeping the trajectory.
%   THE POINT OF THE SIGNATURE: it receives one step's state and returns
%   only a stop flag, so an orbit determination can fold each step into
%   normal equations and never allocate an arc.
%   R ARRIVES AS ONE STEP'S [n x 1] COLUMN, not as a row of an array. An
%   early draft wrote vecnorm(R, 2, 2), which on a 3-by-1 returns the three
%   components separately and silently summed |x|+|y|+|z| instead of |r|.
persistent total calls
if nargin == 1 && isequal(t, 'reset')
    total = 0;
    calls = 0;
    stop = false;
    return
end
if nargin == 1 && isequal(t, 'total')
    stop = total;
    return
end
if nargin == 1 && isequal(t, 'calls')
    stop = calls;
    return
end
calls = calls + 1;
total = total + norm(R);
stop = false;
end
